####################################################
#' Robust CCLasso Estimation
#'
#' Aggregates repeated CCLasso estimates using the entry-wise median and
#' combines run-specific p-values using the Cauchy combination test.
#'
#' @param data A nonempty numeric matrix of counts or relative abundances
#'   with samples in rows and taxa in columns. Entries must be finite and
#'   nonnegative. Each sample must contain at least one positive value.
#' @param n_runs Number of CCLasso runs. Default is `100`.
#' @param lam_int A numeric vector of length two specifying the search
#'   interval for the tuning parameter. Default is `c(1e-4, 1)`.
#' @param seed Random seed used to generate run-specific seeds.
#'   Default is `123`.
#' @param fdr Logical indicating whether to adjust the combined p-values
#'   for multiple testing. Default is `TRUE`.
#' @param input_type Type of input data, either `"count"` (default) or
#'   `"composition"` for relative abundances.
#' @param pseudocount A positive finite pseudocount applied on the input
#'   scale. If `NULL` (default), use `0.5` for counts or half the smallest
#'   positive value in the entire input matrix for compositions.
#' @param zero_method How to handle zeros. If the input matrix contains zeros,
#'   `"additive"` (default) adds the pseudocount to all entries, whereas
#'   `"replacement"` replaces only zero entries with the pseudocount.
#'
#' @details
#' If the input matrix contains no zeros, no pseudocount is applied.
#' For both input types, each row is subsequently normalized to sum to one.
#'
#' Each CCLasso run uses a distinct random seed. Runs with a `NULL` p-value
#' matrix are excluded before aggregation. The retained correlation matrices
#' are summarized by the entry-wise median, and the corresponding p-values
#' are combined using [cauchy_comb_list2mat()].
#'
#' @return An object of class `rCCLasso`. If the returned object is assigned
#' to `fit`, `plot(fit)` visualizes both the estimated correlation
#' network and the network of statistically significant associations.
#'
#' The returned object contains the following elements:
#' \describe{
#'   \item{corr}{The entry-wise median correlation matrix across retained runs.}
#'   \item{p_vals}{The combined p-value matrix, optionally adjusted for
#'   multiple testing.}
#'   \item{lambda}{The selected tuning parameter.}
#' }
#'
#' Returns `NULL` if all runs return `NULL` p-value matrices.
#'
#' @seealso [plot.rCCLasso()], [repeat_cclasso()], [cauchy_comb()],
#'   [adjust_p_matrix()]
#'
#' @export
rCCLasso <- function(data, n_runs = 100,
                     lam_int = c(1e-4, 1),
                     seed = 123,
                     fdr = TRUE,
                     input_type = c("count", "composition"),
                     pseudocount = NULL,
                     zero_method = c("additive", "replacement")) {

  # Validate the input and the optional pseudocount
  input_type <- match.arg(input_type)
  zero_method <- match.arg(zero_method)

  if (!is.matrix(data) || !is.numeric(data) || length(data) == 0L ||
      any(!is.finite(data)) || any(data < 0)) {
    stop("`data` must be a nonempty numeric matrix of finite, nonnegative values.")
  }

  if (any(rowSums(data) == 0)) {
    stop("Each sample must contain at least one positive value.")
  }

  if (!is.null(pseudocount) &&
      (!is.numeric(pseudocount) || length(pseudocount) != 1L ||
       !is.finite(pseudocount) || pseudocount <= 0)) {
    stop("`pseudocount` must be NULL or a single positive finite number.")
  }

  # Handle zeros on the original input scale
  comp.data <- data
  if (any(data == 0)) {
    if (is.null(pseudocount)) {
      pseudocount <- switch(input_type,
                            count = 0.5,
                            composition = min(data[data > 0]) / 2)
    }
    # zero-handling method: additive pseudocount / zero replacement
    if (zero_method == "additive") {
      comp.data <- data + pseudocount
    } else {
      comp.data[data == 0] <- pseudocount
    }
  }

  # Normalize each sample to sum to one
  comp.data <- comp.data / rowSums(comp.data)

  # Perform repeated CCLasso estimation
  est <- repeat_cclasso(comp.data = comp.data, n_runs = n_runs,
                        seed = seed, lam_int = lam_int)
  lambda <- est[[1]]$lambda
  p_list <- lapply(est, function(x) x$p_vals_restored)
  keep <- !sapply(p_list, is.null)
  if (!any(keep)) return(NULL)

  # Extract p-value and the corresponding correlation matrices
  p_list <- p_list[keep]
  cor_list <- lapply(est[keep], function(x) x$cor_restored)

  # Aggregate correlation estimates entry-wise using the median
  cor_med <- apply(simplify2array(cor_list), c(1, 2), median)

  # Combine p-values entry-wise using the Cauchy combination procedure
  p_comb <- cauchy_comb_list2mat(p_list)

  # Optionally adjust combined p-values for multiple testing
  if (fdr) {
    p_adj <- adjust_p_matrix(p_comb)
  } else {
    p_adj <- p_comb
  }

  if (!is.null(colnames(data))) {
    dimnames(cor_med) <- dimnames(p_adj) <-
      list(colnames(data), colnames(data))
  }

  structure(
    list(
      corr = cor_med,
      p_vals = p_adj,
      lambda = lambda
    ),
    class = "rCCLasso",
    fdr = fdr
  )
}


# ---- Repeated CCLasso estimation --------------------------------------------

#' Perform Repeated CCLasso Runs
#'
#' Runs CCLasso independently using run-specific random seeds and stores
#' the correlation matrix, p-value matrix, and selected tuning parameter
#' from each successful run.
#'
#' @param comp.data A numeric compositional data matrix with samples in rows
#'   and variables or taxa in columns.
#' @param n_runs Number of independent CCLasso runs.
#' @param lam_int A numeric vector of length two specifying the tuning-parameter
#'   search interval.
#' @param seed Random seed used to generate run-specific random seeds.
#'
#' @return A list of length `n_runs`. Each successful element contains:
#' \describe{
#'   \item{cor_restored}{The CCLasso-estimated correlation matrix.}
#'   \item{p_vals_restored}{The corresponding p-value matrix.}
#'   \item{lambda}{The selected tuning parameter.}
#' }
#'
#' Failed runs or runs containing missing p-values are stored as `NULL`.
#'
#' @keywords internal
repeat_cclasso <- function(comp.data, n_runs = 100,
                           lam_int = c(1e-4, 1),
                           seed = 123) {
  # Initialize storage for repeated CCLasso results
  results_list <- vector("list", n_runs)

  # Generate a distinct random seed for each CCLasso run
  set.seed(seed)
  seeds <- sample(1:1e6, n_runs, replace = FALSE)

  for (i in 1:n_runs) {
    # Set the run-specific random seed and fit CCLasso
    set.seed(seeds[i])
    res <- cclasso(x = comp.data, lam_int = lam_int)

    # Exclude runs containing missing p-values
    check_na=any(is.na(res$p_vals))
    if (check_na) res=NULL

    # Store results
    if (!is.null(res)) {
      cor_restored <- res$cor_w
      p_restored <- res$p_vals
      #Save results
      results_list[[i]] <- list(cor_restored = cor_restored, p_vals_restored = p_restored,
        lambda=res$lambda)
    }
  }

  return(results_list)
}

# ---- Cauchy p-value combination ---------------------------------------------

#' Combine P-values Using the Cauchy Method
#'
#' Combines a vector of potentially dependent p-values using the Cauchy
#' combination statistic. A stability criterion is additionally imposed:
#' when the combined p-value is significant, at least a specified fraction
#' of the individual p-values must also be significant.
#'
#' @param p_vals A numeric vector of p-values.
#' @param alpha Significance level used for both the combined p-value and
#'   individual p-values. Default is `0.05`.
#' @param min_sig_fraction Minimum fraction of individual runs required to
#'   have p-values no greater than `alpha`. Default is `0.05`.
#'
#' @return A single combined p-value.
#'
#' @details
#' P-values are truncated to the interval
#' \eqn{[10^{-16}, 1-10^{-16}]} to avoid infinite values under the Cauchy
#' transformation.
#'
#' When the Cauchy-combined p-value is significant but the number of
#' individually significant runs is below the required threshold, the
#' returned value is set to `0.1`.
#'
#' @keywords internal
cauchy_comb <- function(p_vals, alpha = 0.05,
                        min_sig_fraction = 0.05) {

  # Truncate extreme p-values to avoid infinite Cauchy statistics
  p_vals <- pmin(pmax(p_vals, 1e-16), 1 - 1e-16)

  # Calculate the Cauchy combination statistic
  t_stat <- sum((1 / length(p_vals)) * tan((0.5 - p_vals) * pi))

  #Convert the Cauchy statistic to a combined p-value
  comb_p <- 0.5 - atan(t_stat) / pi

  # Stability criterion: ensure the count of significant runs (num_sig) exceeds the threshold (thr)
  num_sig <- sum(p_vals <= alpha)
  thr <- min_sig_fraction * length(p_vals)

  if (comb_p > alpha) {
    final_p = comb_p
  } else final_p = ifelse(num_sig >= thr, comb_p, 0.1)#0.1/0.5

  return(final_p)
}

#' Combine a List of P-value Matrices
#'
#' Applies the Cauchy combination procedure entry-wise to a list of p-value
#' matrices obtained from repeated CCLasso runs.
#'
#' @param p_vals_list A list of p-value matrices with identical dimensions.
#'
#' @return A matrix containing the entry-wise combined p-values.
#'
#' @keywords internal
cauchy_comb_list2mat <- function(p_vals_list) {
  p_vals_array <- simplify2array(p_vals_list)
  combined_matrix <- apply(p_vals_array, MARGIN = c(1, 2), FUN = cauchy_comb)
  return(combined_matrix)
}

# ---- Multiple-testing adjustment --------------------------------------------

#' Adjust a Symmetric P-value Matrix
#'
#' Applies a multiple-testing adjustment to the unique off-diagonal entries
#' of a symmetric p-value matrix and reconstructs the full symmetric matrix.
#'
#' @param p_mat A square numeric p-value matrix.
#' @param method Multiple-testing adjustment method passed to
#'   [stats::p.adjust()]. Default is `"fdr"`.
#'
#' @return A symmetric matrix of adjusted p-values with diagonal elements
#'   set to one.
#'
#' @keywords internal
#'
#' @importFrom stats p.adjust
adjust_p_matrix <- function(p_mat, method = "fdr") {

  # Validate that the input is a matrix
  if (!is.matrix(p_mat)) {
    stop("Input must be a matrix.")
  }

  # Extract unique off-diagonal p-values from the upper triangle
  upper_idx <- upper.tri(
    p_mat,
    diag = FALSE
  )

  p_vals_vec <- p_mat[upper_idx]

  # Apply the selected multiple testing adjustment
  q_vals_vec <- p.adjust(
    p_vals_vec,
    method = method
  )

  # Initialize the adjusted p-value matrix
  q_mat <- matrix(
    NA,
    nrow = nrow(p_mat),
    ncol = ncol(p_mat)
  )

  rownames(q_mat) <- rownames(p_mat)
  colnames(q_mat) <- colnames(p_mat)

  # Populate the upper triangle
  q_mat[upper_idx] <- q_vals_vec

  # Reflect the upper triangle to obtain a symmetric matrix
  lower_idx <- lower.tri(q_mat)
  q_mat[lower_idx] <- t(q_mat)[lower_idx]

  # Set diagonal values to one
  diag(q_mat) <- 1

  return(q_mat)
}
