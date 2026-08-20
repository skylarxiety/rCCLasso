####################################################
#' Robust CCLasso Estimation
#'
#' Implements Robust CCLasso (`rCCLasso`), a statistically rigorous framework
#' for stabilizing microbial correlation estimation by integrating CCLasso
#' results across multiple independent runs. The method aggregates sparse
#' correlation estimates using an entry-wise median and combines run-specific
#' p-values using the Cauchy combination test. An optional false discovery rate
#' adjustment can be applied to the combined p-value matrix.
#' @param comp.data A numeric compositional data matrix with samples in rows
#'   and variables or taxa in columns.
#' @param n_runs Number of independent CCLasso runs. Default is `100`.
#' @param lam_int A numeric vector of length two specifying the search interval
#'   for the CCLasso tuning parameter. Default is `c(1e-4, 1)`.
#' @param seed Random seed used to generate run-specific random seeds.
#'   Default is `123`.
#' @param fdr Logical; whether to apply an FDR adjustment to the combined
#'   p-values. Default is `TRUE`.
#'
#' @return A list containing:
#' \describe{
#'   \item{corr}{The entry-wise median correlation matrix across successful
#'   CCLasso runs.}
#'   \item{p_vals}{The combined p-value matrix, optionally adjusted for
#'   multiple testing.}
#'   \item{lambda}{The final tuning parameter.}
#' }
#'
#' If all repeated CCLasso runs fail or return missing p-values, the function
#' returns `NULL`.
#'
#' @details
#' Each CCLasso run is performed using a distinct random seed. Runs containing
#' missing p-values are excluded before aggregation. The correlation estimates
#' are summarized using the entry-wise median. The corresponding p-values are
#' aggregated using the Cauchy combination method implemented in
#' [cauchy_comb()].
#'
#' @seealso [repeat_cclasso()], [cauchy_comb()], [adjust_p_matrix()]
#'
#' @export
rCCLasso <- function(comp.data, n_runs = 100,
                    lam_int = c(1e-4, 1),
                    seed = 123,
                    fdr = TRUE) {
  # Perform repeated CCLasso estimation
  est <- repeat_cclasso(comp.data = comp.data, n_runs = n_runs, seed = seed, lam_int = lam_int)
  lambda <- est[[1]]$lambda
  p_list <- lapply(est, function(x) {x$p_vals_restored})
  keep   <- !sapply(p_list, is.null)
  if (!any(keep)) return(NULL)

  # Extract p-value and the corresponding correlation matrices
  p_list  <- p_list[keep]
  cor_list <- lapply(est[keep], \(x) x$cor_restored)

  # Aggregate correlation estimates entry-wise using the median
  cor_med <- apply(simplify2array(cor_list), c(1, 2), median)

  # Combine p-values entry-wise using the Cauchy combination procedure
  p_comb  <- cauchy_comb_list2mat(p_list)

  # Optionally adjust combined p-values for multiple testing
  if (fdr) {
    p_adj <- adjust_p_matrix(p_comb)
  } else {
    p_adj <- p_comb
  }

  return(list(corr = cor_med, p_vals = p_adj, lambda = lambda))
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
