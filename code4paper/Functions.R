## Functions
library(huge)
library(MASS)
library(corrplot)
library(purrr)
library(ggplot2)
library(tictoc)
library(doParallel)
library(foreach)
library(doSNOW)


####################################################
repeat_cclasso <- function(comp.data, n_runs = 100, lam_int = c(1e-4, 1), seed = 123) {
  #comp.data: n x p compositional data
  results_list <- vector("list", n_runs)
  set.seed(seed)
  seeds <- sample(1:1e6, n_runs, replace = FALSE)
  for (i in 1:n_runs) {
    set.seed(seeds[i])
    res <- cclasso(x = comp.data, lam_int = lam_int)
    check_na=any(is.na(res$p_vals))
    if (check_na) res=NULL
    #Restoration  
    if (!is.null(res)) {
      cor_restored <- res$cor_w
      p_restored <- res$p_vals
      #Save results   
      results_list[[i]] <- list(cor_restored = cor_restored, p_vals_restored = p_restored,
        lambda=res$lambda)
    }
    #if (i %% (10*n_perms/100) == 0) print(paste0(i,"%"))
    #if (i %% (n_runs) == 0) print("Done.")
  }
  return(results_list)
}

cauchy_comb <- function(p_vals, alpha = 0.05, min_sig_fraction = 0.05) {
  p_vals <- pmin(pmax(p_vals, 1e-16), 1 - 1e-16)
  t_stat <- sum((1 / length(p_vals)) * tan((0.5 - p_vals) * pi))
  comb_p <- 0.5 - atan(t_stat) / pi
  
  # Stability check: ensure the count of significant runs (num_sig) exceeds the threshold (thr)
  num_sig <- sum(p_vals <= alpha)
  thr <- min_sig_fraction * length(p_vals)
  
  if (comb_p > alpha) {
    final_p = comb_p
  } else final_p = ifelse(num_sig >= thr, comb_p, 0.1)#0.1/0.5
  return(final_p)
}

cauchy_comb_list2mat=function(p_vals_list){
  p_vals_array <- simplify2array(p_vals_list)
  combined_matrix <- apply(p_vals_array, MARGIN = c(1, 2), FUN = cauchy_comb)
  return(combined_matrix) 
}

rcclasso <- function(comp.data, n_runs = 100, lam_int = c(1e-4, 1), seed = 123, fdr = TRUE) {
  est <- repeat_cclasso(comp.data = comp.data, n_runs = 100, seed = seed)
  p_list <- lapply(est, function(x) {x$p_vals_restored})
  keep   <- !sapply(p_list, is.null)
  if (!any(keep)) return(NULL)
  p_list  <- p_list[keep]
  cor_list <- lapply(est[keep], \(x) x$cor_restored)
  cor_med <- apply(simplify2array(cor_list), c(1, 2), median)
  p_comb  <- cauchy_comb_list2mat(p_list)
  if (fdr) {
    p_adj <- adjust_p_matrix(p_comb)
  } else {
    p_adj <- p_comb
  }
  return(list(corr = cor_med, p_vals = p_adj))
}

adjust_p_matrix <- function(p_mat, method = "fdr") {
  if (!is.matrix(p_mat)) {stop("Input must be a matrix.")}
  upper_idx <- upper.tri(p_mat, diag = FALSE)
  p_vals_vec <- p_mat[upper_idx]
  q_vals_vec <- p.adjust(p_vals_vec, method = method)
  q_mat <- matrix(NA, nrow = nrow(p_mat), ncol = ncol(p_mat))
  rownames(q_mat) <- rownames(p_mat)
  colnames(q_mat) <- colnames(p_mat)
  q_mat[upper_idx] <- q_vals_vec
  lower_idx <- lower.tri(q_mat)
  q_mat[lower_idx] <- t(q_mat)[lower_idx]
  diag(q_mat) <- 1 
  return(q_mat)
}
