rm(list = ls())
## for figures
library(huge)
library(MASS)
library(corrplot)
library(purrr)
library(ggplot2)
library(tictoc)
library(doParallel)
library(foreach)
library(doSNOW)
library(dplyr)
library(patchwork)
library(ggplot2)
library(dplyr)
library(tidyr)
library(purrr)
library(ggh4x)
####################################################################
####################################################
source("cclasso.R")
cal_type1_power <- function(results_list,
                            corr_true,
                            alpha = 0.05,
                            eps = 1e-12,
                            pval_name = "p_vals_mat",
                            B = NULL) {
  stopifnot(is.matrix(corr_true), nrow(corr_true) == ncol(corr_true))
  p <- nrow(corr_true)

  if (is.null(B)) B <- length(results_list)
  B <- min(B, length(results_list))

  ut <- upper.tri(corr_true, diag = FALSE)

  # Truth: which edges truly exist (H1) vs truly absent (H0)
  true_edge <- ut & (abs(corr_true) > eps)
  null_edge <- ut & !true_edge

  # Count how many times each edge is selected across replicates
  sel_count <- matrix(0L, p, p)

  used <- 0L
  for (b in seq_len(B)) {
    rb <- results_list[[b]]
    if (is.null(rb) || is.null(rb[[pval_name]])) next

    pmat <- rb[[pval_name]]
    if (!is.matrix(pmat) || any(dim(pmat) != c(p, p))) next

    sel <- (pmat < alpha) & ut  # selected edges this replicate (upper triangle only)

    sel_count[sel] <- sel_count[sel] + 1L
    used <- used + 1L
  }

  if (used == 0L) stop("No valid replicates found (missing p-value matrices or wrong dimensions).")

  # Per-edge counts
  type1_count_mat <- matrix(NA_integer_, p, p)
  power_count_mat <- matrix(NA_integer_, p, p)

  type1_count_mat[null_edge] <- sel_count[null_edge]   # false positives counts per null edge
  power_count_mat[true_edge] <- sel_count[true_edge]   # true positives counts per true edge

  # Also provide per-edge frequencies (counts / used)
  type1_rate_mat <- type1_count_mat
  power_rate_mat <- power_count_mat
  type1_rate_mat[null_edge] <- type1_count_mat[null_edge] / used
  power_rate_mat[true_edge] <- power_count_mat[true_edge] / used

  # Convenient vectors (upper-tri only) for boxplots
  type1_counts_vec <- type1_count_mat[null_edge]
  power_counts_vec <- power_count_mat[true_edge]
  type1_rates_vec  <- type1_rate_mat[null_edge]
  power_rates_vec  <- power_rate_mat[true_edge]

  list(
    used_reps = used,
    sel_count_mat = sel_count,          # counts of being selected for all upper-tri edges
    true_edge_mask = true_edge,
    null_edge_mask = null_edge,

    type1_count_mat = type1_count_mat,  # only defined on null edges (others NA)
    power_count_mat = power_count_mat,  # only defined on true edges (others NA)

    type1_rate_mat  = type1_rate_mat,   # counts/used, only on null edges
    power_rate_mat  = power_rate_mat,   # counts/used, only on true edges

    type1_counts = type1_counts_vec,    # vector over null edges
    power_counts = power_counts_vec,    # vector over true edges
    type1_rates  = type1_rates_vec,     # vector over null edges
    power_rates  = power_rates_vec      # vector over true edges
  )
}
error_rates <- function(p_list, sigma_true) {
  idx <- upper.tri(sigma_true, diag = FALSE)
  true_edges <- sigma_true[idx] != 0
  preds_mapped <- sapply(p_list, function(m) m[idx] <= 0.05)
  rates <- rowMeans(preds_mapped)
  return(list(
    type1_vec = rates[!true_edges],
    power_vec = rates[true_edges]
  ))
}


## LN data
res_n500_p20 <- readRDS("./results/n500_p20.rds")
res_n500_p50 <- readRDS("./results/n500_p50.rds")

## LNM data
res_n500_p20 <- readRDS("./results/data2_n500_p20.rds")
res_n500_p50 <- readRDS("./results/data2_n500_p50.rds")

## runs = 50/200
#res_n500_p20 <- readRDS("./results/runs_50_n500_p20.rds")
#res_n500_p50 <- readRDS("./results/runs_50_n500_p50.rds")
res_n500_p20 <- readRDS("./results/runs_200_n500_p20.rds")
res_n500_p50 <- readRDS("./results/runs_200_n500_p50.rds")

sigma0_list <- readRDS("./results/sigma0_list.rds")
type <- c("band", "hub", "block")
pv <- c(20,50)
names(res_n500_p20) <- names(res_n500_p50) <- type
names(sigma0_list$p20) <- names(sigma0_list$p50) <- c("random", "neighbor", "band", "hub", "block")
################################################################################


################################################################################
##########                         LN data                            ########## 
################################################################################
res <- list()
for (i in 1:3) {
  Type <- type[i]
  res[[Type]] <- list()
  p_list.cc <- lapply(res_n500_p20[[Type]], function(x) x$p_cc)
  p_list.rcc <- lapply(res_n500_p20[[Type]], function(x) x$p_comb)
  rates.cc <- error_rates(p_list.cc,sigma0_list$p20[[Type]])
  rates.rcc <- error_rates(p_list.rcc,sigma0_list$p20[[Type]])
  res[[Type]][["type1err.cc"]] <- rates.cc$type1_vec
  res[[Type]][["type1err.rcc"]] <- rates.rcc$type1_vec
  res[[Type]][["power.cc"]] <- rates.cc$power_vec
  res[[Type]][["power.rcc"]] <- rates.rcc$power_vec
}

plot_list <- list()
for (Type in names(res)) {
  t1 <- data.frame(
    Value = c(res[[Type]]$type1err.cc, res[[Type]]$type1err.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$type1err.cc), length(res[[Type]]$type1err.rcc))),
    Structure = Type,
    Metric = "Type I Error"
  )
  pw <- data.frame(
    Value = c(res[[Type]]$power.cc, res[[Type]]$power.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$power.cc), length(res[[Type]]$power.rcc))),
    Structure = Type,
    Metric = "Power"
  )
  plot_list[[Type]] <- rbind(t1, pw)
}

final_df <- do.call(rbind, plot_list)

ggplot(final_df, aes(x = factor(Structure, levels = c("block", "band", "hub")), y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.size = 1) +
  geom_hline(data = data.frame(Metric = "Type I Error", yint = 0.05),
             aes(yintercept = yint),
             color = "red", linetype = "dashed") +
  facet_wrap(~Metric, scales = "free_y", ncol = 1) +
  facetted_pos_scales(
    y = list(
      Metric == "Power" ~ scale_y_continuous(limits = c(0.2, 1), breaks = seq(0.2, 1, 0.2)),
      Metric == "Type I Error" ~ scale_y_continuous(limits = c(0, 0.3), breaks = seq(0, 0.3, 0.05))
      #Metric == "Power" ~ scale_y_continuous(limits = c(0.5, 1.0), breaks = seq(0.5, 1, 0.1)),
      #Metric == "Type I Error" ~ scale_y_continuous(limits = c(0, 0.3), breaks = seq(0, 0.3, 0.05))
    )
  ) +
  theme_bw(base_size = 18) +
  scale_fill_manual(values = c("CCLasso" = "#69b3a2", "rCCLasso" = "#404080")) +
  labs(title = "(n, p) = (500, 20)", x = "Network Structure", y = "Rate") +
  theme(legend.position = "top")


################################################################################

res <- list()
for (i in 1:3) {
  Type <- type[i]
  res[[Type]] <- list()
  p_list.cc <- lapply(res_n500_p50[[Type]], function(x) x$p_cc)
  p_list.rcc <- lapply(res_n500_p50[[Type]], function(x) x$p_comb)
  rates.cc <- error_rates(p_list.cc,sigma0_list$p50[[Type]])
  rates.rcc <- error_rates(p_list.rcc,sigma0_list$p50[[Type]])
  res[[Type]][["type1err.cc"]] <- rates.cc$type1_vec
  res[[Type]][["type1err.rcc"]] <- rates.rcc$type1_vec
  res[[Type]][["power.cc"]] <- rates.cc$power_vec
  res[[Type]][["power.rcc"]] <- rates.rcc$power_vec
}

plot_list <- list()
for (Type in names(res)) {
  t1 <- data.frame(
    Value = c(res[[Type]]$type1err.cc, res[[Type]]$type1err.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$type1err.cc), length(res[[Type]]$type1err.rcc))),
    Structure = Type,
    Metric = "Type I Error"
  )
  pw <- data.frame(
    Value = c(res[[Type]]$power.cc, res[[Type]]$power.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$power.cc), length(res[[Type]]$power.rcc))),
    Structure = Type,
    Metric = "Power"
  )
  plot_list[[Type]] <- rbind(t1, pw)
}

final_df <- do.call(rbind, plot_list)

ggplot(final_df, aes(x = factor(Structure, levels = c("block", "band", "hub")), y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.size = 1) +
  geom_hline(data = data.frame(Metric = "Type I Error", yint = 0.05),
             aes(yintercept = yint),
             color = "red", linetype = "dashed") +
  facet_wrap(~Metric, scales = "free_y", ncol = 1) +
  facetted_pos_scales(
    y = list(
      Metric == "Power" ~ scale_y_continuous(limits = c(0.2, 1), breaks = seq(0.2, 1, 0.2)),
      Metric == "Type I Error" ~ scale_y_continuous(limits = c(0, 0.3), breaks = seq(0, 0.3, 0.05))
    )
  ) +
  theme_bw(base_size = 18) +
  scale_fill_manual(values = c("CCLasso" = "#69b3a2", "rCCLasso" = "#404080")) +
  labs(title = "(n, p) = (500, 50)", x = "Network Structure", y = "Rate") +
  theme(legend.position = "top")





################################################################################
##########                        LNM data                            ########## 
################################################################################
res <- list()
for (i in 1:3) {
  Type <- type[i]
  res[[Type]] <- list()
  p_list.cc <- lapply(res_n500_p20[[Type]], function(x) x$p_cc)
  p_list.rcc <- lapply(res_n500_p20[[Type]], function(x) x$p_comb)
  rates.cc <- error_rates(p_list.cc,sigma0_list$p20[[Type]])
  rates.rcc <- error_rates(p_list.rcc,sigma0_list$p20[[Type]])
  res[[Type]][["type1err.cc"]] <- rates.cc$type1_vec
  res[[Type]][["type1err.rcc"]] <- rates.rcc$type1_vec
  res[[Type]][["power.cc"]] <- rates.cc$power_vec
  res[[Type]][["power.rcc"]] <- rates.rcc$power_vec
}

plot_list <- list()
for (Type in names(res)) {
  t1 <- data.frame(
    Value = c(res[[Type]]$type1err.cc, res[[Type]]$type1err.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$type1err.cc), length(res[[Type]]$type1err.rcc))),
    Structure = Type,
    Metric = "Type I Error"
  )
  pw <- data.frame(
    Value = c(res[[Type]]$power.cc, res[[Type]]$power.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$power.cc), length(res[[Type]]$power.rcc))),
    Structure = Type,
    Metric = "Power"
  )
  plot_list[[Type]] <- rbind(t1, pw)
}

final_df <- do.call(rbind, plot_list)

ggplot(final_df, aes(x = factor(Structure, levels = c("block", "band", "hub")), y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.size = 1) +
  geom_hline(data = data.frame(Metric = "Type I Error", yint = 0.05),
             aes(yintercept = yint),
             color = "red", linetype = "dashed") +
  facet_wrap(~Metric, scales = "free_y", ncol = 1) +
  facetted_pos_scales(
    y = list(
      Metric == "Power" ~ scale_y_continuous(limits = c(0.2, 1), breaks = seq(0.2, 1, 0.2)),
      Metric == "Type I Error" ~ scale_y_continuous(limits = c(0, 0.3), breaks = seq(0, 0.3, 0.05))
    )
  ) +
  theme_bw(base_size = 18) +
  scale_fill_manual(values = c("CCLasso" = "#69b3a2", "rCCLasso" = "#404080")) +
  labs(title = "LNM; (500, 20)", x = "Network Structure", y = "Rate") +
  theme(legend.position = "top")
################################################################################
res <- list()
for (i in 1:3) {
  Type <- type[i]
  res[[Type]] <- list()
  p_list.cc <- lapply(res_n500_p50[[Type]], function(x) x$p_cc)
  p_list.rcc <- lapply(res_n500_p50[[Type]], function(x) x$p_comb)
  rates.cc <- error_rates(p_list.cc,sigma0_list$p50[[Type]])
  rates.rcc <- error_rates(p_list.rcc,sigma0_list$p50[[Type]])
  res[[Type]][["type1err.cc"]] <- rates.cc$type1_vec
  res[[Type]][["type1err.rcc"]] <- rates.rcc$type1_vec
  res[[Type]][["power.cc"]] <- rates.cc$power_vec
  res[[Type]][["power.rcc"]] <- rates.rcc$power_vec
}

plot_list <- list()
for (Type in names(res)) {
  t1 <- data.frame(
    Value = c(res[[Type]]$type1err.cc, res[[Type]]$type1err.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$type1err.cc), length(res[[Type]]$type1err.rcc))),
    Structure = Type,
    Metric = "Type I Error"
  )
  pw <- data.frame(
    Value = c(res[[Type]]$power.cc, res[[Type]]$power.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$power.cc), length(res[[Type]]$power.rcc))),
    Structure = Type,
    Metric = "Power"
  )
  plot_list[[Type]] <- rbind(t1, pw)
}

final_df <- do.call(rbind, plot_list)

ggplot(final_df, aes(x = factor(Structure, levels = c("block", "band", "hub")), y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.size = 1) +
  geom_hline(data = data.frame(Metric = "Type I Error", yint = 0.05),
             aes(yintercept = yint),
             color = "red", linetype = "dashed") +
  facet_wrap(~Metric, scales = "free_y", ncol = 1) +
  facetted_pos_scales(
    y = list(
      Metric == "Power" ~ scale_y_continuous(limits = c(0.2, 1), breaks = seq(0.2, 1, 0.2)),
      Metric == "Type I Error" ~ scale_y_continuous(limits = c(0, 0.3), breaks = seq(0, 0.3, 0.05))
    )
  ) +
  theme_bw(base_size = 18) +
  scale_fill_manual(values = c("CCLasso" = "#69b3a2", "rCCLasso" = "#404080")) +
  labs(title = "LNM; (500, 50)", x = "Network Structure", y = "Rate") +
  theme(legend.position = "top")

################################################################################
##########               LN data, runs = 50/200                       ########## 
################################################################################

res <- list()
for (i in 1:3) {
  Type <- type[i]
  res[[Type]] <- list()
  p_list.cc <- lapply(res_n500_p20[[Type]], function(x) x$p_cc)
  p_list.rcc <- lapply(res_n500_p20[[Type]], function(x) x$p_comb)
  rates.cc <- error_rates(p_list.cc,sigma0_list$p20[[Type]])
  rates.rcc <- error_rates(p_list.rcc,sigma0_list$p20[[Type]])
  res[[Type]][["type1err.cc"]] <- rates.cc$type1_vec
  res[[Type]][["type1err.rcc"]] <- rates.rcc$type1_vec
  res[[Type]][["power.cc"]] <- rates.cc$power_vec
  res[[Type]][["power.rcc"]] <- rates.rcc$power_vec
}

plot_list <- list()
for (Type in names(res)) {
  t1 <- data.frame(
    Value = c(res[[Type]]$type1err.cc, res[[Type]]$type1err.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$type1err.cc), length(res[[Type]]$type1err.rcc))),
    Structure = Type,
    Metric = "Type I Error"
  )
  pw <- data.frame(
    Value = c(res[[Type]]$power.cc, res[[Type]]$power.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$power.cc), length(res[[Type]]$power.rcc))),
    Structure = Type,
    Metric = "Power"
  )
  plot_list[[Type]] <- rbind(t1, pw)
}

final_df <- do.call(rbind, plot_list)

ggplot(final_df, aes(x = factor(Structure, levels = c("block", "band", "hub")), y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.size = 1) +
  geom_hline(data = data.frame(Metric = "Type I Error", yint = 0.05),
             aes(yintercept = yint),
             color = "red", linetype = "dashed") +
  facet_wrap(~Metric, scales = "free_y", ncol = 1) +
  facetted_pos_scales(
    y = list(
      Metric == "Power" ~ scale_y_continuous(limits = c(0.2, 1), breaks = seq(0.2, 1, 0.2)),
      Metric == "Type I Error" ~ scale_y_continuous(limits = c(0, 0.3), breaks = seq(0, 0.3, 0.05))
    )
  ) +
  theme_bw(base_size = 18) +
  scale_fill_manual(values = c("CCLasso" = "#69b3a2", "rCCLasso" = "#404080")) +
  labs(title = "B = 200; (500, 20)", x = "Network Structure", y = "Rate") +
  theme(legend.position = "top")
################################################################################
res <- list()
for (i in 1:3) {
  Type <- type[i]
  res[[Type]] <- list()
  p_list.cc <- lapply(res_n500_p50[[Type]], function(x) x$p_cc)
  p_list.rcc <- lapply(res_n500_p50[[Type]], function(x) x$p_comb)
  rates.cc <- error_rates(p_list.cc,sigma0_list$p50[[Type]])
  rates.rcc <- error_rates(p_list.rcc,sigma0_list$p50[[Type]])
  res[[Type]][["type1err.cc"]] <- rates.cc$type1_vec
  res[[Type]][["type1err.rcc"]] <- rates.rcc$type1_vec
  res[[Type]][["power.cc"]] <- rates.cc$power_vec
  res[[Type]][["power.rcc"]] <- rates.rcc$power_vec
}

plot_list <- list()
for (Type in names(res)) {
  t1 <- data.frame(
    Value = c(res[[Type]]$type1err.cc, res[[Type]]$type1err.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$type1err.cc), length(res[[Type]]$type1err.rcc))),
    Structure = Type,
    Metric = "Type I Error"
  )
  pw <- data.frame(
    Value = c(res[[Type]]$power.cc, res[[Type]]$power.rcc),
    Method = rep(c("CCLasso", "rCCLasso"), c(length(res[[Type]]$power.cc), length(res[[Type]]$power.rcc))),
    Structure = Type,
    Metric = "Power"
  )
  plot_list[[Type]] <- rbind(t1, pw)
}

final_df <- do.call(rbind, plot_list)

ggplot(final_df, aes(x = factor(Structure, levels = c("block", "band", "hub")), y = Value, fill = Method)) +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.size = 1) +
  geom_hline(data = data.frame(Metric = "Type I Error", yint = 0.05),
             aes(yintercept = yint),
             color = "red", linetype = "dashed") +
  facet_wrap(~Metric, scales = "free_y", ncol = 1) +
  facetted_pos_scales(
    y = list(
      Metric == "Power" ~ scale_y_continuous(limits = c(0.2, 1), breaks = seq(0.2, 1, 0.2)),
      Metric == "Type I Error" ~ scale_y_continuous(limits = c(0, 0.3), breaks = seq(0, 0.3, 0.05))
    )
  ) +
  theme_bw(base_size = 18) +
  scale_fill_manual(values = c("CCLasso" = "#69b3a2", "rCCLasso" = "#404080")) +
  labs(title = "B = 200; (500, 50)", x = "Network Structure", y = "Rate") +
  theme(legend.position = "top")

















