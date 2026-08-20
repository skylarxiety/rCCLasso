source("cclasso.R")
source("Functions.R")
library(tidyverse)
#######################
# SIMULATION 1-1
#######################
# boxplot demonstrate corr & repeat_cclasso & p

n <- 100
p <- 20
gen_random <- function(p) {
  mat <- matrix(0, p, p)
  for (i in 1:(p-1)) {
    for (j in (i+1):p) {
      if (runif(1) < 0.3) {
        #mat[i, j] <- mat[j, i] <- sample(c(.15, -.15), 1)
        mat[i, j] <- mat[j, i] <- sample(c(1, -1), 1)
      }
    }
  }
  return(make_pd_cor(mat))
}
make_pd_cor <- function(mat) {
  p <- ncol(mat)
  diag(mat) <- 1
  ## increase diag(mat) step by step
  while(min(eigen(mat)$values) < 0.01) {
    diag(mat) <- diag(mat) + 0.1
  }
  cor_mat <- as.matrix(cov2cor(mat))
  return(cor_mat)
}

## settings
set.seed(123)
mu=runif(p,-1,1)
sigma0=gen_random(p)
seed.list=sample(1e3:1e4,size = 150,replace = F)
mu=runif(p,-1,1)
sigma0=gen_random(p)
x <- mvrnorm(n = n, mu = mu, Sigma = sigma0)
x.frac <- exp(x) / rowSums(exp(x))


res.perm.cc <- repeat_cclasso(comp.data = x.frac, n_runs = 100, lam_int = 0.4, seed = 12321)

perm100_log10p_vals=lapply(res.perm.cc, function(x){-log10(x$p_vals_restored)})
p_vals_mat <- sapply(perm100_log10p_vals, function(x) x[upper.tri(x)])
p_vals_var=apply(p_vals_mat, 1, var)
perm100_cor=lapply(res.perm.cc, function(x){x$cor_restored})
cor_mat <- sapply(perm100_cor, function(x) x[upper.tri(x)])
cor_var=apply(cor_mat, 1, var)
num_non0 <- unlist(map(1:100, ~sum(res.perm.cc[[.x]]$cor_restored[upper.tri(res.perm.cc[[.x]]$cor_restored)]!=0)))
df_long <- bind_rows(
  tibble(type = "P_Value_Var", value = p_vals_var),
  tibble(type = "Corr_Var",    value = cor_var),
  tibble(type = "Num_Non0",    value = num_non0)
) %>%
  mutate(type = factor(type, levels = c("Corr_Var","Num_Non0","P_Value_Var")))

facet_labels <- c(
  P_Value_Var = "Variance of -log p_vals",
  Corr_Var    = "Variance of correlation",
  Num_Non0    = "# nonzero entries"
)

ggplot(df_long, aes(x = type, y = value)) +
  geom_boxplot(fill = "grey85") +
  facet_wrap(~type, scales = "free",
             labeller = as_labeller(facet_labels)) +
  theme_bw(base_size = 16) +
  theme(
    legend.position = "none",
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(face = "bold")
  )



#######################
# SIMULATION 1-2
#######################
# histogram demonstrate p
## settings
fit.perm.cc1 <- repeat_cclasso(comp.data = x.frac, n_runs = 100, seed = 12321)
p_mat <- sapply(fit.perm.cc1, function(x){
  x=x$p_vals_restored
  x[upper.tri(x,diag = F)]})

cauchy.p=apply(p_mat, 1, function(x){cauchy_comb(p_vals = x, min_sig_fraction = 0)})
num.sig.p=cbind(apply(p_mat, 1, function(x){sum(x<=0.05)}), cauchy.p<=0.05)
unlist(map(1:100, ~sum(fit.perm.cc1[[.x]]$cor_restored[upper.tri(fit.perm.cc1[[.x]]$cor_restored)]==0)))


df <- data.frame(p = p_mat[110,])

ggplot(df, aes(x = p)) +
  geom_histogram(
    binwidth = 0.01, boundary = 0, closed = "left",
    color = "grey20", fill = "grey85", linewidth = 0.3
  ) +
  geom_vline(xintercept = 0.05, linetype = 2, linewidth = 0.6) +
  scale_x_continuous(limits = c(0, 0.20), breaks = seq(0, 0.2, 0.05)) +
  labs(
    x = "P-value (across 100 runs)",
    y = "Frequency",
    title = paste0("# Sig = ",num.sig.p[110,1])) +
  theme_classic(base_size = 18)




