################################################################################
## simulation with microbiome data simulated from LNM
################################################################################
rm(list = ls())
source("cclasso.R")
source("Functions.R")
res=list()
####################################################
sim.cc=function(sim_seed=123,n,p,sigma0=gen_random(p)){
  ##set global seed and generate comp data
  set.seed(sim_seed)
  err <- 1
  z <- matrix(mvrnorm(n, mu, err * sigma0), nrow = n, ncol = p)
  
  prop <- matrix(0, nrow = n, ncol = p)
  prop <- exp(z)/rowSums(exp(z))
  M <- runif(n, 100 * p, 200 * p)
  #M <- runif(n, 100 * p, 200 * p)
  x <- matrix(0, n, p)
  for(i in 1 : n)
  {
    x[i, ] <- rmultinom(1, size = M[i], prob = prop[i, ])
  }
  x[x==0] <- 0.5
  x.frac <- t(apply(x, 1, function(x){x/sum(x)}))
  
  ##cclasso
  est.cc <- cclasso(x = x.frac, counts = F)
  cor_cc <- est.cc$cor_w
  p_cc <- est.cc$p_vals
  
  ##rcclasso
  est.perm.cc <- repeat_cclasso(comp.data = x.frac, n_runs = 100, seed = sim_seed)
  p_list <- lapply(est.perm.cc, function(x) {x$p_vals_restored})
  if (any(sapply(p_list, is.null)))  {
    return(NULL)
  }
  cor_list <- lapply(est.perm.cc, function(x) {x$cor_restored})
  cor_med <- apply(simplify2array(cor_list), c(1, 2), median)
  p_comb <- cauchy_comb_list2mat(p_list)
  res=list(cor_cc = cor_cc,
           p_cc = p_cc,
           cor_med = cor_med,
           p_comb = p_comb)
  return(res)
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
gen_chain <- function(p) {
  mat <- matrix(0, p, p)
  for (i in 1:p) {
    for (j in 1:p) {
      dist <- abs(i - j)
      if (dist == 1) mat[i, j] <- 0.6 
      else if (dist == 2) mat[i, j] <- 0.4 
      else if (dist == 3) mat[i, j] <- 0.3 
    }
  }
  return(make_pd_cor(mat))
}
gen_hub <- function(p) {
  hubs <- sample(1:p, floor(p/10)) 
  others <- setdiff(1:p, hubs)
  mat <- matrix(0, p, p)
  
  for (i in 1:p) {
    for (j in (i+1):p) {
      prob <- 0 
      if (i %in% hubs || j %in% hubs) prob <- 0.8 
      
      if (runif(1) < prob) {
        mat[i, j] <- mat[j, i] <- runif(1,0.5,0.8)*sample(c(1,-1),1) 
      }
    }
  }
  return(make_pd_cor(mat))
}
gen_block <- function(p) {
  mat <- matrix(0, p, p)
  block_size <- p/5
  blocks <- rep(1:5, each = block_size)
  for (i in 1:(p-1)) {
    for (j in (i+1):p) {
      if (blocks[i] == blocks[j]) {
        if (runif(1) < 0.8) mat[i, j] <- mat[j, i] <- 0.8 #if (runif(1) < 0.6) mat[i, j] <- mat[j, i] <- 0.4
      } else {
        if (runif(1) < 0.2) mat[i, j] <- mat[j, i] <- 0 #if (runif(1) < 0.2) mat[i, j] <- mat[j, i] <- 0.2
      }
    }
  }
  return(make_pd_cor(mat))
}
####################################################
## Type: Block
n <- 500
p <- 20
set.seed(123)
mu=runif(p,-1,1)
#sigma0=gen_random(p)
sigma0=gen_block(p)
#sigma0=gen_hub(p)
seed.list=sample(1e3:1e4,size = 150,replace = F)

B=100
cl <- makeCluster(6)
registerDoSNOW(cl)
pb <- txtProgressBar(max = B, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)
results_list3 <- foreach(b = 1:B, 
                         .options.snow = opts,
                         .packages = c("MASS", "huge")) %dopar% {
                           sim.cc(sim_seed = seed.list[b],n,p,sigma0)
                         }
close(pb)
stopCluster(cl)
n500_p20_block=results_list3


####################################################
## Type: Hub
n <- 500
p <- 50
set.seed(123)
mu=runif(p,-1,1)
#sigma0=gen_random(p)
#sigma0=gen_neighbor(p)
sigma0=gen_hub(p)
seed.list=sample(1e3:1e4,size = 150,replace = F)

B=100
cl <- makeCluster(6)
registerDoSNOW(cl)
pb <- txtProgressBar(max = B, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)
results_list3 <- foreach(b = 1:B, 
                         .options.snow = opts,
                         .packages = c("MASS", "huge")) %dopar% {
                           sim.cc(sim_seed = seed.list[b],n,p,sigma0)
                         }
close(pb)
stopCluster(cl)
n500_p20_hub=results_list3

####################################################
## Type: Chain
n <- 500
p <- 20
set.seed(123)
mu=runif(p,-1,1)
#sigma0=gen_random(p)
#sigma0=gen_neighbor(p)
sigma0=gen_chain(p)
seed.list=sample(1e3:1e4,size = 150,replace = F)

B=100
cl <- makeCluster(6)
registerDoSNOW(cl)
pb <- txtProgressBar(max = B, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)
results_list3 <- foreach(b = 1:B, 
                         .options.snow = opts,
                         .packages = c("MASS", "huge")) %dopar% {
                           sim.cc(sim_seed = seed.list[b],n,p,sigma0)
                         }
close(pb)
stopCluster(cl)
n500_p20_chain=results_list3

res_list=list(data2_n500_p20_chain = n500_p20_chain,
              data2_n500_p20_hub = n500_p20_hub,
              data2_n500_p20_block = n500_p20_block)

saveRDS(res_list,file = "./results/data2_n500_p20.rds")






############################################################
## n=500 p=50
############################################################

## Type: Block
n <- 500
p <- 50
set.seed(123)
mu=runif(p,-1,1)
#sigma0=gen_random(p)
sigma0=gen_block(p)
#sigma0=gen_hub(p)
seed.list=sample(1e3:1e4,size = 150,replace = F)

B=100
cl <- makeCluster(6)
registerDoSNOW(cl)
pb <- txtProgressBar(max = B, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)
results_list3 <- foreach(b = 1:B, 
                         .options.snow = opts,
                         .packages = c("MASS", "huge")) %dopar% {
                           sim.cc(sim_seed = seed.list[b],n,p,sigma0)
                         }
close(pb)
stopCluster(cl)
n500_p50_block=results_list3


####################################################
## Type: Hub
gen_hub <- function(p) {
  hubs <- sample(1:p, 3) 
  others <- setdiff(1:p, hubs)
  mat <- matrix(0, p, p)
  
  for (i in 1:p) {
    for (j in (i+1):p) {
      prob <- 0 
      if (i %in% hubs || j %in% hubs) prob <- 0.8
      
      if (runif(1) < prob) {
        mat[i, j] <- mat[j, i] <- runif(1,0.4,0.6)*sample(c(1,-1),1) 
      }
    }
  }
  return(make_pd_cor(mat))
}

n <- 500
p <- 50
set.seed(123)
mu=runif(p,-1,1)
#sigma0=gen_random(p)
#sigma0=gen_neighbor(p)
sigma0=gen_hub(p)
seed.list=sample(1e3:1e4,size = 150,replace = F)

B=100
cl <- makeCluster(6)
registerDoSNOW(cl)
pb <- txtProgressBar(max = B, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)
results_list3 <- foreach(b = 1:B, 
                         .options.snow = opts,
                         .packages = c("MASS", "huge")) %dopar% {
                           sim.cc(sim_seed = seed.list[b],n,p,sigma0)
                         }
close(pb)
stopCluster(cl)
n500_p50_hub=results_list3


####################################################
## Type: Chain
n <- 500
p <- 50
set.seed(123)
mu=runif(p,-1,1)
#sigma0=gen_random(p)
#sigma0=gen_neighbor(p)
sigma0=gen_chain(p)
seed.list=sample(1e3:1e4,size = 150,replace = F)

B=100
cl <- makeCluster(6)
registerDoSNOW(cl)
pb <- txtProgressBar(max = B, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)
results_list3 <- foreach(b = 1:B, 
                         .options.snow = opts,
                         .packages = c("MASS", "huge")) %dopar% {
                           sim.cc(sim_seed = seed.list[b],n,p,sigma0)
                         }
close(pb)
stopCluster(cl)
n500_p50_chain=results_list3


res_list=list(data2_n500_p50_chain = n500_p50_chain,
              data2_n500_p50_hub = n500_p50_hub,
              data2_n500_p50_block = n500_p50_block)


saveRDS(res_list,file = "data2_n500_p50.rds")