sim.cc=function(sim_seed=123,n,p,sigma0=gen_random(p),n_runs=100){
  ##set global seed and generate comp data
  set.seed(sim_seed)
  x <- mvrnorm(n = n, mu = mu, Sigma = sigma0)
  x.frac <- exp(x) / rowSums(exp(x))
  
  ##cclasso
  est.cc <- cclasso(x = x.frac, counts = F)
  cor_cc <- est.cc$cor_w
  p_cc <- est.cc$p_vals
  
  ##rcclasso
  est.perm.cc <- repeat_cclasso(comp.data = x.frac, n_runs = n_runs, seed = sim_seed)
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
