
<!-- README.md is generated from README.Rmd. Please edit that file -->

# rCCLasso

<!-- badges: start -->
<!-- badges: end -->

`rCCLasso` implements **Robust CCLasso**, a statistically rigorous
framework for stabilizing microbial correlation estimation by
integrating CCLasso results across multiple independent runs.

## Features

- Designed for compositional data analysis using relative abundance data
  as input.
- Integrates information across multiple independent CCLasso runs to
  reduce seed-dependent variability.
- Improves the robustness of both correlation estimation and statistical
  inference.

## Installation

You can install the development version of `rCCLasso` from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("YOUR_GITHUB_USERNAME/rCCLasso")
```

Replace `YOUR_GITHUB_USERNAME` with your GitHub username after the
repository has been created.

## Basic usage

``` r
library(rCCLasso)

fit <- rCCLasso(
  comp.data = comp.data,
  n_runs = 100,
  lam_int = c(1e-4, 1),
  seed = 123,
  fdr = TRUE
)

correlation_matrix <- fit$corr
p_value_matrix <- fit$p_vals
```

## Arguments

| Argument | Description |
|----|----|
| `comp.data` | Numeric compositional data matrix with samples in rows and taxa in columns. |
| `n_runs` | Number of independent CCLasso runs. |
| `lam_int` | Search interval for the CCLasso tuning parameter. |
| `seed` | Random seed used to generate run-specific seeds. |
| `fdr` | Whether to apply false discovery rate adjustment. |

## Output

`rCCLasso()` returns a list containing:

| Element | Description |
|----|----|
| `corr` | Aggregated correlation matrix. |
| `p_vals` | Combined p-value matrix, optionally adjusted for multiple testing. |

## Examples

The following example illustrates the basic use of `rCCLasso` on
simulated compositional data.

``` r
n <- 100
p <- 10
set.seed(123)

# Generate logistic-normal compositional data with a chain correlation structures
mu <- runif(p, -1, 1)
sigma0 <- diag(p)
for (j in 1:(p - 1)) {
  sigma0[j, j + 1] <- 0.4
  sigma0[j + 1, j] <- 0.4
}
x <- MASS::mvrnorm(n, mu, sigma0)
x.frac <- exp(x) / rowSums(exp(x))

# Run rCCLasso
fit_sim <- rCCLasso(
  comp.data = x.frac,
  n_runs = 20,
  lam_int = c(1e-4, 1),
  seed = 123,
  fdr = TRUE
)

# Estimated correlation matrix
# fit_sim$corr

# FDR-adjusted combined p-value matrix
# fit_sim$p_vals

# Selected tuning parameter
# fit_sim$lambda
```

Significant microbial associations can be identified at a significance
level of 0.05:

``` r
corr_sig <- fit_sim$corr
off.idx <- row(fit_sim$p_vals) != col(fit_sim$p_vals)
corr_sig[fit_sim$p_vals > 0.05 & off.idx] <- 0

par(mfrow = c(1, 2))

corrplot::corrplot(sigma0, method = "color",tl.cex = 0.7,
  title = "True correlations", mar = c(0, 0, 2, 0))

corrplot::corrplot(corr_sig, method = "color", tl.cex = 0.7,
  title = "Estimated significant correlations", mar = c(0, 0, 2, 0))
```

<img src="man/figures/README-unnamed-chunk-3-1.png" width="100%" />

The left panel shows the true chain correlation structure, while the
right panel shows the correlations identified as significant by rCCLasso
after FDR adjustment.

## Method overview

Despite CCLasso’s rigor and effectiveness in estimating microbial
correlations (Fang et al., 2015), a previously overlooked limitation is
its sensitivity to random seeds, which can lead to variability in
correlation estimates and significance assessments. To address this
issue, rCCLasso integrates information across multiple independent
CCLasso runs. The method proceeds as follows:

1.  **Repeated CCLasso estimation:** Run CCLasso repeatedly using
    different random seeds.
2.  **Correlation estimation:** Aggregate the run-specific correlation
    estimates entry-wise using the median.
3.  **Statistical inference:** Combine run-specific p-values using the
    Cauchy combination test (CCT; Liu and Xie, 2020), which accommodates
    arbitrary dependence structures among the p-values. False discovery
    rate (FDR) adjustment can optionally be applied to the combined
    p-values.

## References

Fang, H., Huang, C., Zhao, H., & Deng, M. (2015). CCLasso: Correlation
inference for compositional data through Lasso. *Bioinformatics*,
31(19), 3172–3180.

Liu, Y., & Xie, J. (2020). Cauchy combination test: A powerful test with
analytic p-value calculation under arbitrary dependency structures.
*Journal of the American Statistical Association*, 115(529), 393–402.

## Citation

If you use `rCCLasso` in your research, please cite:

> Xie T, Zhou J, Wang Y.  
> rCCLasso: A Robust Framework for Microbial Correlation Network
> Analysis Reveals Age-Related Microbial Dynamics.  
> *Frontiers in Cellular and Infection Microbiology*. 2026;16:1828471.  
> <https://doi.org/10.3389/fcimb.2026.1828471>

## Third-party software

This package incorporates the original CCLasso implementation developed
by Huaying Fang.

The incorporated CCLasso code is distributed under the GNU Lesser
General Public License version 3.

## License

This package is distributed under the GNU Lesser General Public License
version 3.
