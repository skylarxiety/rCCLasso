
<!-- README.md is generated from README.Rmd. Please edit that file -->

# rCCLasso

<!-- badges: start -->
<!-- badges: end -->

`rCCLasso` implements **Robust CCLasso**, a statistically rigorous
framework for stabilizing microbial correlation estimation by
integrating CCLasso results across multiple independent runs.

## Features

- Designed for compositional data analysis, supporting both count and
  relative abundance data as input.
- Integrates information across multiple independent CCLasso runs to
  reduce seed-dependent variability.
- Improves the robustness of both correlation estimation and statistical
  inference.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("skylarxiety/rCCLasso")
```

## Basic usage

The `rCCLasso()` function accepts both count and compositional data as
input. The input should be a numeric matrix with samples in rows and
taxa in columns.

``` r
library(rCCLasso)

# Count data
fit_count <- rCCLasso(
  data = counts,
  input_type = "count")

# Compositional data (relative abundances)
fit_comp <- rCCLasso(
  data = composition,
  input_type = "composition")

# Visualize the estimated networks
plot(fit_count)
plot(fit_comp)
```

By default, `rCCLasso()` automatically handles zeros, performs 100
repeated CCLasso runs, and applies false discovery rate (FDR)
adjustment. These settings can be customized using the arguments
described below.

## Arguments

| Argument | Default | Description |
|----|----|----|
| `data` | Required | Numeric matrix of counts or relative abundances. |
| `n_runs` | `100` | Number of CCLasso runs. |
| `lam_int` | `c(1e-4, 1)` | Search interval for the tuning parameter. |
| `seed` | `123` | Seed for generating run-specific seeds. |
| `fdr` | `TRUE` | Apply Benjamini-Hochberg adjustment across unique taxon pairs. |
| `input_type` | `"count"` | Type of input data. Options are `"count"` for raw count data and `"composition"` for relative abundance data. |
| `pseudocount` | `NULL` | Automatic value or a positive number on the input scale. |
| `zero_method` | `"additive"` | Method for handling zeros. If the input matrix contains zeros, `"additive"` adds the pseudocount to all entries, whereas `"replacement"` replaces only zero entries with the pseudocount. |

### Zero handling

Zeros are common in microbiome data and must be addressed before
applying logarithmic transformations. If the input matrix contains
zeros, `rCCLasso` provides two options for handling them:

- `"additive"` (default): Adds a pseudocount to all entries of the input
  matrix.
- `"replacement"`: Replaces only zero entries with a pseudocount,
  leaving nonzero entries unchanged.

The default pseudocount depends on the input type:

- `"count"`: 0.5.
- `"composition"`: Half the smallest positive entry in the entire input
  matrix.

Users can also specify a custom positive value through the `pseudocount`
argument. If the input matrix contains no zeros, no pseudocount is
applied. For both input types, the data are subsequently normalized by
dividing each row by its sum to obtain compositional data.

## Output

`rCCLasso()` returns a list containing:

| Element  | Description                                      |
|----------|--------------------------------------------------|
| `corr`   | Aggregated correlation matrix.                   |
| `p_vals` | Combined p-values, FDR-adjusted if `fdr = TRUE`. |
| `lambda` | Selected tuning parameter.                       |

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
  data = x.frac,
  n_runs = 20,
  lam_int = c(1e-4, 1),
  seed = 123,
  fdr = TRUE,
  input_type = "composition")

# Estimated correlation matrix
# fit_sim$corr

# FDR-adjusted combined p-value matrix
# fit_sim$p_vals

# Selected tuning parameter
# fit_sim$lambda
```

### Network visualization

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

In addition to heatmaps, `rCCLasso` provides a `plot()` method for
conveniently visualizing estimated correlation networks and
statistically significant associations.

``` r
net <- plot(fit_sim, alpha = 0.05)
```

<img src="man/figures/README-networks-1.png" width="100%" />

The left panel shows the estimated correlation network, including all
edges with absolute correlations greater than `eps` (default `1e-12`).
The right panel shows the significant correlation network, retaining
only edges with `p_vals <= alpha`.

The `plot()` method also supports different network layouts,
significance thresholds, and visualization options.

``` r
# Display the correlation network with an absolute correlation threshold
plot(fit_sim, type = "corr", eps = 0.1)

# Display the significant correlation network
plot(fit_sim, type = "significant", alpha = 0.01)

# Use a spring layout with customized titles
plot(fit_sim, layout = "spring",
     main = c("Correlation Network", "Significant Network"))

# Customize node groups and colors
groups <- rep(c("A", "B"), each = 5)
plot(fit_sim, group = groups,
     group_colors = c(A = "steelblue", B = "orange"))

# Display numeric legends for edge width and node size
plot(fit_sim, numeric_legend = TRUE)

# Extract significant edges and node strengths
net$significant$edges
net$significant$strength
```

For a complete list of available plotting options, see `?plot.rCCLasso`.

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
