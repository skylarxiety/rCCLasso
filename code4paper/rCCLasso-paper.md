
<!-- README.md is generated from README.Rmd. Please edit README.Rmd -->

# Reproducibility Code for rCCLasso

This directory contains the code used for the simulation studies and
real-data analyses presented in:

> Xie T, Zhou J, Wang Y.  
> **rCCLasso: A Robust Framework for Microbial Correlation Network
> Analysis Reveals Age-Related Microbial Dynamics.**  
> *Frontiers in Cellular and Infection Microbiology*. 2026;16:1828471.

The code is provided to facilitate reproduction of the numerical results
and figures reported in the paper.

## File description

### Core functions

| File | Description |
|----|----|
| `cclasso.R` | Implementation of the original CCLasso method. |
| `Functions.R` | Core functions for the rCCLasso procedure and related analyses. |
| `Functions4sim.R` | Utility functions specifically used for the simulation studies. |

These files should be sourced as needed before running the corresponding
analysis scripts.

``` r
source("cclasso.R")
source("Functions.R")
source("Functions4sim.R")
```

### Simulation studies

| File | Description |
|----|----|
| `simu1.R` | Simulation assessing the variability of CCLasso across different random seeds. Corresponds to **Figures 1B and 1C** in the paper. |
| `simu2.R` | Simulation comparing CCLasso and rCCLasso using compositional data generated from a logistic-normal model. Corresponds to **Figures 1E and 1F** in the paper. |
| `simu_LNM.R` | Simulation comparing CCLasso and rCCLasso using compositional data generated from a logistic-normal multinomial model. Corresponds to **Figure S1** in the Supplementary Material. |
| `simu_repeated_runs.R` | Simulation evaluating the performance of rCCLasso under different numbers of repeated CCLasso runs. Corresponds to **Figure S2** in the Supplementary Material. |
| `code4plots.R` | Code for generating the figures from the simulation results presented in the paper. |

### Real-data analysis

| File | Description |
|----|----|
| `americangut.R` | Analysis of the American Gut microbiome data used in the real-data application. |

### Microbiome Data

| File | Description |
|----|----|
| `agp_class_abd.rds` | Processed class-level relative abundance data from the American Gut Project, stratified into seven age groups. |

The simulation scripts can then be used to reproduce the simulation
studies, while `americangut.R` reproduces the real-data analysis.
Figures can be generated using `code4plots.R`.

## rCCLasso R package

The implementation of rCCLasso is also available as an R package. See
the main rCCLasso repository for installation instructions and package
documentation.
