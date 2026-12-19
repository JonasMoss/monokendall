# monokendall <img src="man/figures/logo.png" align="right" width="140" alt="A puffin climbing a step function" />

[![R CMD check](https://github.com/JonasMoss/monokendall/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/JonasMoss/monokendall/actions/workflows/R-CMD-check.yaml)
[![License: CC0 1.0](https://img.shields.io/badge/license-CC0%201.0-blue.svg)](https://creativecommons.org/publicdomain/zero/1.0/)

**Work in progress · 0.0.2**

How well does the order of `x` predict the order of `y`? **monokendall**
fits a nondecreasing function that can group adjacent values into ties.
Its score measures the fraction of pairwise ordering loss saved over a
constant prediction. Swapping `x` and `y` can change the answer.

## Installation

You'll need a C++17 compiler. On Windows, install [Rtools](https://cran.r-project.org/bin/windows/Rtools/) for your R version.

```r
install.packages("remotes")  # once
remotes::install_github("JonasMoss/monokendall")
```

## Example

```r
library(monokendall)

x <- 1:3
y <- c(0, 0, 1)
mono_tau(x, y, conf_int = FALSE)$estimate  # 1
mono_tau(y, x, conf_int = FALSE)$estimate  # 2/3
```

By default, `mono_tau(x, y)` also requests a 95% confidence interval.
Inference is experimental. See `?mono_tau` for assumptions and
[paper/](paper/) for the derivations and coverage experiments.
