# WRS

[![Package version](https://img.shields.io/badge/Package%20version-0.46-brightgreen.svg)](commits/master)
[![R](https://img.shields.io/badge/R-modular%20%2B%20roxygen2-blue.svg)](FUNCTION-REFERENCE.md)

A complete, modularized R package of **Rand R. Wilcox’s** robust statistics functions (v0.46), refactored from `nicebread/WRS` into 20 topic modules in `pkg/R/` with roxygen2 documentation (`1,866` `.Rd` man pages) and a searchable [Function Reference Guide](FUNCTION-REFERENCE.md).

For background on Rand Wilcox’s software and *Introduction to Robust Estimation and Hypothesis Testing (5th Edition)*, see [http://dornsife.usc.edu/labs/rwilcox/software/](http://dornsife.usc.edu/labs/rwilcox/software/).

## Installation

```r
# 1. Install remotes and core required dependencies
install.packages(c("remotes", "MASS", "akima", "robustbase"))

# 2. (Optional, macOS/Linux) Install modernized C++11 accelerators (WRScpp v2.0.0)
remotes::install_github("twobunnyrabbit/WRScpp")

# 3. Install WRS (v0.46) from pkg/ subdirectory
remotes::install_github("twobunnyrabbit/WRS", subdir = "pkg")
```

### Optional Suggested Packages

Many specialized functions use optional CRAN packages. Install any you need on demand, for example:

```r
install.packages(c(
  "cobs", "robust", "mgcv", "scatterplot3d", "quantreg", "rrcov",
  "lars", "pwr", "trimcluster", "mc2d", "psych", "Rfit", "DepthProc",
  "class", "fda", "e1071", "rankFD"
))
```

## Notes

- **Namespace compatibility:** `WRS` and CRAN’s `WRS2` share several function names (`yuen`, `yuenbt`, `wincor`, `winvar`, `trimse`, `mest`) with different signatures (`WRS` uses Wilcox’s native vector/list signatures). Avoid loading both packages in the same R session.
- **Function Reference:** Browse [FUNCTION-REFERENCE.md](FUNCTION-REFERENCE.md) for an organized index of functions across all modules.
- **Credits:** Based on Rand R. Wilcox’s `Rallfun` collection and Felix Schönbrodt’s upstream [`nicebread/WRS`](https://github.com/nicebread/WRS) packaging.
