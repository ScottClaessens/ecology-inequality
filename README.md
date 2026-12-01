# Ecology and social inequality in human societies

## Getting Started

### System requirements

This software has been tested on a MacBook Pro.

### Installation

To run this code, you will need to [install R](https://www.r-project.org/) and 
the following R packages:

```r
# install cran packages
install.packages(
  c("ape", "BiocManager", "bayesplot", "phangorn", "posterior", 
    "rnaturalearth", "tarchetypes", "targets", "tidyverse", "treeio")
)

# install non-cran packages
install.packages("cmdstanr", repos = "https://stan-dev.r-universe.dev")
BiocManager::install("ggtree")
```

### Execute code

To run the pipeline:

1. Clone this repository to your local machine
2. Open the R Project file `ecology-inequality.Rproj`
3. In the console, run the full pipeline with `targets::tar_make()`

## Help

Any issues, please email scott.claessens@gmail.com.

## Authors

Scott Claessens, scott.claessens@gmail.com
