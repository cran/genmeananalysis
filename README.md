
# genmeananalysis

<!-- badges: start -->
<!-- badges: end -->

The goal of genmeananalysis is to perform biometrical genetics analysis using Generation Mean Analysis (GMA). 
The package performs generation summary statistics, Mather's scaling tests (A, B, C, D, D_F3), 
Cavalli's Joint Scaling Test via Weighted Least Squares (WLS), 3-parameter, 5-parameter, 
and 6-parameter genetic model fit estimations (m, d, h, i, j, l), observed vs. expected 
generation means comparison, Chi-square goodness-of-fit testing, and high-quality 
publication-ready ggplot2 visualizer functions.

## Installation

``` r
install.packages("genmeananalysis")
```

## Example

`data` below is a placeholder for your own data frame. Substitute it with your
own dataset before running.

``` r
library(genmeananalysis)
#' # Summary statistics across generations
#' data(data)
#' gen_summary(data = data, Generation = "Gen", Trait = c("PlantHeight", "GrainYield"))
#'
#' # Mather's Scaling Tests
#' scaling_test(
#'   data = data, Generation = "Gen",
#'   Trait = c("PlantHeight", "GrainYield", "EffTillers"),
#'   P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2",
#'   BC1 = "BC1", BC2 = "BC2", F3 = "F3", alpha = 0.05
#' )
#'
#' # Cavalli's Joint Scaling Test
#' res <- joint_scaling(
#'   data = data, Generation = "Gen", Trait = c("PlantHeight", "GrainYield"),
#'   P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2",
#'   BC1 = "BC1", BC2 = "BC2", alpha = 0.05
#' )
#' print(res)
#'
#' # Genetic Parameters Fit Model
#' parameter_fit(
#'   data = data, Generation = "Gen", Trait = c("PlantHeight", "GrainYield"), model = 6,
#'   P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2",
#'   BC1 = "BC1", BC2 = "BC2", alpha = 0.05
#' )
#'
#' # Observed vs Expected Generation Means and Goodness of Fit
#' result <- generation_mean_fit(
#'   data = data, Generation = "Gen",
#'   Trait = c("PlantHeight", "GrainYield", "EffTillers"), model = 6,
#'   P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2",
#'   BC1 = "BC1", BC2 = "BC2", F3 = "F3", alpha = 0.05
#' )
#' result$obs_vs_exp
#' result$goodness_of_fit
#'
#' # Plot Mather's Scaling Tests
#' plot_scaling_test(data = data, Generation = "Gen", Trait = "GrainYield")
#'
#' # Plot Generation Means with Standard Error
#' plot_gen_summary(data = data, Generation = "Gen", Trait = "GrainYield")
```

