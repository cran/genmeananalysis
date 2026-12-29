#' Trait Dataset for Generation Mean Analysis
#'
#' An evaluation dataset containing individual plant observations across six basic
#' breeding generations (P1, P2, F1, F2, BC1, and BC2) for six quantitative
#' agronomic traits. This dataset is designed for performing Generation Mean Analysis (GMA),
#' Mather's scaling tests and Joint Scaling Tests.
#'
#' @format A \code{data.frame} or \code{tibble} with 90 rows and 7 variables:
#' \describe{
#'   \item{Gen}{Factor/Character. Generation population code with 6 levels:
#'     \code{"P1"} (Parent 1, n=15), \code{"P2"} (Parent 2, n=15),
#'     \code{"F1"} (First Filial Hybrid, n=15), \code{"F2"} (Second Filial Segregating Generation, n=15),
#'     \code{"BC1"} (Backcross to Parent 1, n=15), and \code{"BC2"} (Backcross to Parent 2, n=15).}
#'   \item{PlantHeight}{Numeric. Plant height measured in centimeters (cm).}
#'   \item{EffTillers}{Numeric. Number of effective (productive) tillers per plant.}
#'   \item{EarheadLength}{Numeric. Length of the main earhead measured in centimeters (cm).}
#'   \item{EarheadGirth}{Numeric. Circumference/diameter of the earhead measured in centimeters (cm).}
#'   \item{GrainYield}{Numeric. Total grain yield per plant measured in grams (g).}
#'   \item{TestWeight}{Numeric. 1000-grain test weight measured in grams (g).}
#' }
#'
#' @details
#' This dataset is provided as an example for applying GMA functions in the package.
#'
#' @examples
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
"data"
