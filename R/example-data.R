# ==============================================================================
# example-data.R - Example data generation for vignettes and tests
# ==============================================================================

#' Load Example Test Data
#' 
#' Load real-world test data from the package, or create simulated data if unavailable.
#' This function is used in vignettes and tests.
#' 
#' @return A list with three elements:
#' \describe{
#'   \item{featureDefinitions}{A DataFrame with feature metadata}
#'   \item{assay}{A matrix of intensity values (features × samples)}
#'   \item{info}{Metadata about the dataset}
#' }
#' 
#' @details
#' If real test data is available in `inst/testdata/`, it will be loaded.
#' Otherwise, simulated data is generated with realistic properties:
#' - 100 features
#' - 10 samples
#' - Features clustered in RT space
#' - Random but non-negative intensities
#' 
#' @export
#' @examples
#' # Load example data
#' test_data <- load_test_data()
#' fd <- test_data$featureDefinitions
#' assay <- test_data$assay
#' 
#' # Check dimensions
#' dim(assay)
load_test_data <- function() {
    testdata_path <- system.file("testdata", package = "featureCollapse")
    
    if (testdata_path == "" || !dir.exists(testdata_path)) {
        # Fallback to simulated data if real data not available
        message("Real test data not found. Using simulated data.")
        return(create_simulated_test_data())
    }
    
    tryCatch({
        fd <- readRDS(file.path(testdata_path, "test_feature_definitions.rds"))
        assay <- readRDS(file.path(testdata_path, "test_assay.rds"))
        info <- readRDS(file.path(testdata_path, "test_data_info.rds"))
        
        list(
            featureDefinitions = fd,
            assay = assay,
            info = info
        )
    }, error = function(e) {
        message("Could not load test data: ", e$message, "\nUsing simulated data.")
        create_simulated_test_data()
    })
}

#' Create Simulated Test Data
#' 
#' Generate simulated LC-MS feature data for testing and examples.
#' 
#' @param n_features Number of features to generate (default: 100)
#' @param n_samples Number of samples to generate (default: 10)
#' @param seed Random seed for reproducibility (default: 42)
#' 
#' @return A list with featureDefinitions, assay, and info
#' 
#' @export
#' @examples
#' # Create simulated data
#' sim_data <- create_simulated_test_data(n_features = 50, n_samples = 5)
#' 
#' # Use in pipeline
#' result <- collapseFeatureGroups(
#'   featureDefinitions = sim_data$featureDefinitions,
#'   assay = sim_data$assay,
#'   layers = list(
#'     CollapseLayer(
#'       name = "test",
#'       groupingParams = SimilarRtimeParam(diffRt = 10),
#'       collapsingParam = SumCollapsingParam()
#'     )
#'   )
#' )
create_simulated_test_data <- function(n_features = 100, n_samples = 10, seed = 42) {
    set.seed(seed)
    n <- n_features
    
    # Create feature definitions with realistic properties
    fd <- DataFrame(
        mzmed = runif(n, 100, 500),
        mzmin = runif(n, 99, 499),
        mzmax = runif(n, 101, 501),
        rtmed = c(rnorm(n/2, 100, 5), rnorm(n/2, 200, 5)),  # Two RT clusters
        rtmin = runif(n, 48, 198),
        rtmax = runif(n, 52, 202),
        npeaks = sample(3:8, n, replace = TRUE)
    )
    rownames(fd) <- paste0("FT", sprintf("%04d", seq_len(n)))
    
    # Create intensity matrix
    assay <- matrix(
        rnorm(n * n_samples, mean = 1000, sd = 500),
        nrow = n,
        ncol = n_samples,
        dimnames = list(
            paste0("FT", sprintf("%04d", seq_len(n))),
            paste0("sample_", seq_len(n_samples))
        )
    )
    assay[assay < 0] <- 0
    
    # Add some correlation structure
    for (i in seq(1, n, by = 5)) {
        if (i + 4 <= n) {
            # Make groups of 5 features correlated
            base_pattern <- assay[i, ]
            for (j in 1:4) {
                if (i + j <= n) {
                    assay[i + j, ] <- base_pattern + rnorm(n_samples, 0, 200)
                    assay[i + j, ][assay[i + j, ] < 0] <- 0
                }
            }
        }
    }
    
    list(
        featureDefinitions = fd,
        assay = assay,
        info = list(
            simulated = TRUE,
            n_features = n,
            n_samples = n_samples,
            seed = seed
        )
    )
}
