# ==============================================================================
# prepare_test_data.R - Create real-world test data from full dataset
# ==============================================================================
# Run this script to create subsetted test data from your real data
# This only needs to be run once when updating test data

library(readr)
library(S4Vectors)

# Load your full data
fd_full <- read_csv("../../results/results/feature_definitions.csv")
assay_full <- read_csv("../../results/results/assay.csv")

# Subset to manageable size
n_features <- 2000  # First 2000 features
n_samples <- 20     # First 20 samples

# Subset feature definitions
fd_test <- DataFrame(fd[1:n_features, ])

# Subset assay (first column is feature ID)
assay_test <- as.matrix(assay1[1:n_features, 1:(n_samples + 1)])
colnames(assay_test) <- 1:(n_samples+1)
head(assay_test)
# Save as RDS for easy loading in tests
saveRDS(fd_test, "./modules/featureCollapse/inst/testdata/test_feature_definitions.rds")
saveRDS(assay_test, "./modules/featureCollapse/inst/testdata/test_assay.rds")
getwd()
# Also save metadata
test_data_info <- list(
    n_features = n_features,
    n_samples = n_samples,
    created = Sys.Date(),
    description = "Subsetted real-world LC-MS data for unit testing"
)
saveRDS(test_data_info, "./modules/featureCollapse/inst/testdata/test_data_info.rds")

cat("Test data created successfully!\n")
cat("  Features:", nrow(fd_test), "\n")
cat("  Samples:", ncol(assay_test) - 1, "\n")
