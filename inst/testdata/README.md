# Test Data

This directory contains subsetted real-world LC-MS data for unit testing.

## Files

- `test_feature_definitions.rds` - Feature definitions (2000 features)
- `test_assay.rds` - Intensity matrix (2000 features × 20 samples)
- `test_data_info.rds` - Metadata about the test data
- `prepare_test_data.R` - Script to regenerate test data (not included in package build)

## Updating Test Data

To regenerate the test data from your full dataset:

```r
# From the inst/testdata/ directory
source("prepare_test_data.R")
```

Adjust the `n_features` and `n_samples` parameters in the script as needed.

## Using Test Data in Tests

```r
# In your test files
test_data <- load_test_data()
fd <- test_data$featureDefinitions
assay <- test_data$assay
```

The `load_test_data()` helper will automatically fall back to simulated data if the real data files are not available.
