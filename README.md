# featureCollapse

A modular R framework for collapsing LC-MS features through sequential grouping and collapsing layers, with full lineage traceability.

## Overview

`featureCollapse` provides a layered approach to feature reduction in untargeted metabolomics data. Instead of applying a single grouping/collapsing step, you can chain multiple layers—each with different grouping criteria and collapsing strategies—while maintaining complete traceability back to original features.

```
Original Features (N)
    ↓
Layer 1: Deduplication (tight tolerances) → Collapse
    ↓
Layer 2: Isotope Grouping → Collapse  
    ↓
Layer 3: Adduct Grouping → Collapse
    ↓
Layer 4: Correlation Grouping → Collapse
    ↓
Final Features (M << N) + Full Lineage
```

## Installation

```r
# Install from GitHub
pak::pak("https://github.com/JohanLassen/featureCollapse")

# Or install locally
devtools::install("path/to/featureCollapse")
```

### Dependencies

**Required:**
- R (>= 4.0.0)
- S4Vectors (Bioconductor)
- methods, stats, utils, graphics (base R)

**Optional:**
- xml2 (for parsing FBMN graphml files)
- igraph (for efficient network clustering)
- ggplot2 (for visualization)

```r
# Install Bioconductor dependency
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("S4Vectors")

# Install optional packages
install.packages(c("xml2", "igraph", "ggplot2"))
```

## Quick Start

```r
library(featureCollapse)
library(S4Vectors)

# Your data
# featureDefinitions: DataFrame with mzmed, rtmed, mzmin, mzmax, rtmin, rtmax, npeaks
# assay: matrix of intensities (features × samples)

result <- collapseFeatureGroups(
    featureDefinitions = featureDefinitions,
    assay = assay,
    layers = list(
        # Layer 1: Remove technical duplicates
        CollapseLayer(
            name = "deduplication",
            description = "Remove technical duplicate peaks",
            groupingParams = SimilarDuplicateParam(diffMz = 0.001, diffRt = 2),
            collapsingParam = SumCollapsingParam()
        ),
        
        # Layer 2: Group correlated coeluting features
        CollapseLayer(
            name = "compound_grouping", 
            description = "Group features from same compound",
            groupingParams = list(
                SimilarRtimeParam(diffRt = 10),
                AbundanceSimilarityParam(threshold = 0.8, transform = log2)
            ),
            collapsingParam = BestCorrelationCollapsingParam()
        )
    )
)

# Access results
collapsed_fd <- featureDefinitions(result)
collapsed_assay <- assay(result)

# Trace any feature back to originals
traceLineage(result, "FG.001.001")
```

## Documentation and Vignettes

For detailed tutorials and examples, see the package vignettes:

```r
# List all vignettes
vignette(package = "featureCollapse")

# Isotope and adduct collapsing workflow
vignette("isotope-adduct-collapsing", package = "featureCollapse")

# Correlation-based feature reduction (BestCorrelation vs PCA)
vignette("correlation-reduction", package = "featureCollapse")
```

**Vignette Topics:**
- **Isotope and Adduct Collapsing**: Systematic deisotoping and adduct collapsing workflows
- **Correlation-Based Reduction**: Aggressive feature reduction comparing BestCorrelation vs PCA strategies

## Grouping Methods

### SimilarDuplicateParam
Groups features that are likely technical duplicates (same m/z and RT).

```r
SimilarDuplicateParam(
    diffMz = 0.005,    # m/z tolerance (Da)
    diffRt = 10,       # RT tolerance (seconds)
    ppm = FALSE        # Use ppm for m/z tolerance?
)
```

### SimilarRtimeParam
Groups features by retention time similarity.

```r
SimilarRtimeParam(diffRt = 10)  # seconds
```

### SimilarMzParam
Groups features by m/z similarity.

```r
SimilarMzParam(diffMz = 0.005, ppm = FALSE)
SimilarMzParam(diffMz = 10, ppm = TRUE)  # 10 ppm
```

### AbundanceSimilarityParam
Groups features by abundance correlation across samples.

```r
AbundanceSimilarityParam(
    threshold = 0.7,       # Minimum correlation
    transform = log2       # Transform before correlation
)
```

### IsotopeGroupingParam
Groups isotope patterns (M, M+1, M+2, ...).

```r
IsotopeGroupingParam(
    mzTolerance = 0.005,       # m/z tolerance
    ppm = FALSE,               # Use ppm?
    rtTolerance = 5,           # RT tolerance (seconds)
    maxCharge = 3,             # Max charge state
    maxIsotopes = 5,           # Max isotope number
    isotopeDistance = 1.00335, # 13C-12C mass difference
    checkIntensity = FALSE,    # Validate intensity ratios?
    intensityTolerance = 0.5   # Allowed intensity deviation
)
```

### AdductGroupingParam
Groups different adducts of the same compound.

```r
# Use built-in rules
AdductGroupingParam(
    adductRules = "positive",  # or "negative"
    mzTolerance = 0.005,
    rtTolerance = 5
)

# Use custom rules
my_rules <- data.frame(
    name = c("[M+H]+", "[M+Na]+", "[M+K]+"),
    nmol = c(1, 1, 1),
    charge = c(1, 1, 1),
    massdiff = c(1.00782, 22.98922, 38.96316)
)
AdductGroupingParam(adductRules = my_rules)
```

### NetworkClusterParam
Groups features using external network clustering (e.g., FBMN).

```r
# From graphml file
NetworkClusterParam(
    graphml_path = "fbmn_network.graphml",
    cluster_attr = "componentindex",
    minClusterSize = 2,
    keepSingletons = TRUE
)

# From pre-parsed clusters
clusters <- c("FT001" = "1", "FT002" = "1", "FT003" = "2")
NetworkClusterParam(clusters = clusters)
```

## Collapsing Methods

| Method | Description | Best For |
|--------|-------------|----------|
| `SumCollapsingParam()` | Sum all intensities | Isotopes, adducts (additive signal) |
| `MeanCollapsingParam()` | Average intensities | Technical replicates |
| `MaxCollapsingParam()` | Keep highest intensity feature | Representative selection |
| `BestCorrelationCollapsingParam()` | Average best correlated pair | Noisy groups |
| `PCACollapsingParam()` | PCA compression | Maximum variance capture |
| `MonoisotopicCollapsingParam()` | Keep monoisotopic peak | After isotope grouping |
| `PrimaryAdductCollapsingParam()` | Keep primary adduct | After adduct grouping |
| `FilterSingletonsParam()` | Remove small groups | Network filtering |

### Examples

```r
# Sum intensities
SumCollapsingParam()

# Best correlated pair with threshold
BestCorrelationCollapsingParam(threshold = 0.5, naValue = 0)

# PCA with 1 component
PCACollapsingParam(nComponents = 1, scale = TRUE)

# PCA keeping 90% variance
PCACollapsingParam(minVariance = 0.9)

# Keep monoisotopic, sum isotope intensities
MonoisotopicCollapsingParam(sumIntensity = TRUE)

# Keep [M+H]+
PrimaryAdductCollapsingParam(primaryAdduct = "[M+H]+")

# Remove groups smaller than 2
FilterSingletonsParam(minGroupSize = 2)
```

## Complete Pipeline Example

```r
library(featureCollapse)
library(S4Vectors)

# Full preprocessing pipeline
result <- collapseFeatureGroups(
    featureDefinitions = fd,
    assay = assay,
    layers = list(
        # 1. Remove exact duplicates
        CollapseLayer(
            name = "deduplication",
            description = "Remove technical duplicates",
            groupingParams = SimilarDuplicateParam(diffMz = 0.001, diffRt = 2),
            collapsingParam = SumCollapsingParam()
        ),
        
        # 2. Group isotopes
        CollapseLayer(
            name = "isotope_grouping",
            description = "Group isotope patterns",
            groupingParams = IsotopeGroupingParam(
                mzTolerance = 0.005,
                rtTolerance = 3,
                maxCharge = 2,
                maxIsotopes = 4
            ),
            collapsingParam = MonoisotopicCollapsingParam(sumIntensity = TRUE)
        ),
        
        # 3. Group adducts
        CollapseLayer(
            name = "adduct_grouping",
            description = "Group adducts of same compound",
            groupingParams = AdductGroupingParam(
                adductRules = "positive",
                mzTolerance = 0.005,
                rtTolerance = 5
            ),
            collapsingParam = PrimaryAdductCollapsingParam("[M+H]+")
        ),
        
        # 4. Final correlation-based grouping
        CollapseLayer(
            name = "compound_grouping",
            description = "Group remaining related features",
            groupingParams = list(
                SimilarRtimeParam(diffRt = 10),
                AbundanceSimilarityParam(threshold = 0.85, transform = log2)
            ),
            collapsingParam = BestCorrelationCollapsingParam(threshold = 0.7)
        )
    )
)

# Check results
print(result)
# CollapsedFeatures object
#   Original features:  15000
#   Collapsed features: 3500
#   Samples:            200
# 
# Layers applied:
#   1. deduplication: 15000 → 12000 (group: duplicate → collapse: sum)
#   2. isotope_grouping: 12000 → 8000 (group: isotope → collapse: monoisotopic)
#   3. adduct_grouping: 8000 → 5000 (group: adduct → collapse: primaryAdduct)
#   4. compound_grouping: 5000 → 3500 (group: rt+cor → collapse: bestCor)
```

## Lineage Tracking

Every collapsed feature can be traced back to its original features:

```r
# Get lineage for a specific feature
lin <- traceLineage(result, "FG.001.001")
print(lin)
#   mzmed    rtmed    ...
# 1 300.101  120.5    ...
# 2 301.104  120.3    ...
# 3 322.083  120.7    ...

# Get all lineage mappings
all_lineage <- lineage(result)
names(all_lineage)[1:5]
# [1] "FG.001.001" "FG.002.001" "FG.003.001" ...

# Summarize a lineage group
summary <- summarizeLineage(result, "FG.001.001", transform = log2)
summary$n_original        # 3
summary$mz_range          # c(300.101, 322.083)
summary$correlation_mean  # 0.92

# Plot pairwise correlations
plotLineageCorrelation(result, "FG.001.001", transform = log2)
```

## QC and Diagnostics

```r
# Check variance explained for PCA-collapsed features
fd <- featureDefinitions(result)
summary(fd$variance_explained_pc1)

# Find potentially bad groupings (low correlation)
bad_groups <- rownames(fd)[fd$best_correlation < 0.5]

# Inspect suspicious groups
for (g in bad_groups[1:5]) {
    cat("\n", g, "\n")
    print(summarizeLineage(result, g))
}

# QC all multi-feature lineages
lin <- lineage(result)
multi_feat <- names(lin)[sapply(lin, length) > 1]

qc_df <- do.call(rbind, lapply(multi_feat[1:100], function(f) {
    s <- summarizeLineage(result, f)
    data.frame(
        feature = f,
        n = s$n_original,
        cor_mean = s$correlation_mean,
        cor_min = s$correlation_min,
        mz_range = diff(s$mz_range),
        rt_range = diff(s$rt_range)
    )
}))

# Find outliers
qc_df[qc_df$cor_min < 0.5 | qc_df$rt_range > 30, ]
```

## Integration with xcms

```r
library(xcms)
library(featureCollapse)

# After xcms preprocessing
xdata <- readMSData(files, mode = "onDisk")
xdata <- findChromPeaks(xdata, CentWaveParam())
xdata <- groupChromPeaks(xdata, PeakDensityParam())
xdata <- fillChromPeaks(xdata)

# Extract data for featureCollapse
fd <- featureDefinitions(xdata)
assay <- featureValues(xdata, value = "into")

# Run collapse pipeline
result <- collapseFeatureGroups(fd, assay, layers = list(...))

# Get collapsed data for downstream analysis
collapsed_fd <- featureDefinitions(result)
collapsed_assay <- assay(result)
```

## Architecture

```
┌─────────────────────────────────────────────────────────────┐
│                    CollapseLayer                            │
│                                                             │
│   groupingParams: list(SimilarRtimeParam, AbundanceSim...)  │
│   collapsingParam: BestCorrelationCollapsingParam           │
│                                                             │
└─────────────────────────────────────────────────────────────┘
                              │
              ┌───────────────┼───────────────┐
              ▼               ▼               ▼
       ┌──────────┐    ┌──────────┐    ┌──────────┐
       │ Grouping │ →  │ Grouping │ →  │ Collapse │
       │   RT     │    │   Cor    │    │ BestCor  │
       └──────────┘    └──────────┘    └──────────┘
              │               │               │
              ▼               ▼               ▼
         Assigns         Refines         Reduces
         Groups          Groups          Features
```

**Key Design Principles:**

1. **Separation of Concerns**: Grouping (assigns labels) vs Collapsing (reduces data)
2. **Composition**: Mix any grouping with any collapse via `CollapseLayer`
3. **Immutable Data Flow**: Original data never modified
4. **First-Class Lineage**: Every collapsed feature traces to originals
5. **S4 Dispatch**: Clean extensibility via S4 methods

## Extending

Add new grouping methods:

```r
# Define class
setClass("MyGroupingParam",
         contains = "FeatureGroupingParam",
         slots = c(myParam = "numeric"))

# Constructor
MyGroupingParam <- function(myParam = 1) {
    new("MyGroupingParam", name = "myMethod", myParam = myParam)
}

# Method
setMethod("groupFeatures", "MyGroupingParam",
function(object, featureDefinitions, assay = NULL) {
    # Your grouping logic here
    # Must set featureDefinitions$feature_group
    featureDefinitions
})
```

Add new collapsing methods:

```r
setClass("MyCollapsingParam",
         contains = "FeatureCollapsingParam")

MyCollapsingParam <- function() {
    new("MyCollapsingParam", name = "myCollapse")
}

setMethod("collapseFeatures", "MyCollapsingParam",
function(object, featureDefinitions, assay, groupCol) {
    groups <- featureDefinitions[[groupCol]]
    group_idx <- .getGroupIndices(groups)
    
    # Your collapse logic for assay
    collapsed_assay <- ...
    
    # Use helper for metadata
    collapsed_fd <- .collapseMetadata(featureDefinitions, group_idx)
    
    list(featureDefinitions = collapsed_fd, assay = collapsed_assay)
})
```

## Citation

If you use featureCollapse in your research, please cite:

```
@software{featureCollapse,
  author = {Lassen, Johan},
  title = {featureCollapse: Layered Feature Grouping and Collapsing for LC-MS Metabolomics},
  year = {2024},
  url = {https://github.com/yourusername/featureCollapse}
}
```

## License

MIT License - see [LICENSE](LICENSE) for details.
