# featureCollapse Quick Reference

## Core Functions

| Function | Description |
|----------|-------------|
| `collapseFeatureGroups()` | Main pipeline - apply multiple layers |
| `CollapseLayer()` | Define a layer (grouping + collapsing) |
| `traceLineage()` | Trace feature back to originals |
| `plotLineageCorrelation()` | Visualize feature correlations |
| `summarizeLineage()` | Get lineage summary statistics |

## Grouping Parameters

| Parameter | Description | Key Arguments |
|-----------|-------------|---------------|
| `SimilarRtimeParam()` | Group by RT | `diffRt` (seconds) |
| `SimilarMzParam()` | Group by m/z | `diffMz`, `ppm` |
| `SimilarDuplicateParam()` | Group duplicates (RT + m/z) | `diffMz`, `diffRt`, `ppm` |
| `AbundanceSimilarityParam()` | Group by correlation | `threshold`, `transform` |
| `IsotopeGroupingParam()` | Group isotopes | `mzTolerance`, `maxCharge`, `maxIsotopes` |
| `AdductGroupingParam()` | Group adducts | `adductRules`, `mzTolerance`, `rtTolerance` |
| `NetworkClusterParam()` | Use FBMN clusters | `graphml_path` or `clusters` |

## Collapsing Parameters

| Parameter | Description | Best For |
|-----------|-------------|----------|
| `SumCollapsingParam()` | Sum intensities | Duplicates, isotopes |
| `MeanCollapsingParam()` | Average intensities | General purpose |
| `MaxCollapsingParam()` | Keep maximum | Peak picking |
| `BestCorrelationCollapsingParam()` | Keep best correlated | Adducts |
| `PCACollapsingParam()` | PCA scores | Highly correlated features |
| `MonoisotopicCollapsingParam()` | Keep lowest m/z | Isotope groups |
| `PrimaryAdductCollapsingParam()` | Keep specific adduct | Adduct groups |
| `FilterSingletonsParam()` | Remove small groups | Quality filtering |

## Common Workflows

### 1. Simple Deduplication
```r
result <- collapseFeatureGroups(fd, assay, layers = list(
  CollapseLayer(
    name = "dedup",
    groupingParams = SimilarDuplicateParam(diffMz = 0.001, diffRt = 2),
    collapsingParam = SumCollapsingParam()
  )
))
```

### 2. Isotope → Adduct Collapsing
```r
result <- collapseFeatureGroups(fd, assay, layers = list(
  CollapseLayer(
    name = "isotopes",
    groupingParams = IsotopeGroupingParam(mzTolerance = 0.005, maxCharge = 2),
    collapsingParam = MonoisotopicCollapsingParam()
  ),
  CollapseLayer(
    name = "adducts",
    groupingParams = AdductGroupingParam(adductRules = "positive"),
    collapsingParam = PrimaryAdductCollapsingParam(primaryAdduct = "[M+H]+")
  )
))
```

### 3. FBMN Network Clustering
```r
result <- collapseFeatureGroups(fd, assay, layers = list(
  CollapseLayer(
    name = "network",
    groupingParams = NetworkClusterParam(graphml_path = "network.graphml"),
    collapsingParam = BestCorrelationCollapsingParam()
  )
))
```

### 4. Multi-Step Correlation-Based
```r
result <- collapseFeatureGroups(fd, assay, layers = list(
  CollapseLayer(
    name = "dedup",
    groupingParams = SimilarDuplicateParam(0.001, 2),
    collapsingParam = SumCollapsingParam()
  ),
  CollapseLayer(
    name = "coeluting",
    groupingParams = list(
      SimilarRtimeParam(diffRt = 10),
      AbundanceSimilarityParam(threshold = 0.9, transform = log2)
    ),
    collapsingParam = PCACollapsingParam(minVariance = 0.9)
  )
))
```

## Accessing Results

```r
# Collapsed data
fd_collapsed <- featureDefinitions(result)
assay_collapsed <- assay(result)

# Original data
fd_original <- originalFeatureDefinitions(result)
assay_original <- originalAssay(result)

# Lineage mapping
lineage_map <- lineage(result)

# Trace specific feature
original_features <- traceLineage(result, "FG.001.001")

# Visualize
plotLineageCorrelation(result, "FG.001.001", transform = log2)
summary_stats <- summarizeLineage(result, "FG.001.001")
```

## Tips

1. **Layer Order Matters**: Apply narrow grouping (duplicates) before broad grouping (correlation)
2. **Transform Before Correlation**: Use `transform = log2` for abundance correlation
3. **Check Lineage**: Use `plotLineageCorrelation()` to verify groupings make sense
4. **Start Conservative**: Begin with tight tolerances, loosen if needed
5. **Sequential Grouping**: Within a layer, grouping params are applied sequentially and refined
6. **PCA Components**: If groups have variable components, consider using `BestCorrelationCollapsingParam` instead

## Default Adducts

```r
# View defaults
defaultAdductRules("positive")
defaultAdductRules("negative")

# Common positive mode: [M+H]+, [M+Na]+, [M+NH4]+, [M+K]+
# Common negative mode: [M-H]-, [M+Cl]-, [M+FA-H]-
```

## Input Data Format

**featureDefinitions** (S4Vectors::DataFrame):
- Required columns: `mzmed`, `mzmin`, `mzmax`, `rtmed`, `rtmin`, `rtmax`, `npeaks`
- Row names should be unique feature IDs

**assay** (matrix):
- Rows = features (matching featureDefinitions row order)
- Columns = samples
- Row names should match featureDefinitions row names

## Troubleshooting

- **"Feature not found"**: Check feature IDs match between FD and assay
- **PCA dimension errors**: Ensure enough samples for PCA (need > features per group)
- **Correlation warnings**: Transform data before correlation or increase threshold
- **No clusters found**: Check m/z/RT tolerances or correlation threshold
