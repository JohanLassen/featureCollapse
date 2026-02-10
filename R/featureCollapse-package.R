#' featureCollapse: Layered Feature Grouping and Collapsing for LC-MS Metabolomics
#'
#' @description
#' A modular framework for collapsing LC-MS features through sequential grouping 
#' and collapsing layers. Supports grouping by retention time, m/z, correlation, 
#' isotope patterns, adduct relationships, and network clustering. Multiple 
#' collapsing strategies including sum, mean, max, best correlation, PCA, and 
#' adduct-aware methods. Full lineage traceability is maintained throughout the 
#' pipeline.
#'
#' @section Main Functions:
#' \describe{
#'   \item{\code{\link{collapseFeatureGroups}}}{Main pipeline function to apply 
#'   multiple layers of grouping and collapsing}
#'   \item{\code{\link{CollapseLayer}}}{Define a layer with grouping + collapsing 
#'   parameters}
#'   \item{\code{\link{traceLineage}}}{Trace collapsed features back to originals}
#'   \item{\code{\link{plotLineageCorrelation}}}{Visualize correlations within 
#'   feature lineages}
#' }
#'
#' @section Grouping Methods:
#' \describe{
#'   \item{\code{\link{SimilarRtimeParam}}}{Group by retention time similarity}
#'   \item{\code{\link{SimilarMzParam}}}{Group by m/z similarity}
#'   \item{\code{\link{SimilarDuplicateParam}}}{Group technical duplicates (RT + m/z)}
#'   \item{\code{\link{AbundanceSimilarityParam}}}{Group by abundance correlation}
#'   \item{\code{\link{IsotopeGroupingParam}}}{Group isotope patterns}
#'   \item{\code{\link{AdductGroupingParam}}}{Group adduct relationships}
#'   \item{\code{\link{NetworkClusterParam}}}{Use pre-computed network clusters}
#' }
#'
#' @section Collapsing Methods:
#' \describe{
#'   \item{\code{\link{SumCollapsingParam}}}{Sum intensities across features}
#'   \item{\code{\link{MeanCollapsingParam}}}{Average intensities}
#'   \item{\code{\link{MaxCollapsingParam}}}{Keep maximum intensity}
#'   \item{\code{\link{BestCorrelationCollapsingParam}}}{Keep best correlated feature}
#'   \item{\code{\link{PCACollapsingParam}}}{Use PCA to collapse features}
#'   \item{\code{\link{MonoisotopicCollapsingParam}}}{Keep monoisotopic peak}
#'   \item{\code{\link{PrimaryAdductCollapsingParam}}}{Keep primary adduct}
#'   \item{\code{\link{FilterSingletonsParam}}}{Filter small groups}
#' }
#'
#' @section Basic Workflow:
#' \preformatted{
#' # 1. Define layers
#' layers <- list(
#'   CollapseLayer(
#'     name = "deduplication",
#'     groupingParams = SimilarDuplicateParam(diffMz = 0.001, diffRt = 2),
#'     collapsingParam = SumCollapsingParam()
#'   ),
#'   CollapseLayer(
#'     name = "compound_grouping",
#'     groupingParams = list(
#'       SimilarRtimeParam(diffRt = 10),
#'       AbundanceSimilarityParam(threshold = 0.9)
#'     ),
#'     collapsingParam = BestCorrelationCollapsingParam()
#'   )
#' )
#'
#' # 2. Run pipeline
#' result <- collapseFeatureGroups(
#'   featureDefinitions = fd,
#'   assay = assay_matrix,
#'   layers = layers
#' )
#'
#' # 3. Extract results
#' collapsed_fd <- featureDefinitions(result)
#' collapsed_assay <- assay(result)
#'
#' # 4. Trace lineage
#' original_features <- traceLineage(result, "FT0001")
#' plotLineageCorrelation(result, "FT0001")
#' }
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @import methods
#' @importFrom S4Vectors DataFrame
#' @importFrom stats cor cutree dist hclust median prcomp setNames heatmap
#' @importFrom utils head tail
#' @importFrom graphics pairs legend points
## usethis namespace: end
NULL
