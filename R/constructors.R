# ==============================================================================
# constructors.R - Constructor Functions
# ==============================================================================

#' Create SimilarRtimeParam
#' 
#' @param diffRt Maximum RT difference for grouping (seconds)
#' @return SimilarRtimeParam object
#' @export
#' @examples
#' # Group features within 10 seconds
#' param <- SimilarRtimeParam(diffRt = 10)
SimilarRtimeParam <- function(diffRt = 10) {
    new("SimilarRtimeParam", name = "rt", diffRt = diffRt)
}

#' Create SimilarMzParam
#' 
#' @param diffMz Maximum m/z difference for grouping
#' @param ppm If TRUE, diffMz is interpreted as ppm
#' @return SimilarMzParam object
#' @export
#' @examples
#' # Group features within 0.005 Da
#' param <- SimilarMzParam(diffMz = 0.005)
#' 
#' # Group features within 10 ppm
#' param <- SimilarMzParam(diffMz = 10, ppm = TRUE)
SimilarMzParam <- function(diffMz = 0.005, ppm = FALSE) {
    new("SimilarMzParam", name = "mz", diffMz = diffMz, ppm = ppm)
}

#' Create SimilarDuplicateParam
#' 
#' @param diffMz Maximum m/z difference
#' @param diffRt Maximum RT difference (seconds)
#' @param ppm If TRUE, diffMz is interpreted as ppm
#' @return SimilarDuplicateParam object
#' @export
#' @examples
#' # Find technical duplicates
#' param <- SimilarDuplicateParam(diffMz = 0.001, diffRt = 2)
SimilarDuplicateParam <- function(diffMz = 0.005, diffRt = 10, ppm = FALSE) {
    new("SimilarDuplicateParam", name = "duplicate", 
        diffMz = diffMz, diffRt = diffRt, ppm = ppm)
}

#' Create AbundanceSimilarityParam
#' 
#' @param threshold Minimum correlation threshold for grouping (0-1)
#' @param transform Function to transform data before correlation (e.g., log2)
#' @return AbundanceSimilarityParam object
#' @export
#' @examples
#' # Group features with correlation > 0.8
#' param <- AbundanceSimilarityParam(threshold = 0.8, transform = log2)
AbundanceSimilarityParam <- function(threshold = 0.7, transform = identity) {
    new("AbundanceSimilarityParam", name = "cor", 
        threshold = threshold, transform = transform)
}

#' Create IsotopeGroupingParam
#' 
#' @param mzTolerance m/z tolerance for isotope matching
#' @param ppm If TRUE, mzTolerance is in ppm
#' @param rtTolerance RT tolerance (seconds)
#' @param maxCharge Maximum charge state to consider
#' @param maxIsotopes Maximum number of isotopes (M+1, M+2, ...)
#' @param isotopeDistance Mass difference for 13C (default 1.00335)
#' @param checkIntensity Check intensity ratios?
#' @param intensityTolerance Allowed deviation from expected ratio (0.5 = 50%)
#' @return IsotopeGroupingParam object
#' @export
#' @examples
#' # Find isotope patterns
#' param <- IsotopeGroupingParam(mzTolerance = 0.005, maxCharge = 2)
IsotopeGroupingParam <- function(mzTolerance = 0.005,
                                  ppm = FALSE,
                                  rtTolerance = 5,
                                  maxCharge = 3L,
                                  maxIsotopes = 5L,
                                  isotopeDistance = 1.00335,
                                  checkIntensity = FALSE,
                                  intensityTolerance = 0.5) {
    new("IsotopeGroupingParam",
        name = "isotope",
        mzTolerance = mzTolerance,
        ppm = ppm,
        rtTolerance = rtTolerance,
        maxCharge = as.integer(maxCharge),
        maxIsotopes = as.integer(maxIsotopes),
        isotopeDistance = isotopeDistance,
        checkIntensity = checkIntensity,
        intensityTolerance = intensityTolerance)
}

#' Create AdductGroupingParam
#' 
#' @param adductRules Data frame with columns: name, nmol, charge, massdiff
#'                    Or "positive" / "negative" for defaults
#' @param mzTolerance m/z tolerance
#' @param ppm If TRUE, mzTolerance is in ppm
#' @param rtTolerance RT tolerance (seconds)
#' @param primaryAdduct The main adduct to use as reference
#' @return AdductGroupingParam object
#' @export
#' @examples
#' # Use default positive mode adducts
#' param <- AdductGroupingParam(adductRules = "positive")
#' 
#' # Use custom adduct rules
#' rules <- defaultAdductRules("positive")
#' param <- AdductGroupingParam(adductRules = rules, mzTolerance = 10, ppm = TRUE)
AdductGroupingParam <- function(adductRules = "positive",
                                 mzTolerance = 0.005,
                                 ppm = FALSE,
                                 rtTolerance = 5,
                                 primaryAdduct = "[M+H]+") {
    
    if (is.character(adductRules) && length(adductRules) == 1) {
        adductRules <- defaultAdductRules(adductRules)
    }
    
    required_cols <- c("name", "nmol", "charge", "massdiff")
    if (!all(required_cols %in% names(adductRules))) {
        stop("adductRules must have columns: ", paste(required_cols, collapse = ", "))
    }
    
    new("AdductGroupingParam",
        name = "adduct",
        adductRules = adductRules,
        mzTolerance = mzTolerance,
        ppm = ppm,
        rtTolerance = rtTolerance,
        primaryAdduct = primaryAdduct)
}

#' Create NetworkClusterParam
#' 
#' @param graphml_path Path to graphml file (optional if clusters provided)
#' @param clusters Named vector of cluster assignments (optional if graphml provided)
#' @param cluster_attr Attribute name in graphml for cluster ID
#' @param feature_attr Attribute name in graphml for feature ID
#' @param minClusterSize Minimum cluster size to keep
#' @param keepSingletons Keep unclustered features?
#' @return NetworkClusterParam object
#' @export
#' @examples
#' \dontrun{
#' # From graphml file
#' param <- NetworkClusterParam(graphml_path = "network.graphml")
#' 
#' # From pre-parsed clusters
#' clusters <- c("FT001" = "1", "FT002" = "1", "FT003" = "2")
#' param <- NetworkClusterParam(clusters = clusters)
#' }
NetworkClusterParam <- function(graphml_path = NULL,
                                 clusters = NULL,
                                 cluster_attr = "componentindex",
                                 feature_attr = "shared name",
                                 minClusterSize = 1L,
                                 keepSingletons = TRUE) {
    
    if (is.null(clusters) && is.null(graphml_path)) {
        stop("Provide either 'graphml_path' or 'clusters'")
    }
    
    if (is.null(clusters)) {
        clusters <- parseGraphmlClusters(graphml_path, cluster_attr, feature_attr)
    }
    
    new("NetworkClusterParam",
        name = "network",
        clusters = clusters,
        minClusterSize = as.integer(minClusterSize),
        keepSingletons = keepSingletons)
}

#' Create SumCollapsingParam
#' 
#' @return SumCollapsingParam object
#' @export
#' @examples
#' param <- SumCollapsingParam()
SumCollapsingParam <- function() {
    new("SumCollapsingParam", name = "sum")
}

#' Create MeanCollapsingParam
#' 
#' @return MeanCollapsingParam object
#' @export
#' @examples
#' param <- MeanCollapsingParam()
MeanCollapsingParam <- function() {
    new("MeanCollapsingParam", name = "mean")
}

#' Create MaxCollapsingParam
#' 
#' @return MaxCollapsingParam object
#' @export
#' @examples
#' param <- MaxCollapsingParam()
MaxCollapsingParam <- function() {
    new("MaxCollapsingParam", name = "max")
}

#' Create BestCorrelationCollapsingParam
#' 
#' @param threshold Minimum correlation threshold for pair selection
#' @param naValue Value to treat as NA (e.g., 0 for mass spec data)
#' @return BestCorrelationCollapsingParam object
#' @export
#' @examples
#' param <- BestCorrelationCollapsingParam(threshold = 0.5, naValue = 0)
BestCorrelationCollapsingParam <- function(threshold = 0, naValue = 0) {
    new("BestCorrelationCollapsingParam", name = "bestCor", 
        threshold = threshold, naValue = naValue)
}

#' Create PCACollapsingParam
#' 
#' @param nComponents Number of principal components to keep per group
#' @param scale Scale features before PCA?
#' @param minVariance Keep PCs explaining at least this variance proportion (0-1)
#'                    If set, overrides nComponents
#' @param naValue Value to treat as NA
#' @return PCACollapsingParam object
#' @export
#' @examples
#' # Keep first PC
#' param <- PCACollapsingParam(nComponents = 1)
#' 
#' # Keep PCs explaining 90% variance
#' param <- PCACollapsingParam(minVariance = 0.9)
PCACollapsingParam <- function(nComponents = 1L, scale = TRUE, minVariance = NA, naValue = 0) {
    new("PCACollapsingParam",
        name = "pca",
        nComponents = as.integer(nComponents),
        scale = scale,
        minVariance = as.numeric(minVariance),
        naValue = naValue)
}

#' Create MonoisotopicCollapsingParam
#' 
#' @param sumIntensity Sum intensities of all isotopes? If FALSE, keep only monoisotopic
#' @return MonoisotopicCollapsingParam object
#' @export
#' @examples
#' param <- MonoisotopicCollapsingParam(sumIntensity = TRUE)
MonoisotopicCollapsingParam <- function(sumIntensity = TRUE) {
    new("MonoisotopicCollapsingParam", name = "monoisotopic", sumIntensity = sumIntensity)
}

#' Create PrimaryAdductCollapsingParam
#' 
#' @param primaryAdduct The adduct type to keep (e.g., `"[M+H]+"`)
#' @param sumIntensity Sum intensities of all adducts?
#' @return PrimaryAdductCollapsingParam object
#' @export
#' @examples
#' param <- PrimaryAdductCollapsingParam(primaryAdduct = "[M+H]+")
PrimaryAdductCollapsingParam <- function(primaryAdduct = "[M+H]+", sumIntensity = FALSE) {
    new("PrimaryAdductCollapsingParam", 
        name = "primaryAdduct", 
        primaryAdduct = primaryAdduct,
        sumIntensity = sumIntensity)
}

#' Create FilterSingletonsParam
#' 
#' @param minGroupSize Minimum group size to keep
#' @return FilterSingletonsParam object
#' @export
#' @examples
#' # Remove features not in groups of at least 2
#' param <- FilterSingletonsParam(minGroupSize = 2)
FilterSingletonsParam <- function(minGroupSize = 2L) {
    new("FilterSingletonsParam", name = "filterSingletons", minGroupSize = as.integer(minGroupSize))
}

#' Create CollapseLayer
#' 
#' @param name Name of the layer
#' @param groupingParams A FeatureGroupingParam or list of them
#' @param collapsingParam A FeatureCollapsingParam
#' @param description Optional description of what this layer does
#' @return CollapseLayer object
#' @export
#' @examples
#' # Simple layer with one grouping
#' layer <- CollapseLayer(
#'     name = "deduplication",
#'     groupingParams = SimilarDuplicateParam(diffMz = 0.001, diffRt = 2),
#'     collapsingParam = SumCollapsingParam()
#' )
#' 
#' # Layer with multiple sequential groupings
#' layer <- CollapseLayer(
#'     name = "compound_grouping",
#'     description = "Group adducts and isotopes",
#'     groupingParams = list(
#'         SimilarRtimeParam(diffRt = 10),
#'         AbundanceSimilarityParam(threshold = 0.8, transform = log2)
#'     ),
#'     collapsingParam = BestCorrelationCollapsingParam()
#' )
CollapseLayer <- function(name, groupingParams, collapsingParam, description = "") {
    if (!is.list(groupingParams)) {
        groupingParams <- list(groupingParams)
    }
    new("CollapseLayer",
        name = name,
        description = description,
        groupingParams = groupingParams,
        collapsingParam = collapsingParam)
}
