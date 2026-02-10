# ==============================================================================
# AllClasses.R - S4 Class Definitions
# ==============================================================================

#' @title FeatureGroupingParam Base Class
#' @description Virtual base class for all feature grouping parameters
#' @slot name Character name of the grouping method
#' @export
setClass("FeatureGroupingParam",
         contains = "VIRTUAL",
         slots = c(name = "character")
)

#' @title FeatureCollapsingParam Base Class
#' @description Virtual base class for all feature collapsing parameters
#' @slot name Character name of the collapsing method
#' @export
setClass("FeatureCollapsingParam",
         contains = "VIRTUAL",
         slots = c(name = "character")
)

# ==============================================================================
# Grouping Parameter Classes
# ==============================================================================

#' @title SimilarRtimeParam Class
#' @description Parameters for grouping features by similar retention time
#' @slot diffRt Maximum RT difference for grouping (seconds)
#' @export
setClass("SimilarRtimeParam",
         contains = "FeatureGroupingParam",
         slots = c(diffRt = "numeric"),
         prototype = prototype(name = "rt", diffRt = 10)
)

#' @title SimilarMzParam Class
#' @description Parameters for grouping features by similar m/z
#' @slot diffMz Maximum m/z difference for grouping
#' @slot ppm If TRUE, diffMz is interpreted as ppm
#' @export
setClass("SimilarMzParam",
         contains = "FeatureGroupingParam",
         slots = c(diffMz = "numeric", ppm = "logical"),
         prototype = prototype(name = "mz", diffMz = 0.005, ppm = FALSE)
)

#' @title SimilarDuplicateParam Class
#' @description Parameters for grouping duplicate features by m/z and RT
#' @slot diffMz Maximum m/z difference
#' @slot diffRt Maximum RT difference (seconds)
#' @slot ppm If TRUE, diffMz is interpreted as ppm
#' @export
setClass("SimilarDuplicateParam",
         contains = "FeatureGroupingParam",
         slots = c(diffMz = "numeric", diffRt = "numeric", ppm = "logical"),
         prototype = prototype(name = "duplicate", diffMz = 0.005, diffRt = 10, ppm = FALSE)
)

#' @title AbundanceSimilarityParam Class
#' @description Parameters for grouping features by abundance correlation
#' @slot threshold Minimum correlation threshold for grouping
#' @slot transform Function to transform data before correlation (e.g., log2)
#' @export
setClass("AbundanceSimilarityParam",
         contains = "FeatureGroupingParam",
         slots = c(threshold = "numeric", transform = "function"),
         prototype = prototype(name = "cor", threshold = 0.7, transform = identity)
)

#' @title IsotopeGroupingParam Class
#' @description Parameters for grouping isotope patterns
#' @slot mzTolerance m/z tolerance for isotope matching
#' @slot ppm If TRUE, mzTolerance is in ppm
#' @slot rtTolerance RT tolerance (seconds)
#' @slot maxCharge Maximum charge state to consider
#' @slot maxIsotopes Maximum number of isotopes (M+1, M+2, ...)
#' @slot isotopeDistance Mass difference for 13C (default 1.00335)
#' @slot checkIntensity Check intensity ratios?
#' @slot intensityTolerance Allowed deviation from expected ratio
#' @export
setClass("IsotopeGroupingParam",
         contains = "FeatureGroupingParam",
         slots = c(
             mzTolerance = "numeric",
             ppm = "logical",
             rtTolerance = "numeric",
             maxCharge = "integer",
             maxIsotopes = "integer",
             isotopeDistance = "numeric",
             checkIntensity = "logical",
             intensityTolerance = "numeric"
         ),
         prototype = prototype(
             name = "isotope",
             mzTolerance = 0.005,
             ppm = FALSE,
             rtTolerance = 5,
             maxCharge = 3L,
             maxIsotopes = 5L,
             isotopeDistance = 1.00335,
             checkIntensity = FALSE,
             intensityTolerance = 0.5
         )
)

#' @title AdductGroupingParam Class
#' @description Parameters for grouping adducts of the same compound
#' @slot adductRules Data frame with adduct definitions
#' @slot mzTolerance m/z tolerance
#' @slot ppm If TRUE, mzTolerance is in ppm
#' @slot rtTolerance RT tolerance (seconds)
#' @slot primaryAdduct The main adduct to use as reference
#' @export
setClass("AdductGroupingParam",
         contains = "FeatureGroupingParam",
         slots = c(
             adductRules = "data.frame",
             mzTolerance = "numeric",
             ppm = "logical",
             rtTolerance = "numeric",
             primaryAdduct = "character"
         ),
         prototype = prototype(
             name = "adduct",
             mzTolerance = 0.005,
             ppm = FALSE,
             rtTolerance = 5,
             primaryAdduct = "[M+H]+"
         )
)

#' @title NetworkClusterParam Class
#' @description Parameters for grouping by network clustering (e.g., FBMN)
#' @slot clusters Named vector of cluster assignments (feature -> cluster)
#' @slot minClusterSize Minimum cluster size to keep
#' @slot keepSingletons Keep features not in any cluster?
#' @export
setClass("NetworkClusterParam",
         contains = "FeatureGroupingParam",
         slots = c(
             clusters = "character",
             minClusterSize = "integer",
             keepSingletons = "logical"
         ),
         prototype = prototype(
             name = "network",
             clusters = character(0),
             minClusterSize = 1L,
             keepSingletons = TRUE
         )
)

# ==============================================================================
# Collapsing Parameter Classes
# ==============================================================================

#' @title SumCollapsingParam Class
#' @description Collapse features by summing intensities
#' @export
setClass("SumCollapsingParam",
         contains = "FeatureCollapsingParam",
         prototype = prototype(name = "sum")
)

#' @title MeanCollapsingParam Class
#' @description Collapse features by averaging intensities
#' @export
setClass("MeanCollapsingParam",
         contains = "FeatureCollapsingParam",
         prototype = prototype(name = "mean")
)

#' @title MaxCollapsingParam Class
#' @description Collapse features by selecting max intensity feature
#' @export
setClass("MaxCollapsingParam",
         contains = "FeatureCollapsingParam",
         prototype = prototype(name = "max")
)

#' @title BestCorrelationCollapsingParam Class
#' @description Collapse features by averaging best correlated pair
#' @slot threshold Minimum correlation threshold
#' @slot naValue Value to treat as NA
#' @export
setClass("BestCorrelationCollapsingParam",
         contains = "FeatureCollapsingParam",
         slots = c(threshold = "numeric", naValue = "numeric"),
         prototype = prototype(name = "bestCor", threshold = 0, naValue = 0)
)

#' @title PCACollapsingParam Class
#' @description Collapse features using PCA
#' @slot nComponents Number of PCs to keep
#' @slot scale Scale features before PCA?
#' @slot minVariance Keep PCs explaining this variance proportion
#' @slot naValue Value to treat as NA
#' @export
setClass("PCACollapsingParam",
         contains = "FeatureCollapsingParam",
         slots = c(
             nComponents = "integer",
             scale = "logical",
             minVariance = "numeric",
             naValue = "numeric"
         ),
         prototype = prototype(
             name = "pca",
             nComponents = 1L,
             scale = TRUE,
             minVariance = NA_real_,
             naValue = 0
         )
)

#' @title MonoisotopicCollapsingParam Class
#' @description Collapse isotope groups keeping monoisotopic peak
#' @slot sumIntensity Sum intensities of all isotopes?
#' @export
setClass("MonoisotopicCollapsingParam",
         contains = "FeatureCollapsingParam",
         slots = c(sumIntensity = "logical"),
         prototype = prototype(name = "monoisotopic", sumIntensity = TRUE)
)

#' @title PrimaryAdductCollapsingParam Class
#' @description Collapse adduct groups keeping primary adduct
#' @slot primaryAdduct The adduct type to keep (e.g., `"[M+H]+"`)
#' @slot sumIntensity Sum intensities of all adducts?
#' @export
setClass("PrimaryAdductCollapsingParam",
         contains = "FeatureCollapsingParam",
         slots = c(
             primaryAdduct = "character",
             sumIntensity = "logical"
         ),
         prototype = prototype(name = "primaryAdduct", primaryAdduct = "[M+H]+", sumIntensity = FALSE)
)

#' @title FilterSingletonsParam Class
#' @description Filter out small groups (no actual collapsing)
#' @slot minGroupSize Minimum group size to keep
#' @export
setClass("FilterSingletonsParam",
         contains = "FeatureCollapsingParam",
         slots = c(minGroupSize = "integer"),
         prototype = prototype(name = "filterSingletons", minGroupSize = 2L)
)

# ==============================================================================
# Pipeline Classes
# ==============================================================================

#' @title CollapseLayer Class
#' @description A layer in the collapse pipeline consisting of grouping + collapsing
#' @slot name Name of the layer
#' @slot description Description of what this layer does
#' @slot groupingParams List of FeatureGroupingParam objects
#' @slot collapsingParam A FeatureCollapsingParam object
#' @export
setClass("CollapseLayer",
         slots = c(
             name = "character",
             description = "character",
             groupingParams = "list",
             collapsingParam = "FeatureCollapsingParam"
         )
)

#' @title CollapsedFeatures Class
#' @description Result container for collapsed feature data with lineage tracking
#' @slot featureDefinitions Collapsed feature metadata
#' @slot assay Collapsed intensity matrix
#' @slot originalFeatureDefinitions Original feature metadata
#' @slot originalAssay Original intensity matrix
#' @slot layerHistory List of layer processing history
#' @slot lineage List mapping collapsed features to original indices
#' @export
setClass("CollapsedFeatures",
         slots = c(
             featureDefinitions = "DFrame",
             assay = "matrix",
             originalFeatureDefinitions = "DFrame",
             originalAssay = "matrix",
             layerHistory = "list",
             lineage = "list"
         )
)
