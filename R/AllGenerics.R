# ==============================================================================
# AllGenerics.R - Generic Function Definitions
# ==============================================================================

#' Group Features
#' 
#' Generic function to group features based on specified parameters
#' 
#' @param object A FeatureGroupingParam object
#' @param featureDefinitions A DataFrame with feature metadata
#' @param assay Optional matrix of intensity values
#' @return featureDefinitions with updated feature_group column
#' @export
setGeneric("groupFeatures", function(object, featureDefinitions, assay = NULL) {
    standardGeneric("groupFeatures")
})

#' Collapse Features
#' 
#' Generic function to collapse grouped features
#' 
#' @param object A FeatureCollapsingParam object
#' @param featureDefinitions A DataFrame with feature metadata
#' @param assay Matrix of intensity values
#' @param groupCol Name of the column containing group assignments
#' @return List with collapsed featureDefinitions and assay
#' @export
setGeneric("collapseFeatures", function(object, featureDefinitions, assay, groupCol) {
    standardGeneric("collapseFeatures")
})

#' Collapse Feature Groups Pipeline
#' 
#' Main pipeline function to apply multiple layers of grouping and collapsing
#' 
#' @param featureDefinitions A DataFrame with feature metadata
#' @param assay Matrix of intensity values
#' @param layers List of CollapseLayer objects
#' @return A CollapsedFeatures object
#' @export
setGeneric("collapseFeatureGroups", function(featureDefinitions, assay, layers) {
    standardGeneric("collapseFeatureGroups")
})

#' Trace Lineage
#' 
#' Trace a collapsed feature back to its original features
#' 
#' @param object A CollapsedFeatures object
#' @param featureId Character ID of the collapsed feature
#' @return DataFrame of original features
#' @export
setGeneric("traceLineage", function(object, featureId) {
    standardGeneric("traceLineage")
})

#' Get Feature Definitions
#' 
#' Extract the collapsed feature definitions
#' 
#' @param object A CollapsedFeatures object
#' @return DataFrame of feature definitions
#' @export
setGeneric("featureDefinitions", function(object) {
    standardGeneric("featureDefinitions")
})

#' Get Assay
#' 
#' Extract the collapsed assay matrix
#' 
#' @param object A CollapsedFeatures object
#' @return Matrix of intensity values
#' @export
setGeneric("assay", function(object) {
    standardGeneric("assay")
})

#' Get Original Feature Definitions
#' 
#' Extract the original (pre-collapse) feature definitions
#' 
#' @param object A CollapsedFeatures object
#' @return DataFrame of original feature definitions
#' @export
setGeneric("originalFeatureDefinitions", function(object) {
    standardGeneric("originalFeatureDefinitions")
})

#' Get Original Assay
#' 
#' Extract the original (pre-collapse) assay matrix
#' 
#' @param object A CollapsedFeatures object
#' @return Matrix of original intensity values
#' @export
setGeneric("originalAssay", function(object) {
    standardGeneric("originalAssay")
})

#' Get Lineage
#' 
#' Extract the full lineage mapping
#' 
#' @param object A CollapsedFeatures object
#' @return Named list mapping collapsed feature IDs to original indices
#' @export
setGeneric("lineage", function(object) {
    standardGeneric("lineage")
})

#' Plot Lineage Correlation
#' 
#' Plot pairwise correlations for features in a lineage group
#' 
#' @param object A CollapsedFeatures object
#' @param featureId Character ID of the collapsed feature
#' @param ... Additional arguments (transform, main)
#' @return Invisibly returns correlation matrix
#' @export
setGeneric("plotLineageCorrelation", function(object, featureId, ...) {
    standardGeneric("plotLineageCorrelation")
})

#' Summarize Lineage
#' 
#' Get summary statistics for features in a lineage group
#' 
#' @param object A CollapsedFeatures object
#' @param featureId Character ID of the collapsed feature
#' @param ... Additional arguments (transform)
#' @return List with summary statistics
#' @export
setGeneric("summarizeLineage", function(object, featureId, ...) {
    standardGeneric("summarizeLineage")
})
