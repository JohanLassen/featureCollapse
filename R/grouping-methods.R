# ==============================================================================
# grouping-methods.R - Grouping Method Implementations
# ==============================================================================

#' @rdname groupFeatures
#' @export
setMethod("groupFeatures", "SimilarRtimeParam",
function(object, featureDefinitions, assay = NULL) {
    
    rtime <- featureDefinitions$rtmed
    existing <- if ("feature_group" %in% colnames(featureDefinitions)) {
        featureDefinitions$feature_group
    } else {
        rep("FG", nrow(featureDefinitions))
    }
    
    new_groups <- .refineGroups(existing, rtime, .group1D, maxDiff = object@diffRt)
    featureDefinitions <- .safeAssignColumn(featureDefinitions, "feature_group", new_groups)
    featureDefinitions
})

#' @rdname groupFeatures
#' @export
setMethod("groupFeatures", "SimilarMzParam",
function(object, featureDefinitions, assay = NULL) {
    
    mz <- featureDefinitions$mzmed
    
    if (object@ppm) {
        diffMz <- median(mz, na.rm = TRUE) * object@diffMz / 1e6
    } else {
        diffMz <- object@diffMz
    }
    
    existing <- if ("feature_group" %in% colnames(featureDefinitions)) {
        featureDefinitions$feature_group
    } else {
        rep("FG", nrow(featureDefinitions))
    }
    
    new_groups <- .refineGroups(existing, mz, .group1D, maxDiff = diffMz)
    featureDefinitions <- .safeAssignColumn(featureDefinitions, "feature_group", new_groups)
    featureDefinitions
})

#' @rdname groupFeatures
#' @export
setMethod("groupFeatures", "SimilarDuplicateParam",
function(object, featureDefinitions, assay = NULL) {
    
    # Extract vectors before any DataFrame modifications (use safe extraction to handle large list columns)
    mz <- .safeExtractColumn(featureDefinitions, "mzmed")
    rt <- .safeExtractColumn(featureDefinitions, "rtmed")
    
    if (object@ppm) {
        stop("PPM tolerance not yet supported for SimilarDuplicateParam")
    }
    
    existing <- if ("feature_group" %in% colnames(featureDefinitions)) {
        .safeExtractColumn(featureDefinitions, "feature_group")
    } else {
        rep("FG", nrow(featureDefinitions))
    }
    
    new_groups <- character(nrow(featureDefinitions))
    
    # Progress tracking for large datasets
    unique_fgs <- unique(existing)
    n_fgs <- length(unique_fgs[!is.na(unique_fgs)])
    if (n_fgs > 100) {
        cat(sprintf("         Processing %d groups (this may take a while)...\n", n_fgs))
    }
    
    for (fg in unique_fgs) {
        if (is.na(fg)) next
        idx <- which(existing == fg)
        
        if (length(idx) == 1) {
            new_groups[idx] <- paste0(fg, ".001")
        } else {
            sub_mz <- mz[idx]
            sub_rt <- rt[idx]
            sub_groups <- .groupDuplicates(sub_mz, sub_rt, object@diffMz, object@diffRt)
            new_groups[idx] <- paste0(fg, ".", sprintf("%03d", sub_groups))
        }
    }
    
    # Use safe assignment to avoid S4Vectors size validation on large list columns
    featureDefinitions <- .safeAssignColumn(featureDefinitions, "feature_group", new_groups)
    featureDefinitions
})

#' @rdname groupFeatures
#' @export
setMethod("groupFeatures", "AbundanceSimilarityParam",
function(object, featureDefinitions, assay = NULL) {
    
    if (is.null(assay)) stop("AbundanceSimilarityParam requires assay data")
    
    existing <- if ("feature_group" %in% colnames(featureDefinitions)) {
        featureDefinitions$feature_group
    } else {
        rep("FG", nrow(featureDefinitions))
    }
    
    new_groups <- character(nrow(featureDefinitions))
    
    for (fg in unique(existing)) {
        if (is.na(fg)) next
        idx <- which(existing == fg)
        
        if (length(idx) == 1) {
            new_groups[idx] <- paste0(fg, ".001")
        } else {
            sub_assay <- assay[idx, , drop = FALSE]
            sub_groups <- .groupByCorrelation(sub_assay, object@threshold, object@transform)
            new_groups[idx] <- paste0(fg, ".", sprintf("%03d", sub_groups))
        }
    }
    
    featureDefinitions <- .safeAssignColumn(featureDefinitions, "feature_group", new_groups)
    featureDefinitions
})

# ==============================================================================
# Isotope Grouping
# ==============================================================================

#' Find Isotope Patterns (Vectorized)
#' @keywords internal
.findIsotopePatternsVectorized <- function(mz, rt, intensity = NULL, params) {
    
    n <- length(mz)
    if (n == 0) return(integer(0))
    if (n == 1) return(1L)
    
    ord <- order(mz)
    mz_s <- mz[ord]
    rt_s <- rt[ord]
    
    iso_dist <- params@isotopeDistance
    
    expected_diffs <- outer(1:params@maxIsotopes, 1:params@maxCharge, 
                            function(iso, z) iso * iso_dist / z)
    expected_diffs <- sort(unique(as.vector(expected_diffs)))
    
    if (params@ppm) {
        tol <- mean(mz_s) * params@mzTolerance / 1e6
    } else {
        tol <- params@mzTolerance
    }
    
    parent <- 1:n
    
    find <- function(x) {
        root <- x
        while (parent[root] != root) root <- parent[root]
        while (parent[x] != root) {
            next_x <- parent[x]
            parent[x] <<- root
            x <- next_x
        }
        root
    }
    
    union <- function(x, y) {
        px <- find(x)
        py <- find(y)
        if (px != py) {
            if (px < py) parent[py] <<- px else parent[px] <<- py
        }
    }
    
    max_diff <- max(expected_diffs) + tol
    
    for (i in 1:n) {
        j_start <- i + 1
        if (j_start > n) next
        
        for (j in j_start:n) {
            mz_diff <- mz_s[j] - mz_s[i]
            
            if (mz_diff > max_diff) break
            if (abs(rt_s[j] - rt_s[i]) > params@rtTolerance) next
            
            is_match <- any(abs(mz_diff - expected_diffs) < tol)
            
            if (is_match) {
                union(i, j)
            }
        }
    }
    
    groups <- sapply(1:n, find)
    group_map <- match(groups, unique(groups))
    
    result <- integer(n)
    result[ord] <- group_map
    
    result
}

#' @rdname groupFeatures
#' @export
setMethod("groupFeatures", "IsotopeGroupingParam",
function(object, featureDefinitions, assay = NULL) {
    
    mz <- featureDefinitions$mzmed
    rt <- featureDefinitions$rtmed
    
    intensity <- if (object@checkIntensity && !is.null(assay)) {
        rowSums(assay, na.rm = TRUE)
    } else {
        NULL
    }
    
    existing <- if ("feature_group" %in% colnames(featureDefinitions)) {
        featureDefinitions$feature_group
    } else {
        rep("FG", nrow(featureDefinitions))
    }
    
    new_groups <- character(nrow(featureDefinitions))
    
    for (fg in unique(existing)) {
        if (is.na(fg)) next
        idx <- which(existing == fg)
        
        if (length(idx) == 1) {
            new_groups[idx] <- paste0(fg, ".001")
            next
        }
        
        sub_mz <- mz[idx]
        sub_rt <- rt[idx]
        sub_int <- if (!is.null(intensity)) intensity[idx] else NULL
        
        iso_groups <- .findIsotopePatternsVectorized(sub_mz, sub_rt, sub_int, object)
        
        new_groups[idx] <- paste0(fg, ".", sprintf("%03d", iso_groups))
    }
    
    featureDefinitions <- .safeAssignColumn(featureDefinitions, "feature_group", new_groups)
    
    n_groups <- length(unique(new_groups))
    group_sizes <- table(new_groups)
    n_isotope_groups <- sum(group_sizes > 1)
    
    message(sprintf("Isotope grouping: %d groups (%d with multiple features)",
                    n_groups, n_isotope_groups))
    
    featureDefinitions
})

# ==============================================================================
# Adduct Grouping
# ==============================================================================

#' Build Adduct Relationships
#' @keywords internal
.buildAdductRelationships <- function(adductRules) {
    n <- nrow(adductRules)
    relationships <- list()
    
    for (i in 1:n) {
        for (j in 1:n) {
            if (i == j) next
            
            nmol_i <- adductRules$nmol[i]
            nmol_j <- adductRules$nmol[j]
            z_i <- adductRules$charge[i]
            z_j <- adductRules$charge[j]
            diff_i <- adductRules$massdiff[i]
            diff_j <- adductRules$massdiff[j]
            
            slope <- (nmol_j * z_i) / (nmol_i * z_j)
            intercept <- (nmol_i * diff_j - nmol_j * diff_i) / (nmol_i * z_j)
            
            relationships[[length(relationships) + 1]] <- list(
                from = adductRules$name[i],
                to = adductRules$name[j],
                slope = slope,
                intercept = intercept
            )
        }
    }
    
    relationships
}

#' Find Adduct Patterns
#' @keywords internal
.findAdductPatterns <- function(mz, rt, adductRules, mzTolerance, ppm, rtTolerance) {
    
    n <- length(mz)
    if (n == 0) return(list(groups = integer(0), annotations = character(0)))
    if (n == 1) return(list(groups = 1L, annotations = NA_character_))
    
    relationships <- .buildAdductRelationships(adductRules)
    
    ord <- order(mz)
    mz_s <- mz[ord]
    rt_s <- rt[ord]
    
    parent <- 1:n
    
    find <- function(x) {
        root <- x
        while (parent[root] != root) root <- parent[root]
        while (parent[x] != root) {
            next_x <- parent[x]
            parent[x] <<- root
            x <- next_x
        }
        root
    }
    
    union <- function(x, y) {
        px <- find(x)
        py <- find(y)
        if (px != py) {
            if (px < py) parent[py] <<- px else parent[px] <<- py
        }
    }
    
    potential_adducts <- vector("list", n)
    for (i in 1:n) potential_adducts[[i]] <- character(0)
    
    for (i in 1:(n-1)) {
        tol_i <- if (ppm) mz_s[i] * mzTolerance / 1e6 else mzTolerance
        
        for (j in (i+1):n) {
            if (abs(rt_s[i] - rt_s[j]) > rtTolerance) next
            
            for (rel in relationships) {
                expected_mz_j <- mz_s[i] * rel$slope + rel$intercept
                tol_j <- if (ppm) expected_mz_j * mzTolerance / 1e6 else mzTolerance
                
                if (abs(mz_s[j] - expected_mz_j) <= tol_j) {
                    union(i, j)
                    potential_adducts[[i]] <- unique(c(potential_adducts[[i]], rel$from))
                    potential_adducts[[j]] <- unique(c(potential_adducts[[j]], rel$to))
                    break
                }
            }
        }
    }
    
    groups_sorted <- sapply(1:n, find)
    group_map <- match(groups_sorted, unique(groups_sorted))
    
    groups <- integer(n)
    groups[ord] <- group_map
    
    annotations <- character(n)
    annotations[ord] <- sapply(potential_adducts, function(x) {
        if (length(x) == 0) NA_character_
        else if (length(x) == 1) x
        else paste(x, collapse = "|")
    })
    
    list(groups = groups, annotations = annotations)
}

#' @rdname groupFeatures
#' @export
setMethod("groupFeatures", "AdductGroupingParam",
function(object, featureDefinitions, assay = NULL) {
    
    mz <- featureDefinitions$mzmed
    rt <- featureDefinitions$rtmed
    
    existing <- if ("feature_group" %in% colnames(featureDefinitions)) {
        featureDefinitions$feature_group
    } else {
        rep("FG", nrow(featureDefinitions))
    }
    
    new_groups <- character(nrow(featureDefinitions))
    all_annotations <- character(nrow(featureDefinitions))
    
    for (fg in unique(existing)) {
        if (is.na(fg)) next
        idx <- which(existing == fg)
        
        if (length(idx) == 1) {
            new_groups[idx] <- paste0(fg, ".001")
            all_annotations[idx] <- NA_character_
            next
        }
        
        result <- .findAdductPatterns(
            mz[idx], rt[idx],
            object@adductRules,
            object@mzTolerance,
            object@ppm,
            object@rtTolerance
        )
        
        new_groups[idx] <- paste0(fg, ".", sprintf("%03d", result$groups))
        all_annotations[idx] <- result$annotations
    }
    
    featureDefinitions <- .safeAssignColumn(featureDefinitions, "feature_group", new_groups)
    featureDefinitions <- .safeAssignColumn(featureDefinitions, "adduct_annotation", all_annotations)
    
    n_groups <- length(unique(new_groups))
    group_sizes <- table(new_groups)
    n_adduct_groups <- sum(group_sizes > 1)
    n_annotated <- sum(!is.na(all_annotations) & all_annotations != "")
    
    message(sprintf("Adduct grouping: %d groups (%d with multiple features, %d annotated)",
                    n_groups, n_adduct_groups, n_annotated))
    
    featureDefinitions
})

# ==============================================================================
# Network Cluster Grouping
# ==============================================================================

#' @rdname groupFeatures
#' @export
setMethod("groupFeatures", "NetworkClusterParam",
function(object, featureDefinitions, assay = NULL) {
    
    feat_names <- rownames(featureDefinitions)
    if (is.null(feat_names)) {
        feat_names <- featureDefinitions$feature_name
    }
    if (is.null(feat_names)) {
        stop("Cannot find feature names in rownames or 'feature_name' column")
    }
    
    clusters <- object@clusters
    matched_clusters <- clusters[feat_names]
    
    n_matched <- sum(feat_names %in% names(clusters))
    n_total <- length(feat_names)
    message(sprintf("Matched %d/%d features to network clusters", n_matched, n_total))
    
    cluster_sizes <- table(matched_clusters)
    small_clusters <- names(cluster_sizes)[cluster_sizes < object@minClusterSize]
    
    if (length(small_clusters) > 0) {
        message(sprintf("Removing %d clusters with < %d members", 
                        length(small_clusters), object@minClusterSize))
        matched_clusters[matched_clusters %in% small_clusters] <- NA
    }
    
    existing <- if ("feature_group" %in% colnames(featureDefinitions)) {
        featureDefinitions$feature_group
    } else {
        rep("FG", nrow(featureDefinitions))
    }
    
    new_groups <- character(nrow(featureDefinitions))
    
    for (i in seq_along(feat_names)) {
        cluster <- matched_clusters[i]
        
        if (is.na(cluster)) {
            if (object@keepSingletons) {
                new_groups[i] <- paste0(existing[i], ".S", sprintf("%05d", i))
            } else {
                new_groups[i] <- NA
            }
        } else {
            new_groups[i] <- paste0(existing[i], ".C", sprintf("%05d", as.integer(cluster)))
        }
    }
    
    featureDefinitions <- .safeAssignColumn(featureDefinitions, "feature_group", new_groups)
    
    n_grouped <- sum(!is.na(new_groups) & grepl("\\.C", new_groups))
    n_singleton <- sum(!is.na(new_groups) & grepl("\\.S", new_groups))
    n_removed <- sum(is.na(new_groups))
    
    message(sprintf("Result: %d in clusters, %d singletons, %d marked for removal",
                    n_grouped, n_singleton, n_removed))
    
    featureDefinitions
})
