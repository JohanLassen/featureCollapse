# ==============================================================================
# helpers.R - Core Helper Functions
# ==============================================================================

#' Null-coalescing operator
#' @keywords internal
`%||%` <- function(x, y) if (is.null(x)) y else x

#' Safe column assignment for DataFrames with large list columns
#' 
#' Avoids S4Vectors "size cannot be NA nor exceed 65536" error by temporarily
#' removing list columns during assignment
#' 
#' @param df S4Vectors DataFrame
#' @param colname Name of column to assign
#' @param value Value to assign
#' @return Modified DataFrame
#' @keywords internal
.safeAssignColumn <- function(df, colname, value) {
    tryCatch({
        # Try direct assignment first (fast path for small DataFrames)
        df[[colname]] <- value
        return(df)
    }, error = function(e) {
        # If direct assignment fails (size error), use workaround
        if (grepl("size cannot be NA nor exceed", e$message)) {
            # Convert to regular data.frame to avoid S4Vectors validation
            df_regular <- as.data.frame(df, stringsAsFactors = FALSE)
            rownames_save <- rownames(df)
            
            # Assign new column
            df_regular[[colname]] <- value
            
            # Convert back to DataFrame
            df_new <- S4Vectors::DataFrame(df_regular, check.names = FALSE)
            rownames(df_new) <- rownames_save
            
            # Protect list columns with I()
            for (cn in colnames(df_new)) {
                if (is.list(df_new[[cn]]) && !inherits(df_new[[cn]], "AsIs")) {
                    df_new[[cn]] <- I(df_new[[cn]])
                }
            }
            
            return(df_new)
        } else {
            stop(e)  # Re-throw if it's a different error
        }
    })
}

#' Safe column extraction for DataFrames with large list columns  
#' 
#' Avoids S4Vectors validation errors when extracting columns
#' 
#' @param df S4Vectors DataFrame
#' @param colname Name of column to extract
#' @return Column vector
#' @keywords internal
.safeExtractColumn <- function(df, colname) {
    tryCatch({
        return(df[[colname]])
    }, error = function(e) {
        if (grepl("size cannot be NA nor exceed", e$message)) {
            # Convert to data.frame first
            df_regular <- as.data.frame(df, stringsAsFactors = FALSE)
            return(df_regular[[colname]])
        } else {
            stop(e)
        }
    })
}

#' 1D Hierarchical Grouping
#' 
#' Groups values using complete-linkage hierarchical clustering
#' 
#' @param x Numeric vector of values
#' @param maxDiff Maximum difference for grouping
#' @return Integer vector of group assignments
#' @keywords internal
.group1D <- function(x, maxDiff) {
    if (length(x) == 0) return(integer(0))
    if (length(x) == 1) return(1L)
    
    hc <- hclust(dist(x), method = "complete")
    cutree(hc, h = maxDiff)
}

#' Group Duplicates by m/z and RT
#' 
#' @param mz Numeric vector of m/z values
#' @param rt Numeric vector of RT values
#' @param mzMaxDiff Maximum m/z difference
#' @param rtMaxDiff Maximum RT difference
#' @return Integer vector of group assignments
#' @keywords internal
.groupDuplicates <- function(mz, rt, mzMaxDiff, rtMaxDiff) {
    # Step 1: Initial m/z grouping
    mz_groups <- .group1D(mz, maxDiff = mzMaxDiff)
    
    # Step 2: RT subgrouping within m/z groups
    rt_groups <- mz_groups
    for (group in unique(mz_groups)) {
        idx <- which(mz_groups == group)
        rt_vals <- rt[idx]
        if (length(rt_vals) > 1) {
            rt_subgroups <- .group1D(rt_vals, maxDiff = rtMaxDiff)
            rt_groups[idx] <- paste0(group, ".", rt_subgroups)
        }
    }
    as.integer(factor(rt_groups))
}

#' Correlation-based Grouping
#' 
#' @param x Matrix of values (features x samples)
#' @param threshold Minimum correlation for grouping
#' @param transform Function to transform data before correlation
#' @return Integer vector of group assignments
#' @keywords internal
.groupByCorrelation <- function(x, threshold = 0.7, transform = identity) {
    if (nrow(x) == 1) return(1L)
    
    x_trans <- transform(x)
    x_trans[!is.finite(x_trans)] <- NA
    
    cor_mat <- cor(t(x_trans), use = "pairwise.complete.obs")
    cor_mat[is.na(cor_mat)] <- 0
    
    dst <- as.dist(1 - cor_mat)
    hc <- hclust(dst, method = "complete")
    cutree(hc, h = 1 - threshold)
}

#' Refine Groups
#' 
#' Apply grouping within existing groups
#' 
#' @param existing_groups Character vector of existing group assignments
#' @param values Numeric vector of values to group by
#' @param groupFun Grouping function
#' @param ... Additional arguments to groupFun
#' @return Character vector of refined group assignments
#' @keywords internal
.refineGroups <- function(existing_groups, values, groupFun, ...) {
    new_groups <- character(length(existing_groups))
    
    for (fg in unique(existing_groups)) {
        if (is.na(fg)) next
        idx <- which(existing_groups == fg)
        
        if (length(idx) == 1) {
            sub_groups <- 1L
        } else {
            sub_groups <- groupFun(values[idx], ...)
        }
        new_groups[idx] <- paste0(fg, ".", sprintf("%03d", sub_groups))
    }
    new_groups
}

#' Get Group Indices
#' 
#' @param groups Vector of group assignments
#' @return Named list of indices for each group
#' @keywords internal
.getGroupIndices <- function(groups) {
    unique_groups <- unique(groups[!is.na(groups)])
    lapply(setNames(unique_groups, unique_groups), function(g) which(groups == g))
}

#' Collapse Metadata
#' 
#' Collapse feature definitions metadata
#' 
#' @param featureDefinitions DataFrame with feature metadata
#' @param group_idx Named list of indices per group
#' @param selected_idx Optional: named list of selected indices (for max/bestCor)
#' @return Collapsed DataFrame
#' @keywords internal
.collapseMetadata <- function(featureDefinitions, group_idx, selected_idx = NULL) {
    
    fd_df <- as.data.frame(featureDefinitions)
    all_cols <- names(fd_df)
    unique_groups <- names(group_idx)
    
    # Identify column positions for special handling
    npeaks_pos <- which(all_cols == "npeaks")
    peakidx_pos <- which(all_cols == "peakidx")
    
    # Column categories
    core_cols <- c("mzmed", "mzmin", "mzmax", "rtmed", "rtmin", "rtmax", "npeaks")
    
    # Group columns: between npeaks and peakidx
    group_sample_cols <- if (length(npeaks_pos) > 0 && length(peakidx_pos) > 0 && 
                             peakidx_pos > npeaks_pos + 1) {
        all_cols[(npeaks_pos + 1):(peakidx_pos - 1)]
    } else {
        character(0)
    }
    
    skip_cols <- c(".original_idx", "feature_group")
    
    # Collapse each group
    collapsed_list <- lapply(unique_groups, function(g) {
        idx <- group_idx[[g]]
        sel_idx <- if (!is.null(selected_idx)) selected_idx[[g]] else idx
        
        fd_all <- fd_df[idx, , drop = FALSE]
        fd_sel <- fd_df[sel_idx, , drop = FALSE]
        
        orig_idx <- if (".original_idx" %in% names(fd_all)) {
            unlist(fd_all$.original_idx)
        } else {
            idx
        }
        
        result <- list()
        
        # Core mz/rt columns - use SELECTED features
        for (col in intersect(core_cols, all_cols)) {
            vals <- fd_sel[[col]]
            if (col == "mzmin" || col == "rtmin") {
                result[[col]] <- min(vals, na.rm = TRUE)
            } else if (col == "mzmax" || col == "rtmax") {
                result[[col]] <- max(vals, na.rm = TRUE)
            } else if (col == "npeaks") {
                result[[col]] <- sum(fd_all[[col]], na.rm = TRUE)
            } else {
                result[[col]] <- median(vals, na.rm = TRUE)
            }
        }
        
        # Group/sample columns - SUM all
        for (col in group_sample_cols) {
            result[[col]] <- sum(fd_all[[col]], na.rm = TRUE)
        }
        
        # peakidx - CONCATENATE all lists
        if ("peakidx" %in% all_cols) {
            result$peakidx <- list(unlist(fd_all$peakidx))
        }
        
        # ms_level - take first
        if ("ms_level" %in% all_cols) {
            result$ms_level <- fd_sel$ms_level[1]
        }
        
        # feature_name - concatenate all
        if ("feature_name" %in% all_cols) {
            result$feature_name <- paste(fd_all$feature_name, collapse = ";")
        }
        
        # Metadata
        result$n_collapsed <- length(idx)
        result$n_selected <- length(sel_idx)
        result$feature_group <- g
        result$.original_idx <- orig_idx
        
        result
    })
    
    # Build DataFrame
    list_cols <- c("peakidx", ".original_idx")
    regular_cols <- c(
        intersect(core_cols, all_cols),
        group_sample_cols,
        if ("ms_level" %in% all_cols) "ms_level",
        if ("feature_name" %in% all_cols) "feature_name",
        "n_collapsed", "n_selected", "feature_group"
    )
    
    # Extract regular columns
    df_data <- lapply(regular_cols, function(col) {
        sapply(collapsed_list, function(x) x[[col]] %||% NA)
    })
    names(df_data) <- regular_cols
    
    collapsed_fd <- S4Vectors::DataFrame(df_data)
    rownames(collapsed_fd) <- unique_groups
    
    # Add list columns
    # Use I() to prevent S4Vectors size validation which throws "size cannot be NA nor exceed 65536"
    if ("peakidx" %in% all_cols) {
        collapsed_fd$peakidx <- I(lapply(collapsed_list, function(x) x$peakidx))
    }
    
    collapsed_fd$.original_idx <- I(lapply(collapsed_list, function(x) x$.original_idx))
    
    collapsed_fd
}

# ==============================================================================
# Assay Collapsing Functions
# ==============================================================================

#' Collapse Assay by Sum
#' @keywords internal
.collapseAssaySum <- function(assay, group_idx) {
    unique_groups <- names(group_idx)
    collapsed <- t(vapply(group_idx, function(idx) {
        if (length(idx) == 1) assay[idx, ] else colSums(assay[idx, , drop = FALSE], na.rm = TRUE)
    }, numeric(ncol(assay))))
    rownames(collapsed) <- unique_groups
    colnames(collapsed) <- colnames(assay)
    collapsed
}

#' Collapse Assay by Mean
#' @keywords internal
.collapseAssayMean <- function(assay, group_idx) {
    unique_groups <- names(group_idx)
    collapsed <- t(vapply(group_idx, function(idx) {
        if (length(idx) == 1) assay[idx, ] else colMeans(assay[idx, , drop = FALSE], na.rm = TRUE)
    }, numeric(ncol(assay))))
    rownames(collapsed) <- unique_groups
    colnames(collapsed) <- colnames(assay)
    collapsed
}

#' Collapse Assay by Max
#' @keywords internal
.collapseAssayMax <- function(assay, group_idx) {
    unique_groups <- names(group_idx)
    
    selected_idx <- lapply(group_idx, function(idx) {
        if (length(idx) == 1) idx else idx[which.max(rowSums(assay[idx, , drop = FALSE], na.rm = TRUE))]
    })
    names(selected_idx) <- unique_groups
    
    collapsed <- assay[unlist(selected_idx), , drop = FALSE]
    rownames(collapsed) <- unique_groups
    
    list(assay = collapsed, selected_idx = selected_idx)
}

#' Collapse Assay by Best Correlation
#' @keywords internal
.collapseAssayBestCor <- function(assay, group_idx, threshold = 0, naValue = 0) {
    unique_groups <- names(group_idx)
    
    assay_clean <- assay
    if (!is.na(naValue)) assay_clean[assay_clean == naValue] <- NA
    
    results <- lapply(unique_groups, function(g) {
        idx <- group_idx[[g]]
        n <- length(idx)
        sub_assay <- assay_clean[idx, , drop = FALSE]
        
        if (n == 1) {
            sel_local <- 1
            vals <- sub_assay[1, ]
            bcor <- NA_real_
        } else if (n == 2) {
            sel_local <- 1:2
            vals <- colMeans(sub_assay, na.rm = TRUE)
            bcor <- cor(sub_assay[1, ], sub_assay[2, ], use = "pairwise.complete.obs")
        } else {
            cor_mat <- cor(t(sub_assay), use = "pairwise.complete.obs")
            cor_mat[is.na(cor_mat)] <- -Inf
            diag(cor_mat) <- -Inf
            cor_mat[cor_mat < threshold] <- -Inf
            
            max_cor <- max(cor_mat)
            
            if (is.infinite(max_cor)) {
                sel_local <- which.max(rowSums(sub_assay, na.rm = TRUE))
                vals <- sub_assay[sel_local, ]
                bcor <- NA_real_
            } else {
                best_pair <- which(cor_mat == max_cor, arr.ind = TRUE)[1, ]
                sel_local <- best_pair
                vals <- colMeans(sub_assay[best_pair, , drop = FALSE], na.rm = TRUE)
                bcor <- max_cor
            }
        }
        
        list(
            selected_idx = idx[sel_local],
            values = vals,
            best_correlation = bcor
        )
    })
    names(results) <- unique_groups
    
    collapsed <- do.call(rbind, lapply(results, `[[`, "values"))
    rownames(collapsed) <- unique_groups
    colnames(collapsed) <- colnames(assay)
    
    selected_idx <- lapply(results, `[[`, "selected_idx")
    best_cors <- sapply(results, `[[`, "best_correlation")
    
    list(assay = collapsed, selected_idx = selected_idx, best_correlation = best_cors)
}

#' Collapse Assay by PCA
#' @keywords internal
.collapseAssayPCA <- function(assay, group_idx, nComponents = 1L, scale = TRUE, 
                               minVariance = NA, naValue = 0) {
    
    unique_groups <- names(group_idx)
    
    assay_clean <- assay
    if (!is.na(naValue)) assay_clean[assay_clean == naValue] <- NA
    
    results <- lapply(unique_groups, function(g) {
        idx <- group_idx[[g]]
        n <- length(idx)
        sub_assay <- assay_clean[idx, , drop = FALSE]
        
        if (n == 1) {
            return(list(
                values = matrix(sub_assay[1, ], nrow = 1),
                selected_idx = idx,
                n_components = 1L,
                variance_explained = 1,
                loadings = matrix(1, nrow = 1, ncol = 1)
            ))
        }
        
        # Impute missing values with row means
        sub_assay_imputed <- sub_assay
        for (i in seq_len(nrow(sub_assay_imputed))) {
            row_na <- is.na(sub_assay_imputed[i, ])
            if (any(row_na)) {
                sub_assay_imputed[i, row_na] <- mean(sub_assay_imputed[i, !row_na], na.rm = TRUE)
            }
        }
        sub_assay_imputed[is.na(sub_assay_imputed)] <- 0
        
        tryCatch({
            pca_result <- prcomp(t(sub_assay_imputed), center = TRUE, scale. = scale)
            
            var_explained <- pca_result$sdev^2 / sum(pca_result$sdev^2)
            cum_var <- cumsum(var_explained)
            
            if (!is.na(minVariance)) {
                n_keep <- which(cum_var >= minVariance)[1]
                if (is.na(n_keep)) n_keep <- length(var_explained)
            } else {
                n_keep <- min(nComponents, length(var_explained))
            }
            
            pc_scores <- t(pca_result$x[, 1:n_keep, drop = FALSE])
            loadings <- pca_result$rotation[, 1:n_keep, drop = FALSE]
            representative_idx <- which.max(abs(loadings[, 1]))
            
            list(
                values = pc_scores,
                selected_idx = idx[representative_idx],
                n_components = n_keep,
                variance_explained = var_explained[1:n_keep],
                cum_variance = cum_var[n_keep],
                loadings = loadings
            )
            
        }, error = function(e) {
            warning(sprintf("PCA failed for group %s: %s. Using mean.", g, e$message))
            list(
                values = matrix(colMeans(sub_assay, na.rm = TRUE), nrow = 1),
                selected_idx = idx[1],
                n_components = 1L,
                variance_explained = NA,
                cum_variance = NA,
                loadings = NULL
            )
        })
    })
    names(results) <- unique_groups
    
    n_comps <- sapply(results, function(x) nrow(x$values))
    
    # Don't pad - just use actual values
    collapsed_list <- lapply(results, `[[`, "values")
    
    # Create row names that match the actual number of rows
    expanded_names <- unlist(lapply(unique_groups, function(g) {
        n <- n_comps[[g]]
        if (n == 1) g else paste0(g, "_PC", 1:n)
    }))
    
    collapsed_assay <- do.call(rbind, collapsed_list)
    rownames(collapsed_assay) <- expanded_names
    colnames(collapsed_assay) <- colnames(assay)
    
    selected_idx <- lapply(results, `[[`, "selected_idx")
    
    pca_info <- lapply(results, function(x) {
        list(
            n_components = x$n_components,
            variance_explained = x$variance_explained,
            cum_variance = x$cum_variance
        )
    })
    
    list(
        assay = collapsed_assay,
        selected_idx = selected_idx,
        pca_info = pca_info,
        n_components = n_comps
    )
}
