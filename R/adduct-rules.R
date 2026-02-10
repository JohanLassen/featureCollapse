# ==============================================================================
# adduct-rules.R - Adduct Rules and Network Parsing Utilities
# ==============================================================================

#' Default Adduct Rules
#' 
#' Get default adduct rules for positive or negative ionization mode
#' 
#' @param mode "positive" or "negative"
#' @return Data frame with columns: name, nmol, charge, massdiff
#' @export
#' @examples
#' # Get positive mode adducts
#' rules <- defaultAdductRules("positive")
#' 
#' # Get negative mode adducts
#' rules <- defaultAdductRules("negative")
defaultAdductRules <- function(mode = "positive") {
    if (mode == "positive") {
        data.frame(
            name = c("[M+H]+", "[M+2H]2+", "[M+3H]3+", "[M+4H]3+", "[M+H+Na]2+",
                     "[M+Na]+", "[M+2K]+", "[M+NH4]+", "[M+2Na-H]+", "[2M+H]+",
                     "[M+H+HCOOH]+", "[M+H+MeCN]+", "[M+H-H2O]+", "[M+H+H2O]+"),
            nmol = c(1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1),
            charge = c(1, 2, 3, 3, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1),
            massdiff = c(1.00782, 2.01455, 3.02183, 4.02911, 23.9965,
                         22.98922, 38.96316, 18.03383, 44.97116, 1.00782,
                         47.01276, 42.03383, -17.00328, 19.01784),
            stringsAsFactors = FALSE
        )
    } else if (mode == "negative") {
        data.frame(
            name = c("[M-H]-", "[M-2H]2-", "[M+Cl]-", "[M+FA-H]-", "[M-H-H2O]-",
                     "[2M-H]-", "[M+Na-2H]-", "[M+Br]-", "[M+TFA-H]-"),
            nmol = c(1, 1, 1, 1, 1, 2, 1, 1, 1),
            charge = c(1, 2, 1, 1, 1, 1, 1, 1, 1),
            massdiff = c(-1.00782, -2.01455, 34.96940, 44.99820, -19.01784,
                         -1.00782, 20.97412, 78.91885, 112.98559),
            stringsAsFactors = FALSE
        )
    } else {
        stop("mode must be 'positive' or 'negative'")
    }
}

#' Parse GraphML Clusters
#' 
#' Parse an FBMN graphml file and extract cluster/component assignments
#' 
#' @param graphml_path Path to graphml file
#' @param cluster_attr Name of the attribute containing cluster/component ID
#'                     Common values: "componentindex", "cluster", "component"
#' @param feature_attr Name of the attribute containing feature ID
#'                     Common values: "shared name", "id", "label"
#' @return Named vector: feature_id -> cluster_id
#' @export
#' @examples
#' \dontrun{
#' clusters <- parseGraphmlClusters("network.graphml")
#' clusters <- parseGraphmlClusters("network.graphml", 
#'                                   cluster_attr = "componentindex",
#'                                   feature_attr = "shared name")
#' }
parseGraphmlClusters <- function(graphml_path, 
                                  cluster_attr = "componentindex",
                                  feature_attr = "shared name") {
    
    if (!requireNamespace("xml2", quietly = TRUE)) {
        stop("Package 'xml2' is required for parsing graphml files. ",
             "Please install it with: install.packages('xml2')")
    }
    
    if (!file.exists(graphml_path)) {
        stop(sprintf("File not found: %s", graphml_path))
    }
    
    doc <- xml2::read_xml(graphml_path)
    ns <- xml2::xml_ns(doc)
    
    # Find key definitions
    keys <- xml2::xml_find_all(doc, ".//d1:key", ns)
    key_map <- setNames(
        xml2::xml_attr(keys, "id"),
        xml2::xml_attr(keys, "attr.name")
    )
    
    cluster_key <- key_map[[cluster_attr]]
    if (is.null(cluster_key)) {
        available <- names(key_map)
        stop(sprintf("Cluster attribute '%s' not found. Available: %s", 
                     cluster_attr, paste(available, collapse = ", ")))
    }
    
    feature_key <- key_map[[feature_attr]]
    
    nodes <- xml2::xml_find_all(doc, ".//d1:node", ns)
    
    result <- lapply(nodes, function(node) {
        node_id <- xml2::xml_attr(node, "id")
        
        cluster_data <- xml2::xml_find_first(
            node, 
            sprintf(".//d1:data[@key='%s']", cluster_key), 
            ns
        )
        cluster_val <- if (!is.na(cluster_data)) xml2::xml_text(cluster_data) else NA
        
        if (!is.null(feature_key)) {
            feat_data <- xml2::xml_find_first(
                node, 
                sprintf(".//d1:data[@key='%s']", feature_key), 
                ns
            )
            feat_val <- if (!is.na(feat_data)) xml2::xml_text(feat_data) else node_id
        } else {
            feat_val <- node_id
        }
        
        c(feature = feat_val, cluster = cluster_val)
    })
    
    df <- do.call(rbind, result)
    df <- as.data.frame(df, stringsAsFactors = FALSE)
    
    clusters <- setNames(df$cluster, df$feature)
    
    n_features <- length(clusters)
    n_clustered <- sum(!is.na(clusters))
    n_clusters <- length(unique(clusters[!is.na(clusters)]))
    
    message(sprintf("Parsed %d features: %d in %d clusters, %d singletons",
                    n_features, n_clustered, n_clusters, n_features - n_clustered))
    
    clusters
}

#' Parse GraphML Edges to Build Clusters
#' 
#' Parse a graphml file using edge connectivity to determine clusters
#' 
#' @param graphml_path Path to graphml file
#' @return Named vector: feature_id -> cluster_id
#' @export
#' @examples
#' \dontrun{
#' clusters <- parseGraphmlEdges("network.graphml")
#' }
parseGraphmlEdges <- function(graphml_path) {
    
    if (!requireNamespace("xml2", quietly = TRUE)) {
        stop("Package 'xml2' is required. Install with: install.packages('xml2')")
    }
    
    doc <- xml2::read_xml(graphml_path)
    ns <- xml2::xml_ns(doc)
    
    edges <- xml2::xml_find_all(doc, ".//d1:edge", ns)
    
    edge_list <- lapply(edges, function(e) {
        c(source = xml2::xml_attr(e, "source"), 
          target = xml2::xml_attr(e, "target"))
    })
    
    edge_df <- do.call(rbind, edge_list)
    edge_df <- as.data.frame(edge_df, stringsAsFactors = FALSE)
    
    if (nrow(edge_df) == 0) {
        message("No edges found")
        return(character(0))
    }
    
    # Build clusters from connected components
    if (requireNamespace("igraph", quietly = TRUE)) {
        g <- igraph::graph_from_data_frame(edge_df, directed = FALSE)
        components <- igraph::components(g)
        clusters <- setNames(as.character(components$membership), igraph::V(g)$name)
    } else {
        # Manual union-find
        all_nodes <- unique(c(edge_df$source, edge_df$target))
        parent <- setNames(all_nodes, all_nodes)
        
        find <- function(x) {
            if (parent[[x]] != x) parent[[x]] <<- find(parent[[x]])
            parent[[x]]
        }
        
        union <- function(x, y) {
            px <- find(x)
            py <- find(y)
            if (px != py) parent[[px]] <<- py
        }
        
        for (i in seq_len(nrow(edge_df))) {
            union(edge_df$source[i], edge_df$target[i])
        }
        
        clusters <- sapply(all_nodes, find)
        cluster_ids <- as.integer(factor(clusters))
        clusters <- setNames(as.character(cluster_ids), all_nodes)
    }
    
    n_clusters <- length(unique(clusters))
    message(sprintf("Found %d features in %d connected components", 
                    length(clusters), n_clusters))
    
    clusters
}
