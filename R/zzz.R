# ==============================================================================
# zzz.R - Package Loading
# ==============================================================================

.onAttach <- function(libname, pkgname) {
    packageStartupMessage(
        "featureCollapse v", utils::packageVersion("featureCollapse"), "\n",
        "Layered feature grouping and collapsing for LC-MS metabolomics\n",
        "Documentation: ?collapseFeatureGroups"
    )
}

.onLoad <- function(libname, pkgname) {
    # Any initialization code here
}
