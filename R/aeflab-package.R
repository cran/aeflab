#' aeflab: Analytics for Satellite Embedding Fields
#'
#' Base-R implementations of the analytics of the QGIS plugin zero2earthembeddings for
#' annual satellite embedding fields such as Google's AlphaEarth Foundations product: Int8
#' de-quantisation, PCA, example-based similarity, automatic thresholds, spherical k-means
#' with model selection, few-label classification, spatial block cross-validation, the area
#' of applicability, change between years, polygon embeddings and design-based area
#' estimation. Results match the plugin's NumPy code, including its seeded random draws
#' (see [np_rng()]).
#'
#' Embeddings are passed as numeric matrices with one row per pixel and one column per
#' channel. [embedding_matrix()] reads them from a `terra::SpatRaster`.
#'
#' @keywords internal
#' @importFrom stats predict
"_PACKAGE"
