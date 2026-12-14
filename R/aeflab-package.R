#' aeflab: Analytics for Satellite Embedding Fields
#'
#' Base-R analytics for annual satellite embedding fields such as Google's AlphaEarth
#' Foundations product: Int8 de-quantisation, PCA, example-based similarity, automatic
#' thresholds, spherical k-means with model selection, few-label classification, spatial
#' block cross-validation, the area of applicability, change between years, polygon
#' embeddings and design-based area estimation. Results are checked against an independent
#' NumPy implementation, and seeded random draws match NumPy (see [np_rng()]).
#'
#' Embeddings are passed as numeric matrices with one row per pixel and one column per
#' channel. [embedding_matrix()] reads them from a `terra::SpatRaster`.
#'
#' @keywords internal
#' @importFrom stats predict
"_PACKAGE"
