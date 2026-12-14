# aeflab 0.1.1

* Tests compare NumPy reference doubles exactly on platforms without long double (macOS arm64).
* `cross_validate()` and `fit_classifier()` accept factor labels; they are used through
  `as.character()`, so a factor no longer gives `NaN` accuracy.
* `area_estimate()` warns when a map class with mapped area has no reference samples (its
  area dropped out silently) and when a class has a single sample (no variance term).
* `block_folds()` stops when all samples fall in one block and warns when fewer blocks than
  `n_folds` hold samples, instead of returning empty folds silently.
* `simulate_embeddings(seed = )` no longer resets the global random stream; the seed is
  local to the call.
* `aef_methods()` gains an `implemented` column; eq. 14 (random forest) is marked as not
  implemented in R.
* Documentation: the value-based raw Int8 detection of `embedding_matrix()` and its limits,
  with a recommendation to set `raw =` explicitly; the lenient area-of-applicability threshold
  with few, spatially clustered labels.

# aeflab 0.1.0

* First version, in base R.
* De-quantisation, PCA, example-based similarity, Otsu, MAD and percentile thresholds.
* Spherical k-means with k-means++ seeding, cosine silhouette, Calinski-Harabasz and
  Davies-Bouldin indices, and k selection.
* k nearest neighbours, nearest prototype and multinomial logistic classifiers.
* Spatial block and random cross-validation folds, confusion metrics with quantity and
  allocation disagreement.
* Area of applicability, change between years, polygon embeddings, design-based area
  estimation, sample size and allocation.
* `np_rng()`, a port of NumPy's PCG64 generator, so seeded results equal NumPy's.
* Test suite against reference values from an independent Python/NumPy implementation.
