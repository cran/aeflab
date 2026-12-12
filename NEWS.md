# aeflab 0.1.0

* First version: the analytic core of the QGIS plugin zero2earthembeddings 0.1.0 in base R.
* De-quantisation, PCA, example-based similarity, Otsu, MAD and percentile thresholds.
* Spherical k-means with k-means++ seeding, cosine silhouette, Calinski-Harabasz and
  Davies-Bouldin indices, and k selection.
* k nearest neighbours, nearest prototype and multinomial logistic classifiers.
* Spatial block and random cross-validation folds, confusion metrics with quantity and
  allocation disagreement.
* Area of applicability, change between years, polygon embeddings, design-based area
  estimation, sample size and allocation.
* `np_rng()`, a port of NumPy's PCG64 generator, so seeded results equal the plugin's.
* Test suite against values written by the plugin's NumPy code.
