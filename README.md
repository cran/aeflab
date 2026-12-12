# aeflab

Analytics for annual satellite embedding fields, such as Google's AlphaEarth Foundations
product, in base R. The package is the analytic core of the QGIS plugin
[zero2earthembeddings](https://gitlab.com/geophilo1/zero2earthembeddings) and returns the
same numbers as the plugin's NumPy code: its test suite checks the R functions against
values written by the plugin itself, and its random draws come from a port of NumPy's
default generator, so seeded clusters and cross-validation folds match as well.

Embeddings are passed as numeric matrices with one row per pixel and one column per channel.
Only `stats` is imported; `terra` is optional for reading and writing rasters.

## What it does

| Task | Functions |
|------|-----------|
| Stored Int8 values to unit vectors | `dequantise()`, `quantise()`, `to_unit()`, `normalise_rows()`, `embedding_matrix()` |
| Principal components | `pca_embeddings()`, `pca_scores()` |
| Search from examples | `prototype_vector()`, `similarity_score()` |
| Thresholds | `otsu_threshold()`, `mad_threshold()`, `percentile_threshold()` |
| Clusters | `spherical_kmeans()`, `select_k()`, `silhouette_cosine()`, `calinski_harabasz()`, `davies_bouldin()`, `cluster_profiles()` |
| Classification | `fit_classifier()` (k nearest neighbours, nearest prototype, logistic regression), `winner_margin()` |
| Validation | `block_folds()`, `random_folds()`, `cross_validate()`, `confusion_metrics()` |
| Area of applicability | `fit_aoa()`, `aoa_dissimilarity()`, `aoa_inside()` |
| Change and polygons | `pair_distance()`, `change_trajectory()`, `mean_resultant()`, `polygon_similarity()` |
| Area estimation | `area_estimate()`, `sample_size()`, `allocate_sample()` |
| Reproducible draws | `np_rng()` |

## Installation

From GitLab:

```r
install.packages("remotes")
remotes::install_gitlab("geophilo1/aeflab")
```

From a local copy of the repository:

```r
install.packages(c("knitr", "rmarkdown", "testthat"))  # to build the vignette and run tests
install.packages("path/to/aeflab", repos = NULL, type = "source")
```

## Usage

```r
library(aeflab)

# synthetic embeddings in spatial patches (not AlphaEarth data)
s <- simulate_embeddings(n_per_class = 80, n_classes = 4, noise = 1.2, patch_noise = 2,
                         extent = 6000, seed = 2026)

# search from five examples, with an Otsu threshold
score <- similarity_score(s$X, s$X[which(s$y == 1)[1:5], ], mode = "mean")
matched <- score > otsu_threshold(score)

# spatial block versus random cross-validation
cv_blocks <- cross_validate(s$X, s$y, block_folds(s$xy, 1000, 5, seed = 42), "knn", k = 5)
cv_random <- cross_validate(s$X, s$y, random_folds(nrow(s$X), 5, seed = 42), "knn", k = 5)
cv_random$oa - cv_blocks$oa   # optimism gap

# area of applicability of a model trained on three classes
train <- s$y != 4
aoa <- fit_aoa(s$X[train, ], block_folds(s$xy[train, ], 1000, 5))
mean(aoa_inside(aoa, s$X[!train, ]))   # share of the unseen class inside the AOA

# design-based area with 95 % intervals (Olofsson et al. 2014, section 5)
n <- matrix(c(66, 0, 5, 4, 0, 55, 8, 12, 1, 0, 153, 11, 2, 1, 9, 313), 4, byrow = TRUE)
area_estimate(n, c(200000, 150000, 3200000, 6450000) * 0.09, c("df", "gf", "f", "nf"))
```

With a raster of real embeddings:

```r
r <- terra::rast("embeddings_2024.tif")   # 64 bands, Int8 as stored by Google
X <- embedding_matrix(r)                    # de-quantised unit rows, NaN for nodata
score <- similarity_score(X, X[c(1200, 5310, 8017), ], mode = "max")
terra::plot(to_raster(score, r, "score"))
```

The vignette `vignette("aeflab")` walks through the whole workflow.

## Methods

Stored values $q \in [-127, 127]$ map to unit vectors by

$$
x_c = \operatorname{sign}(q_c)\left(\frac{q_c}{127.5}\right)^{2},\qquad
\hat{\mathbf{x}} = \frac{\mathbf{x}}{\lVert \mathbf{x} \rVert},
$$

and every distance follows from dot products, since
$\lVert \hat{\mathbf{x}} - \hat{\mathbf{y}} \rVert^{2} = 2 - 2\,\hat{\mathbf{x}}^{\top}\hat{\mathbf{y}}$.
The dissimilarity index of the area of applicability (Meyer and Pebesma 2021) is

$$
\mathrm{DI}(\hat{\mathbf{x}}) = \frac{\min_i \lVert \hat{\mathbf{x}} - \hat{\mathbf{x}}_i \rVert}{\bar{d}},
\qquad
\mathrm{AOA} = \{\mathrm{DI} \le \min(Q_3 + 1.5\,\mathrm{IQR},\ \max_i \mathrm{DI}_i)\},
$$

and the stratified area estimate (Olofsson et al. 2014) is

$$
\hat{p}_{ij} = W_i\frac{n_{ij}}{n_{i\cdot}},\qquad \hat{A}_j = A\sum_i \hat{p}_{ij},\qquad
\hat{A}_j \pm 1.96\,A\,S(\hat{p}_{\cdot j}).
$$

`aef_methods()` returns all 21 equations of the plugin manual in LaTeX with their references.

## Agreement with the plugin

`data-raw/make_golden.py` runs the plugin's `core/analytics` (pure NumPy) and writes the
expected values to `tests/testthat/fixtures`. The tests compare against them: integer
results (cluster labels, folds, block ids, chosen $k$, iteration counts) must be identical,
and real-valued results agree to $10^{-6}$ or better (the plugin computes some products in
single precision). Labels, folds and block ids are 1-based in R and 0-based in the plugin.
The plugin's random forest (scikit-learn) is not part of the package.

## Citation

```r
citation("aeflab")
```

## Contributing

Bug reports, questions and merge requests are welcome on the
[issue tracker](https://gitlab.com/geophilo1/aeflab/-/work_items); see
[CONTRIBUTING.md](https://gitlab.com/geophilo1/aeflab/-/blob/main/CONTRIBUTING.md). Taking part in the project means accepting the
[Code of Conduct](https://gitlab.com/geophilo1/aeflab/-/blob/main/CODE_OF_CONDUCT.md).

## Licence

GPL (>= 2), see [LICENSE.md](https://gitlab.com/geophilo1/aeflab/-/blob/main/LICENSE.md). The AlphaEarth Foundations Satellite Embedding dataset is produced by Google
and Google DeepMind and is licensed under CC BY 4.0; this package contains none of its data.
