## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 6, fig.height = 4)

## -----------------------------------------------------------------------------
library(aeflab)

## -----------------------------------------------------------------------------
dequantise(c(-127L, -64L, 0L, 64L, 127L, -128L))
q <- quantise(normalise_rows(matrix(stats::rnorm(3 * 64), 3)))
q[2, 5] <- -128L
u <- to_unit(q)
u$valid
round(sqrt(rowSums(u$x[u$valid, ]^2)), 6)

## -----------------------------------------------------------------------------
s <- simulate_embeddings(n_per_class = 80, n_classes = 4, d = 64,
                         noise = 1.2, patch_noise = 2,
                         extent = 6000, patches = 3, seed = 2026)
X <- s$X
y <- s$y
dim(X)
plot(s$xy, col = y, pch = 19, cex = 0.6, asp = 1, xlab = "x (m)", ylab = "y (m)")

## -----------------------------------------------------------------------------
p <- pca_embeddings(X)
round(p$explained_ratio[1:5], 3)
sc <- pca_scores(p, X, 2)
plot(sc, col = y, pch = 19, cex = 0.6, xlab = "PC 1", ylab = "PC 2")

## -----------------------------------------------------------------------------
pos <- X[which(y == 1)[1:5], ]
score <- similarity_score(X, pos, mode = "mean")
t <- otsu_threshold(score)
t
table(match = score > t, class = y)

## -----------------------------------------------------------------------------
sk <- select_k(X, k_min = 2, k_max = 14, seed = 42, n_init = 2)
data.frame(k = sk$k, silhouette = round(sk$silhouette, 3), ch = round(sk$ch, 1),
           db = round(sk$db, 3))
sk$chosen_k
km <- spherical_kmeans(X, sk$chosen_k, seed = 42)

## -----------------------------------------------------------------------------
purity <- tapply(y, km$labels, function(v) max(table(v)) / length(v))
round(purity, 2)

## -----------------------------------------------------------------------------
fb <- block_folds(s$xy, block_size = 1000, n_folds = 5, seed = 42)
fr <- random_folds(nrow(X), n_folds = 5, seed = 42)
cv_b <- cross_validate(X, y, fb, "knn", k = 5)
cv_r <- cross_validate(X, y, fr, "knn", k = 5)
c(blocks = cv_b$oa, random = cv_r$oa, gap = cv_r$oa - cv_b$oa)
cv_b$confusion
c(quantity = cv_b$quantity, allocation = cv_b$allocation)

## -----------------------------------------------------------------------------
train <- y != 4
fit <- fit_classifier(X[train, ], y[train], "knn", k = 5)
aoa <- fit_aoa(X[train, ], fb[train])
inside <- aoa_inside(aoa, X)
table(inside = inside, class = y)

## -----------------------------------------------------------------------------
n <- matrix(c(66, 0, 5, 4,
              0, 55, 8, 12,
              1, 0, 153, 11,
              2, 1, 9, 313), 4, byrow = TRUE)
mapped_ha <- c(200000, 150000, 3200000, 6450000) * 0.09
area_estimate(n, mapped_ha, c("deforestation", "forest gain", "stable forest", "stable non-forest"))

## -----------------------------------------------------------------------------
n_total <- sample_size(weights = mapped_ha, users = c(0.7, 0.6, 0.9, 0.95), target_se = 0.01)
n_total
allocate_sample(stats::setNames(mapped_ha, c("df", "gf", "f", "nf")), n_total, 50)

## -----------------------------------------------------------------------------
year1 <- X[1:100, ]
year2 <- normalise_rows(year1 + matrix(stats::rnorm(100 * 64, sd = 0.02), 100))
year3 <- year2
year3[1:20, ] <- X[241:260, ]
tr <- change_trajectory(list(year1, year2, year3))
table(step = tr$max_step, changed = seq_len(100) <= 20)
summary(tr$endpoints[1:20])
summary(tr$endpoints[21:100])

## -----------------------------------------------------------------------------
aef_methods()[, c("number", "label", "reference", "implemented")]

