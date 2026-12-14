#' Method registry
#'
#' The methods of the package with a short label, the plain-text formula, the formula in
#' LaTeX (KaTeX-compatible, with stable equation numbers) and the reference keys.
#'
#' The registry is shared with the 'Python' reference implementation, so it also lists
#' eq. 14 (random forest), which has no function in this package; the `implemented` column
#' is `FALSE` for it.
#'
#' @return A data frame with columns `number`, `key`, `label`, `formula`, `latex`,
#'   `reference`, `outputs` and `implemented` (`TRUE` when the package has a function for
#'   the method), ordered by equation number.
#' @examples
#' m <- aef_methods()
#' m[m$key == "aoa", c("label", "reference")]
#' m[!m$implemented, c("number", "label")]
#' cat(m$latex[m$key == "olofsson"])
#' @export
aef_methods <- function() {
  rows <- list(
    list(1L, "dequant", r"[De-quantisation]", r"[x = sign(q)(q/127.5)^2, q in [-127, 127], -128 = nodata; x^ = x/||x||]",
         r"[x_c = \operatorname{sign}(q_c)\left(\frac{q_c}{127.5}\right)^{2},\quad q_c \in [-127, 127],\qquad \hat{\mathbf{x}} = \frac{\mathbf{x}}{\lVert \mathbf{x} \rVert}]",
         r"[Google 2026; Brown et al. 2025]", r"[unit vectors]"),
    list(2L, "pca", r"[PCA colour composite]", r"[SVD of centred unit vectors; scores 1-3 to RGB, 2-98 % stretch]",
         r"[\mathbf{X} - \bar{\mathbf{x}} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^{\top},\qquad\rho_c = \frac{\sigma_c^{2}}{\sum_{l} \sigma_l^{2}}]",
         r"[Jolliffe 2002]", r"[PCA RGB raster]"),
    list(3L, "sim_mean", r"[Similarity, mean prototype]", r"[s = x^.p^, p^ = normalise(sum x^_i)]",
         r"[s(\hat{\mathbf{x}}) = \hat{\mathbf{x}}^{\top}\hat{\mathbf{p}},\qquad\hat{\mathbf{p}} = \frac{\sum_i \hat{\mathbf{x}}_i}{\lVert \sum_i \hat{\mathbf{x}}_i \rVert}]",
         r"[Brown et al. 2025]", r"[score raster]"),
    list(4L, "sim_max", r"[Similarity, nearest example]", r"[s = max_i x^.x^_i]",
         r"[s(\hat{\mathbf{x}}) = \max_i \hat{\mathbf{x}}^{\top}\hat{\mathbf{x}}_i]",
         r"[Brown et al. 2025]", r"[score raster]"),
    list(5L, "sim_contrast", r"[Similarity, contrast]", r"[s = x^.p^+ - x^.p^-; Otsu on the pixels with s > 0]",
         r"[s(\hat{\mathbf{x}}) = \hat{\mathbf{x}}^{\top}\hat{\mathbf{p}}_{+} - \hat{\mathbf{x}}^{\top}\hat{\mathbf{p}}_{-}]",
         r"[Brown et al. 2025]", r"[score raster]"),
    list(6L, "otsu", r"[Otsu threshold]", r"[t* = argmax w0 w1 (mu0 - mu1)^2]",
         r"[t^{*} = \arg\max_{t}\ \omega_0(t)\,\omega_1(t)\,\bigl(\mu_0(t) - \mu_1(t)\bigr)^{2}]",
         r"[Otsu 1979]", r"[threshold]"),
    list(7L, "mad", r"[MAD threshold]", r"[t = median + k 1.4826 MAD]",
         r"[t = \tilde{d} + k \cdot 1.4826 \cdot \operatorname{median}_i \lvert d_i - \tilde{d} \rvert]",
         r"[Leys et al. 2013]", r"[threshold]"),
    list(8L, "skmeans", r"[Spherical k-means]", r"[argmax_k x^.c_k, c_k = normalise(sum members), k-means++ seeding]",
         r"[k(i) = \arg\max_{k} \hat{\mathbf{x}}_i^{\top}\mathbf{c}_k,\qquad\mathbf{c}_k = \frac{\sum_{i: k(i) = k} \hat{\mathbf{x}}_i}{\lVert \sum_{i: k(i) = k} \hat{\mathbf{x}}_i \rVert},\qquad J = \sum_i \bigl(1 - \hat{\mathbf{x}}_i^{\top}\mathbf{c}_{k(i)}\bigr)]",
         r"[Dhillon & Modha 2001; Arthur & Vassilvitskii 2007]", r"[cluster raster]"),
    list(9L, "silhouette", r"[Silhouette (cosine)]", r"[s_i = (b_i - a_i)/max(a_i, b_i), d = 1 - cos]",
         r"[s_i = \frac{b_i - a_i}{\max(a_i, b_i)},\qquad d(\hat{\mathbf{x}}, \hat{\mathbf{y}}) = 1 - \hat{\mathbf{x}}^{\top}\hat{\mathbf{y}}]",
         r"[Rousseeuw 1987]", r"[k diagnostics]"),
    list(10L, "ch_db", r"[Calinski-Harabasz and Davies-Bouldin]", r"[on chordal distance ||x^-y^||^2 = 2 - 2 x^.y^]",
         r"[\mathrm{CH} = \frac{B/(k-1)}{W/(n-k)},\qquad \mathrm{DB} = \frac{1}{k}\sum_{c}\max_{c' \ne c}\frac{S_c + S_{c'}}{\lVert \boldsymbol{\mu}_c - \boldsymbol{\mu}_{c'} \rVert},\qquad\lVert \hat{\mathbf{x}} - \hat{\mathbf{y}} \rVert^{2} = 2 - 2\,\hat{\mathbf{x}}^{\top}\hat{\mathbf{y}}]",
         r"[Calinski & Harabasz 1974; Davies & Bouldin 1979]", r"[k diagnostics]"),
    list(11L, "knn", r"[k nearest neighbours (cosine)]", r"[similarity-weighted votes of the k most similar samples]",
         r"[P(c \mid \hat{\mathbf{x}}) = \frac{\sum_{i \in N_k(\hat{\mathbf{x}}),\, y_i = c} w_i}{\sum_{i \in N_k(\hat{\mathbf{x}})} w_i},\qquad w_i = \max(\hat{\mathbf{x}}^{\top}\hat{\mathbf{x}}_i,\ 10^{-6})]",
         r"[Cover & Hart 1967]", r"[class, probability, margin]"),
    list(12L, "prototype", r"[Nearest prototype]", r"[softmax(x^.p^_c / tau), tau = 0.05]",
         r"[P(c \mid \hat{\mathbf{x}}) = \frac{\exp(\hat{\mathbf{x}}^{\top}\hat{\mathbf{p}}_c/\tau)}{\sum_{l}\exp(\hat{\mathbf{x}}^{\top}\hat{\mathbf{p}}_l/\tau)},\qquad \tau = 0.05]",
         r"[Brown et al. 2025]", r"[class, probability, margin]"),
    list(13L, "logistic", r"[Multinomial logistic regression]", r"[L2 lambda = 1e-3, Nesterov gradient, step 1/L]",
         r"[\min_{\mathbf{W}}\ -\frac{1}{n}\sum_{i}\log \operatorname{softmax}(\mathbf{W}^{\top}\tilde{\mathbf{x}}_i)_{y_i} + \frac{\lambda}{2}\lVert \mathbf{W} \rVert^{2},\qquad L = \tfrac{1}{2}\lambda_{\max}(\tilde{\mathbf{X}}^{\top}\tilde{\mathbf{X}})/n + \lambda]",
         r"[Bishop 2006]", r"[class, probability, margin]"),
    list(14L, "rf", r"[Random forest (scikit-learn)]", r"[bagged decision trees]",
         r"[P(c \mid \mathbf{x}) = \frac{1}{B}\sum_{b=1}^{B} P_b(c \mid \mathbf{x})]",
         r"[Breiman 2001]", r"[class, probability, margin]"),
    list(15L, "blockcv", r"[Spatial block cross-validation]", r"[square blocks, seeded greedy balance of sample counts]",
         r"[\Delta_{\mathrm{opt}} = \mathrm{OA}_{\mathrm{random}} - \mathrm{OA}_{\mathrm{blocks}}]",
         r"[Roberts et al. 2017; Valavi et al. 2019]", r"[OA (blocks), OA (random), optimism gap]"),
    list(16L, "disagreement", r"[Quantity and allocation disagreement]", r"[Q = 1/2 sum|p+g - pg+|, A = 1/2 sum 2 min(...)]",
         r"[Q = \tfrac{1}{2}\sum_{g}\lvert p_{+g} - p_{g+} \rvert,\qquad A = \tfrac{1}{2}\sum_{g} 2\min(p_{g+} - p_{gg},\ p_{+g} - p_{gg})]",
         r"[Pontius & Millones 2011]", r"[Q, A]"),
    list(17L, "aoa", r"[Area of applicability]", r"[DI = min_i ||x^-x^_i|| / dbar; threshold = min(Q3 + 1.5 IQR, max training DI)]",
         r"[\mathrm{DI}(\hat{\mathbf{x}}) = \frac{\min_i \lVert \hat{\mathbf{x}} - \hat{\mathbf{x}}_i \rVert}{\bar{d}},\qquad \mathrm{AOA} = \{\mathrm{DI} \le \min(Q_3 + 1.5\,\mathrm{IQR},\ \max_i \mathrm{DI}_i)\}]",
         r"[Meyer & Pebesma 2021]", r"[DI raster, AOA mask]"),
    list(18L, "olofsson", r"[Design-based accuracy and area]", r"[p_ij = W_i n_ij/n_i; A_j = A sum_i p_ij; 95 % CI]",
         r"[\hat{p}_{ij} = W_i\frac{n_{ij}}{n_{i\cdot}},\quad \hat{A}_j = A\sum_i \hat{p}_{ij},\quad S(\hat{p}_{\cdot j}) = \sqrt{\sum_i W_i^{2}\frac{\frac{n_{ij}}{n_{i\cdot}}\bigl(1 - \frac{n_{ij}}{n_{i\cdot}}\bigr)}{n_{i\cdot} - 1}},\quad \hat{A}_j \pm 1.96\,A\,S(\hat{p}_{\cdot j})]",
         r"[Olofsson et al. 2014]", r"[area +/- CI, OA/UA/PA +/- CI]"),
    list(19L, "change", r"[Change distance]", r"[d = 1 - x^_t.x^_{t+1}; total, max, change year]",
         r"[d_t = 1 - \hat{\mathbf{x}}_t^{\top}\hat{\mathbf{x}}_{t+1} \in [0, 2],\qquad t^{*} = \arg\max_t d_t,\qquad y_{\mathrm{change}} = y_{t^{*}+1}]",
         r"[Brown et al. 2025]", r"[distance, change year, change regions]"),
    list(20L, "zonal", r"[Polygon embedding]", r"[m = mean x^, R = ||m||, embedding m/||m||]",
         r"[\bar{\mathbf{m}} = \frac{1}{n}\sum_{i=1}^{n}\hat{\mathbf{x}}_i,\qquad \bar{R} = \lVert \bar{\mathbf{m}} \rVert \in [0, 1],\qquad \hat{\mathbf{e}} = \bar{\mathbf{m}}/\bar{R}]",
         r"[Mardia & Jupp 2000]", r"[e00..e63, coherence]"),
    list(21L, "sample_size", r"[Sample size for a target precision]", r"[n = (sum_i W_i S_i / S(O))^2, S_i = sqrt(U_i (1 - U_i))]",
         r"[n = \left(\frac{\sum_i W_i S_i}{S(\hat{O})}\right)^{2},\qquad S_i = \sqrt{U_i\,(1 - U_i)}]",
         r"[Olofsson et al. 2014]", r"[total sample size n]")
  )
  out <- as.data.frame(do.call(rbind, lapply(rows, function(r) {
    as.data.frame(stats::setNames(r, c("number", "key", "label", "formula", "latex", "reference",
                                       "outputs")), stringsAsFactors = FALSE)
  })), stringsAsFactors = FALSE)
  out$implemented <- out$key != "rf"
  out[order(out$number), , drop = FALSE]
}
