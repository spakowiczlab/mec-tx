# Internal helpers for select_optimal_clustering(): candidate algorithms,
# diagnostics (coverage, size, stability, homogeneity, similarity) and
# clustering/homogeneity on precomputed distance matrices.

# Candidate clustering algorithms compared by select_optimal_clustering().
#
# Each function takes (X, k) and returns an integer vector of cluster labels
# in the SAME row order as X. A vector of NA signals a failed fit.

#' k-means candidate
#' @param X Numeric matrix or data frame, one row per patient.
#' @param k Number of clusters.
#' @importFrom stats kmeans
#' @noRd
cluster_kmeans <- function(X, k) {
  stats::kmeans(X, centers = k, nstart = 25)$cluster
}

#' Build a clustering function that reads an EXISTING clustering
#'
#' Returns a function with signature (X, k) that looks up the labels already
#' stored in a `Cluster_surv` table (as produced by [tx_cluster_surv()]) instead
#' of re-clustering. This lets the k-means result that is already used
#' downstream (twin panels, biomarker tests) represent k-means in the method
#' comparison, because k-means is not reproducible across different `k_range`
#' calls even with a fixed seed.
#'
#' @param Cluster_surv Data frame from [tx_cluster_surv()], computed with the
#'   full `k_range` being compared.
#' @param sample_col Name of the sample ID column. Default `"sample"`.
#' @param prefix Prefix of the cluster columns. Default `"Cluster_k"`
#'   (columns `Cluster_k3`, `Cluster_k4`, ...).
#' @return A function `function(X, k)` returning cluster labels matched to
#'   `rownames(X)`.
#' @noRd
cluster_from_existing <- function(Cluster_surv, sample_col = "sample",
                                  prefix = "Cluster_k") {
  function(X, k) {
    kc <- paste0(prefix, k)
    if (!kc %in% names(Cluster_surv)) {
      warning("cluster_from_existing(): column '", kc,
              "' not found in Cluster_surv.", call. = FALSE)
      return(rep(NA_integer_, nrow(X)))
    }
    # Match by sample ID, never by row position.
    idx <- match(rownames(X), Cluster_surv[[sample_col]])
    if (any(is.na(idx))) {
      warning("cluster_from_existing(): ", sum(is.na(idx)),
              " sample(s) in X not found in Cluster_surv.", call. = FALSE)
    }
    Cluster_surv[[kc]][idx]
  }
}

#' Gaussian mixture candidate (spherical, equal volume)
#'
#' The "EII" model is the closest mixture-model analogue of k-means and is much
#' faster than searching all covariance structures.
#' @importFrom mclust Mclust mclustBIC
#' @noRd
cluster_gmm <- function(X, k) {
  fit <- tryCatch(
    mclust::Mclust(X, G = k, modelNames = "EII", verbose = FALSE),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    warning("cluster_gmm(): Mclust (EII) failed to fit at k = ", k,
            call. = FALSE)
    return(rep(NA_integer_, nrow(X)))
  }
  fit$classification
}

#' Ward hierarchical candidate
#' @importFrom stats hclust cutree dist
#' @noRd
cluster_hclust_ward <- function(X, k) {
  stats::cutree(stats::hclust(stats::dist(X), method = "ward.D2"), k = k)
}

#' Complete-linkage hierarchical candidate
#'
#' A different linkage criterion from Ward's variance minimisation, so it
#' separates "hierarchical clustering in general" from "Ward linkage".
#' @noRd
cluster_hclust_complete <- function(X, k) {
  stats::cutree(stats::hclust(stats::dist(X), method = "complete"), k = k)
}

#' PAM (k-medoids) candidate
#'
#' Cluster centres are actual patients, so a single extreme patient cannot pull
#' a centre off-target the way it can in k-means.
#' @noRd
cluster_pam <- function(X, k) {
  tryCatch(
    cluster::pam(X, k = k, pamonce = 6)$clustering,
    error = function(e) {
      warning("cluster_pam(): pam() failed at k = ", k, call. = FALSE)
      rep(NA_integer_, nrow(X))
    }
  )
}

#' Spectral clustering candidate
#'
#' Can capture non-convex cluster shapes that k-means, GMM and PAM cannot.
#' Requires the suggested package kernlab.
#' @noRd
cluster_spectral <- function(X, k) {
  tryCatch({
    fit <- kernlab::specc(as.matrix(X), centers = k)
    as.integer(fit)
  }, error = function(e) {
    warning("cluster_spectral(): specc() failed at k = ", k, " -- ",
            conditionMessage(e), call. = FALSE)
    rep(NA_integer_, nrow(X))
  })
}

#' Default list of candidate algorithms
#'
#' A function (not a top-level object) so that it does not depend on file
#' collation order. Spectral clustering is dropped, with a warning, when the
#' suggested package kernlab is not installed.
#' @noRd
.default_cluster_methods <- function() {
  m <- list(
    kmeans          = cluster_kmeans,
    gmm             = cluster_gmm,
    hclust_ward     = cluster_hclust_ward,
    hclust_complete = cluster_hclust_complete,
    pam             = cluster_pam,
    spectral        = cluster_spectral
  )
  if (!requireNamespace("kernlab", quietly = TRUE)) {
    warning("Package 'kernlab' is not installed: spectral clustering is ",
            "skipped. Install it with install.packages(\"kernlab\") to ",
            "include it in the comparison.", call. = FALSE)
    m$spectral <- NULL
  }
  m
}

# =========================================================================

# Diagnostics used by select_optimal_clustering(): hard constraints
# (coverage, minimum cluster size), stability, homogeneity and similarity.
# Internal functions; not exported.

utils::globalVariables(c(
  "sample", "dom_type_tx", "cluster", "n", "type", "t0", "t1", "seg_duration",
  "status", "perm_p", "perm_p_fdr", "duration_years", "avg_similarity_pct",
  "method_score"
))

# -------------------------------------------------------------------------
# Coverage (hard constraint)
# -------------------------------------------------------------------------

#' Does every required treatment type dominate at least one cluster?
#' @importFrom dplyr left_join select count group_by slice_max ungroup pull
#' @importFrom tibble tibble
#' @noRd
.check_coverage <- function(cluster_labels, share_df, sample_ids,
                            required_types) {
  df <- tibble::tibble(sample = sample_ids, cluster = cluster_labels) %>%
    dplyr::left_join(
      share_df %>% dplyr::select(sample, dom_type_tx),
      by = "sample"
    )
  
  covered <- df %>%
    dplyr::count(cluster, dom_type_tx) %>%
    dplyr::group_by(cluster) %>%
    dplyr::slice_max(n, n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::pull(dom_type_tx) %>%
    unique()
  
  all(required_types %in% covered)
}

# -------------------------------------------------------------------------
# Minimum cluster size (hard constraint)
# -------------------------------------------------------------------------

#' @noRd
.check_min_cluster_size <- function(cluster_labels, min_size) {
  min(table(cluster_labels)) >= min_size
}

# -------------------------------------------------------------------------
# Stability: bootstrap adjusted Rand index, method-agnostic
# -------------------------------------------------------------------------

#' @importFrom stats sd
#' @noRd
.compute_stability <- function(X, k, cluster_fn, n_boot = 50, seed = 123) {
  set.seed(seed)
  base_clusters <- cluster_fn(X, k)
  ari_vec <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    boot_idx <- sample(seq_len(nrow(X)), nrow(X), replace = TRUE)
    boot_clusters <- tryCatch(cluster_fn(X[boot_idx, ], k),
                              error = function(e) NULL)
    if (is.null(boot_clusters)) {
      ari_vec[b] <- NA
      next
    }
    common_idx <- unique(boot_idx)
    ari_vec[b] <- tryCatch(
      mclust::adjustedRandIndex(base_clusters[common_idx],
                                boot_clusters[match(common_idx, boot_idx)]),
      error = function(e) NA
    )
  }
  list(
    mean_ari = mean(ari_vec, na.rm = TRUE),
    sd_ari = stats::sd(ari_vec, na.rm = TRUE),
    base_clusters = base_clusters
  )
}

# -------------------------------------------------------------------------
# Homogeneity: permutation-calibrated, FDR-corrected
# -------------------------------------------------------------------------

#' Total time on one treatment type per patient
#' @importFrom dplyr filter mutate group_by summarise
#' @noRd
.compute_type_duration <- function(segs_prep, treatment_type) {
  segs_prep %>%
    dplyr::filter(type == treatment_type) %>%
    dplyr::mutate(seg_duration = t1 - t0) %>%
    dplyr::group_by(sample) %>%
    dplyr::summarise(duration_years = sum(seg_duration, na.rm = TRUE),
                     .groups = "drop")
}

#' Permutation p-value for duration homogeneity of one cluster and type
#'
#' Compares the coefficient of variation of treatment duration inside the
#' cluster with the same statistic for random draws of equal size from all
#' patients whose dominant type is `treatment_type`.
#' @importFrom stats sd
#' @noRd
.cluster_homogeneity_pvalue <- function(cluster_labels, sample_ids, share_df,
                                        segs_prep, cl, treatment_type,
                                        min_n = 5, n_perm = 200) {
  duration_df <- .compute_type_duration(segs_prep, treatment_type)
  
  full_pool <- tibble::tibble(sample = sample_ids, cluster = cluster_labels) %>%
    dplyr::left_join(
      share_df %>% dplyr::select(sample, dom_type_tx),
      by = "sample"
    ) %>%
    dplyr::filter(dom_type_tx == treatment_type) %>%
    dplyr::left_join(duration_df, by = "sample") %>%
    dplyr::filter(!is.na(duration_years), duration_years > 0)
  
  observed <- full_pool %>% dplyr::filter(cluster == cl)
  n <- nrow(observed)
  
  if (n < min_n || nrow(full_pool) < min_n) {
    return(tibble::tibble(cl = cl, treatment_type = treatment_type, n = n,
                          observed_cv = NA, perm_p = NA,
                          status = "insufficient_n"))
  }
  
  obs_cv <- stats::sd(observed$duration_years) / mean(observed$duration_years)
  set.seed(123)  # same convention as the stability seed
  null_cvs <- replicate(n_perm, {
    draw <- sample(full_pool$duration_years, size = n, replace = FALSE)
    stats::sd(draw) / mean(draw)
  })
  
  tibble::tibble(cl = cl, treatment_type = treatment_type, n = n,
                 observed_cv = obs_cv, perm_p = mean(null_cvs <= obs_cv),
                 status = "ok")
}

#' Share of (cluster, type) tests that are significantly homogeneous
#' @importFrom stats p.adjust
#' @importFrom dplyr filter mutate
#' @noRd
.compute_homogeneity_rate <- function(cluster_labels, sample_ids, share_df,
                                      segs_prep, required_types, min_n = 5,
                                      n_perm = 200, fdr_threshold = 0.10) {
  cluster_levels <- sort(unique(cluster_labels))
  
  results <- tidyr::expand_grid(cl = cluster_levels,
                                treatment_type = required_types) %>%
    purrr::pmap_dfr(function(cl, treatment_type) {
      .cluster_homogeneity_pvalue(cluster_labels, sample_ids, share_df,
                                  segs_prep, cl, treatment_type, min_n,
                                  n_perm)
    }) %>%
    dplyr::filter(status == "ok") %>%
    dplyr::mutate(perm_p_fdr = stats::p.adjust(perm_p, method = "BH"))
  
  n_tested <- nrow(results)
  n_significant <- sum(results$perm_p_fdr < fdr_threshold, na.rm = TRUE)
  
  list(
    n_significant = n_significant,
    n_tested = n_tested,
    rate = ifelse(n_tested > 0, n_significant / n_tested, NA),
    detail = results
  )
}

# -------------------------------------------------------------------------
# Similarity score
# -------------------------------------------------------------------------

#' Average percentile-closeness of patients within the same cluster
#'
#' For every within-cluster pair, the percentile of its distance among all
#' cohort pairs (lower = closer); averaged per cluster, then combined with a
#' size-weighted mean so small clusters do not bias the score.
#' @importFrom dplyr filter summarise pull
#' @importFrom stats weighted.mean
#' @noRd
.compute_method_similarity_score <- function(cluster_labels, sample_ids,
                                             dist_matrix, min_n = 2) {
  cluster_levels <- sort(unique(cluster_labels))
  
  per_cluster <- purrr::map_dfr(cluster_levels, function(cl) {
    members <- sample_ids[cluster_labels == cl]
    n <- length(members)
    if (n < min_n) {
      return(tibble::tibble(cluster = cl, n = n, avg_similarity_pct = NA))
    }
    
    sub_d <- dist_matrix[members, members]
    all_pairs_dist <- dist_matrix[upper.tri(dist_matrix)]
    
    within_pairs <- sub_d[upper.tri(sub_d)]
    pcts <- purrr::map_dbl(within_pairs,
                           function(d) mean(all_pairs_dist >= d) * 100)
    
    tibble::tibble(cluster = cl, n = n, avg_similarity_pct = mean(pcts))
  })
  
  per_cluster %>%
    dplyr::filter(!is.na(avg_similarity_pct)) %>%
    dplyr::summarise(method_score = stats::weighted.mean(avg_similarity_pct,
                                                         w = n)) %>%
    dplyr::pull(method_score)
}

# =========================================================================

# Clustering and homogeneity helpers for precomputed distance matrices
# (DTW / TWED). Used by select_optimal_clustering(). Internal; not exported.

utils::globalVariables(c(
  "status", "perm_p", "perm_p_fdr", "effect_size", "effect_size_capped", "n"
))

#' Clustering function: PAM on a precomputed distance matrix
#'
#' Returns `function(X, k)`. `X` is used only for its row names; the real input
#' is the captured distance matrix, reduced to the samples present in `X`.
#'
#' `force()` is essential: without it, lazy evaluation lets several closures
#' built in a loop (for example `dtw_pam` and `twed_pam`) silently share the
#' last matrix assigned, so genuinely different matrices give identical
#' clusterings.
#' @param dist_matrix Distance matrix with sample IDs as dimnames.
#' @importFrom stats as.dist
#' @noRd
cluster_from_distance_matrix <- function(dist_matrix) {
  force(dist_matrix)
  function(X, k) {
    ids <- rownames(X)
    sub_d <- dist_matrix[ids, ids, drop = FALSE]
    tryCatch(
      cluster::pam(stats::as.dist(sub_d), k = k, diss = TRUE)$clustering,
      error = function(e) rep(NA_integer_, length(ids))
    )
  }
}

#' Clustering function: Ward hierarchical on a precomputed distance matrix
#'
#' Same idea as [cluster_from_distance_matrix()] but with hierarchical
#' clustering, so the distance measure and the algorithm can be tested
#' independently. `force()` for the same reason as above.
#' @param dist_matrix Distance matrix with sample IDs as dimnames.
#' @param method Linkage passed to [stats::hclust()]. Default `"ward.D2"`.
#' @importFrom stats as.dist hclust cutree
#' @noRd
cluster_hclust_from_distmat <- function(dist_matrix, method = "ward.D2") {
  force(dist_matrix)
  function(X, k) {
    ids <- rownames(X)
    sub_d <- dist_matrix[ids, ids, drop = FALSE]
    tryCatch(
      stats::cutree(stats::hclust(stats::as.dist(sub_d), method = method),
                    k = k),
      error = function(e) rep(NA_integer_, length(ids))
    )
  }
}

#' Bootstrap stability for distance-matrix methods
#'
#' Resamples patient indices, then subsets BOTH rows and columns of the
#' distance matrix by the same index set. Positional indexing handles the
#' duplicate indices that sampling with replacement produces; name-based
#' lookup does not.
#'
#' @param dist_matrix Distance matrix.
#' @param k Number of clusters.
#' @param n_boot Number of bootstrap resamples. Default 50.
#' @param seed Random seed. Default 123.
#' @param cluster_fn The clustering function actually being tested, taking
#'   `(d, k)` with `d` a `dist` object. Defaults to PAM. It must match the
#'   candidate's own algorithm, or the stability of one method would be
#'   reported under another's name.
#' @return List with `mean_ari` and `sd_ari`.
#' @importFrom stats as.dist sd
#' @noRd
compute_stability_distmat <- function(dist_matrix, k, n_boot = 50, seed = 123,
                                      cluster_fn = function(d, k) {
                                        cluster::pam(d, k = k,
                                                     diss = TRUE)$clustering
                                      }) {
  n <- nrow(dist_matrix)
  set.seed(seed)
  base_clusters <- tryCatch(cluster_fn(stats::as.dist(dist_matrix), k),
                            error = function(e) NULL)
  if (is.null(base_clusters)) return(list(mean_ari = NA, sd_ari = NA))
  
  ari_vec <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    boot_idx <- sample(seq_len(n), n, replace = TRUE)
    sub_d <- dist_matrix[boot_idx, boot_idx]  # both dimensions, by position
    boot_clusters <- tryCatch(cluster_fn(stats::as.dist(sub_d), k),
                              error = function(e) NULL)
    if (is.null(boot_clusters)) {
      ari_vec[b] <- NA
      next
    }
    common_idx <- unique(boot_idx)
    ari_vec[b] <- tryCatch(
      mclust::adjustedRandIndex(base_clusters[common_idx],
                                boot_clusters[match(common_idx, boot_idx)]),
      error = function(e) NA
    )
  }
  list(mean_ari = mean(ari_vec, na.rm = TRUE),
       sd_ari = stats::sd(ari_vec, na.rm = TRUE))
}

# -------------------------------------------------------------------------
# Pathway-shape homogeneity
#
# Duration homogeneity asks whether patients in a cluster receive similar TOTAL
# amounts of a treatment; it collapses a timeline to one number. Pathway-shape
# homogeneity asks whether their full SEQUENCES are similar in shape, using a
# precomputed DTW/TWED matrix as the yardstick for ANY method's clusters, so
# k-means clusters are checked for pathway similarity too.
#
# A cluster counts as pathway-homogeneous only if its mean within-cluster
# pairwise distance beats random same-size draws (permutation test), so small
# clusters cannot look tight by chance.
# -------------------------------------------------------------------------

#' Permutation p-value for pathway homogeneity of one cluster
#' @noRd
pathway_homogeneity_pvalue <- function(cluster_labels, sample_ids,
                                       seq_dist_matrix, cl,
                                       min_n = 5, n_perm = 200) {
  members <- sample_ids[cluster_labels == cl]
  n <- length(members)
  
  if (n < min_n) {
    return(tibble::tibble(cl = cl, n = n, observed_avg_dist = NA,
                          perm_p = NA, status = "insufficient_n"))
  }
  
  sub_d <- seq_dist_matrix[members, members]
  observed_avg <- mean(sub_d[upper.tri(sub_d)])
  
  null_avgs <- replicate(n_perm, {
    draw <- sample(sample_ids, size = n, replace = FALSE)
    draw_d <- seq_dist_matrix[draw, draw]
    mean(draw_d[upper.tri(draw_d)])
  })
  
  # low p = observed cluster is tighter than chance more often than not
  perm_p <- mean(null_avgs <= observed_avg)
  
  tibble::tibble(cl = cl, n = n, observed_avg_dist = observed_avg,
                 perm_p = perm_p, status = "ok")
}

#' Share of clusters that are significantly pathway-homogeneous (FDR)
#' @importFrom dplyr filter mutate
#' @importFrom stats p.adjust
#' @noRd
pathway_homogeneity_score <- function(cluster_labels, sample_ids,
                                      seq_dist_matrix, min_n = 5,
                                      n_perm = 200, fdr_threshold = 0.10) {
  cluster_levels <- sort(unique(cluster_labels))
  
  results <- purrr::map_dfr(cluster_levels, function(cl) {
    pathway_homogeneity_pvalue(cluster_labels, sample_ids, seq_dist_matrix,
                               cl, min_n, n_perm)
  }) %>%
    dplyr::filter(status == "ok") %>%
    dplyr::mutate(perm_p_fdr = stats::p.adjust(perm_p, method = "BH"))
  
  n_tested <- nrow(results)
  n_significant <- sum(results$perm_p_fdr < fdr_threshold, na.rm = TRUE)
  
  list(rate = ifelse(n_tested > 0, n_significant / n_tested, NA),
       n_significant = n_significant, n_tested = n_tested, detail = results)
}

# -------------------------------------------------------------------------
# Effect-size version: HOW MUCH tighter than chance, as a continuous ratio
# rather than a significance call. Small, pure clusters can show a large real
# effect yet never reach significance at their size. Use alongside, not
# instead of, pathway_homogeneity_score().
# -------------------------------------------------------------------------

#' Effect size (null mean distance / observed mean distance) for one cluster
#'
#' Values above 1 mean tighter than random; 1 means no different from chance.
#' Infinite when the observed mean distance is exactly 0 (identical sequences).
#' @noRd
pathway_effect_size <- function(cluster_labels, sample_ids, seq_dist_matrix,
                                cl, min_n = 3, n_perm = 100) {
  members <- sample_ids[cluster_labels == cl]
  n <- length(members)
  
  if (n < min_n) {
    return(tibble::tibble(cl = cl, n = n, observed_avg_dist = NA,
                          null_avg_dist = NA, effect_size = NA,
                          status = "insufficient_n"))
  }
  
  sub_d <- seq_dist_matrix[members, members]
  observed_avg <- mean(sub_d[upper.tri(sub_d)])
  
  null_avgs <- replicate(n_perm, {
    draw <- sample(sample_ids, size = n, replace = FALSE)
    draw_d <- seq_dist_matrix[draw, draw]
    mean(draw_d[upper.tri(draw_d)])
  })
  null_avg <- mean(null_avgs)
  
  effect_size <- if (observed_avg > 0) null_avg / observed_avg else Inf
  
  tibble::tibble(cl = cl, n = n, observed_avg_dist = observed_avg,
                 null_avg_dist = null_avg, effect_size = effect_size,
                 status = "ok")
}

#' Summary of pathway effect size across all clusters of one clustering
#'
#' Infinite effect sizes are capped at 10 so a single perfectly tight cluster
#' does not dominate. The weighted mean uses cluster size as weight so one
#' small cluster cannot swamp a summary of the whole solution.
#' @importFrom dplyr filter mutate
#' @importFrom stats weighted.mean
#' @noRd
pathway_effect_size_score <- function(cluster_labels, sample_ids,
                                      seq_dist_matrix, min_n = 3,
                                      n_perm = 100) {
  cluster_levels <- sort(unique(cluster_labels))
  
  results <- purrr::map_dfr(cluster_levels, function(cl) {
    pathway_effect_size(cluster_labels, sample_ids, seq_dist_matrix, cl,
                        min_n, n_perm)
  }) %>%
    dplyr::filter(status == "ok")
  
  results <- results %>%
    dplyr::mutate(effect_size_capped = pmin(effect_size, 10))
  
  weighted_mean_effect <- if (nrow(results) > 0) {
    stats::weighted.mean(results$effect_size_capped, w = results$n,
                         na.rm = TRUE)
  } else {
    NA
  }
  
  list(mean_effect_size = mean(results$effect_size_capped, na.rm = TRUE),
       weighted_mean_effect_size = weighted_mean_effect,
       n_tested = nrow(results), detail = results)
}