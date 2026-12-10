utils::globalVariables(c(
  "method", "k", "coverage_ok", "size_ok", "mean_ari", "homogeneity_rate",
  "ari_z", "homog_z", "composite_score", "winning_k", "labels", "similarity_score", "best_ari", "best_homogeneity_rate", "score"
))

#' Select the best clustering algorithm and number of clusters
#'
#' Runs one automated, documented pipeline that answers two questions:
#' which clustering algorithm suits the treatment-exposure data, and which
#' number of clusters (k) is best within that algorithm. No manual inspection
#' of diagnostic plots is needed; every decision follows explicit rules.
#'
#' Candidate algorithms are k-means, Gaussian mixture (GMM), Ward and
#' complete-linkage hierarchical clustering, PAM (k-medoids) and spectral
#' clustering. Sequence-aware candidates (for example DTW or TWED distance
#' paired with PAM or hierarchical clustering) can be added through
#' `distance_based_candidates`.
#'
#' Three criteria are applied in order of priority:
#' \enumerate{
#'   \item **Coverage** (hard constraint). Each type in `required_types` must
#'     dominate at least one cluster. A method and k that fails is
#'     disqualified.
#'   \item **Minimum cluster size** (hard constraint). No cluster may have
#'     fewer than `min_cluster_size` patients. One undersized cluster excludes
#'     the whole (method, k) combination.
#'   \item **Stability and homogeneity** (composite score among the survivors).
#'     Stability is the bootstrap adjusted Rand index. Homogeneity is the
#'     share of (cluster, treatment type) tests whose treatment-duration
#'     coefficient of variation is lower than expected by chance
#'     (permutation test, Benjamini-Hochberg FDR). When `pathway_dist_matrix`
#'     is supplied, pathway-shape homogeneity is averaged in as well.
#' }
#'
#' A method must reach coverage at one or more k to be considered. Among
#' qualifying methods, the one with the highest best-achievable sum of raw
#' ARI and raw homogeneity is selected (raw values are comparable across
#' methods; z-scores are not). Within the selected method, k is chosen by
#' the composite score (z-scored within that method's own eligible k) and
#' checked with a sensitivity analysis across a grid of weights.
#'
#' @param X Numeric matrix or data frame of features, one row per patient
#'   (for example `res$X` from [tx_cluster_surv()]).
#' @param sample_ids Character vector of sample IDs, one per row of `X`.
#' @param share_df Data frame with columns `sample` and `dom_type_tx`
#'   (dominant treatment type per patient).
#' @param segs_prep Data frame of treatment segments with columns `sample`,
#'   `type`, `t0` and `t1`.
#' @param k_range Integer vector of k values to test. Default `3:20`.
#' @param required_types Treatment types that must each dominate a cluster.
#'   Default `c("Chemo", "Radiation", "IO")`.
#' @param Cluster_surv Optional data frame from [tx_cluster_surv()]. When
#'   supplied, k-means is represented by its existing production clustering
#'   (so the winning k-means labels match what is used downstream), while the
#'   bootstrap stability check still re-fits k-means genuinely on each
#'   resample. Without it, k-means is regenerated and a warning is issued.
#'   `X`, `sample_ids` and any distance matrices are aligned automatically to
#'   the patients common to `X` and `Cluster_surv`.
#' @param methods Optional named list of clustering functions, each with
#'   signature `function(X, k)` returning integer labels in row order of `X`.
#'   Default: the built-in candidates.
#' @param stability_methods Optional named list like `methods`, used only for
#'   the bootstrap stability check. Defaults to `methods`.
#' @param attach_all_method_columns Logical. If `TRUE` (requires
#'   `Cluster_surv`), the returned `Cluster_surv_all_methods` is a copy of
#'   `Cluster_surv` with one column per method, holding that method's own
#'   best-scoring k. `Cluster_surv` itself is never modified.
#' @param compute_similarity_scores Logical. If `TRUE`, adds a percentile-based
#'   closeness score for each method's best k, using the right distance for
#'   each method (Euclidean on `X` for flat-feature methods, the supplied
#'   matrix for distance-based candidates).
#' @param distance_based_candidates Optional named list of lists, each with a
#'   `dist_matrix` (a distance matrix with sample IDs as dimnames) and an
#'   `algorithm` (`"pam"` or `"hclust"`), for example
#'   `list(dtw_pam = list(dist_matrix = dtw_dist, algorithm = "pam"))`. Any
#'   distance matrix can be paired with either algorithm, so the choice of
#'   distance measure and of algorithm are tested independently.
#' @param pathway_dist_matrix Optional distance matrix between patients'
#'   treatment pathways. When supplied, pathway homogeneity is computed for
#'   every method and averaged with duration homogeneity.
#' @param min_cluster_size Smallest allowed cluster size. Default 8, the
#'   smallest size that supported a stable, non-degenerate Cox model in the
#'   MEC-TX validation work (a 7-patient group produced complete separation).
#'   Do not assume 8 transfers to a new dataset: run once with a low value
#'   such as 3 to see which methods find structure at all, check where your
#'   own downstream models start to break down, and set the threshold from
#'   that evidence. Methods that win only at a very low value usually do so
#'   by producing at least one cluster too small to use.
#' @param min_n Minimum number of patients needed to test one cluster for
#'   homogeneity. Default 5.
#' @param n_perm_homog Number of permutations for the homogeneity test.
#'   Default 200.
#' @param fdr_threshold FDR cut-off for calling a cluster homogeneous.
#'   Default 0.10.
#' @param ari_boot Number of bootstrap resamples for stability. Default 50.
#' @param verbose Logical. If `TRUE` (default) progress, the full results
#'   table, the method comparison, the composite scores and the sensitivity
#'   analysis are printed. Set to `FALSE` to run silently.
#'
#' @return A list with elements:
#' \describe{
#'   \item{selected_method}{Name of the selected method.}
#'   \item{selected_k}{Selected number of clusters.}
#'   \item{winning_cluster_labels}{Named vector of the winning cluster labels
#'     (names are sample IDs), ready for downstream use. Use these directly
#'     rather than regenerating the clustering.}
#'   \item{summary_statement}{One-line, reportable summary.}
#'   \item{usage_note}{Guidance on using the winning labels.}
#'   \item{all_results}{Every method and k with its diagnostics.}
#'   \item{eligible}{Rows that passed both hard constraints, with z-scores
#'     and composite score.}
#'   \item{method_summary}{Best raw ARI and homogeneity per method.}
#'   \item{sensitivity_table}{Winning k under each weighting.}
#'   \item{win_summary}{Number of weightings won by each k.}
#'   \item{Cluster_surv_all_methods}{`NULL` unless
#'     `attach_all_method_columns = TRUE`.}
#'   \item{similarity_scores}{`NULL` unless
#'     `compute_similarity_scores = TRUE`.}
#' }
#'
#' @examples
#' \dontrun{
#' res_clust <- tx_cluster_surv(
#'   Lung_metadata, timeline_long_norm,
#'   surv_time_col = "diagsurvtime", status_col = "Status",
#'   k_range = 3:20, seed = 42
#' )
#'
#' # Optional: sequence-aware candidates (build once per dataset)
#' sequences <- build_sequences_from_encoded(res_clust$treatment_encoded,
#'                                           rownames(res_clust$X))
#' dtw_dist <- build_distance_matrix(sequences, method = "dtw")
#'
#' result <- select_optimal_clustering(
#'   X = res_clust$X, sample_ids = rownames(res_clust$X),
#'   share_df = share_df, segs_prep = segs_prep,
#'   k_range = 8:15,
#'   Cluster_surv = res_clust$Cluster_surv,
#'   distance_based_candidates = list(
#'     dtw_pam = list(dist_matrix = dtw_dist, algorithm = "pam")
#'   ),
#'   min_cluster_size = 8
#' )
#' result$summary_statement
#' result$winning_cluster_labels
#' }
#'
#' @importFrom dplyr filter mutate group_by ungroup summarise arrange desc
#'   select pull count slice_max
#' @importFrom tibble tibble
#' @importFrom stats setNames dist
#' @export
select_optimal_clustering <- function(X, sample_ids, share_df, segs_prep,
                                      k_range = 3:20,
                                      required_types = c("Chemo", "Radiation", "IO"),
                                      Cluster_surv = NULL,
                                      methods = NULL,
                                      stability_methods = NULL,
                                      attach_all_method_columns = FALSE,
                                      compute_similarity_scores = FALSE,
                                      distance_based_candidates = NULL,
                                      pathway_dist_matrix = NULL,
                                      min_cluster_size = 8,
                                      min_n = 5, n_perm_homog = 200,
                                      fdr_threshold = 0.10,
                                      ari_boot = 50,
                                      verbose = TRUE) {
  
  say <- function(...) if (isTRUE(verbose)) message(...)
  show <- function(x) if (isTRUE(verbose)) print(x)
  
  stopifnot(nrow(X) == length(sample_ids))
  rownames(X) <- sample_ids
  
  # --- Alignment ---------------------------------------------------------
  # X and Cluster_surv come from different stages of tx_cluster_surv() and
  # can differ by a patient or two. Restrict everything to the common set.
  if (!is.null(Cluster_surv)) {
    common_samples <- intersect(sample_ids, Cluster_surv$sample)
    n_dropped <- length(sample_ids) - length(common_samples)
    if (n_dropped > 0) {
      say("select_optimal_clustering(): auto-aligning X and Cluster_surv -- ",
          n_dropped, " patient(s) present in one but not the other were dropped.")
    }
    X <- X[common_samples, , drop = FALSE]
    sample_ids <- common_samples
    Cluster_surv <- Cluster_surv[match(common_samples, Cluster_surv$sample), ]
  }
  
  if (!is.null(distance_based_candidates)) {
    distance_based_candidates <- purrr::map(distance_based_candidates,
                                            function(cand) {
                                              cand$dist_matrix <- cand$dist_matrix[sample_ids, sample_ids]
                                              cand
                                            })
  }
  if (!is.null(pathway_dist_matrix)) {
    pathway_dist_matrix <- pathway_dist_matrix[sample_ids, sample_ids]
  }
  
  # --- Candidate methods -------------------------------------------------
  # With Cluster_surv, k-means is represented by its existing production
  # clustering for labels, coverage and homogeneity. The stability check must
  # use genuine re-fitting: a lookup of fixed labels would return ARI = 1 on
  # every resample, a tautology that unfairly favours k-means.
  if (is.null(methods)) {
    if (!is.null(Cluster_surv)) {
      say("select_optimal_clustering(): Cluster_surv supplied -- using its ",
          "existing clustering for k-means (final labels, coverage, ",
          "homogeneity) and genuine re-fitting for its bootstrap stability. ",
          "Other methods are generated fresh on X.")
      methods <- .default_cluster_methods()
      methods$kmeans <- cluster_from_existing(Cluster_surv)
      stability_methods <- methods
      stability_methods$kmeans <- cluster_kmeans
    } else {
      warning("select_optimal_clustering(): no Cluster_surv supplied -- ",
              "k-means will be freshly generated and may not match an existing ",
              "production clustering from tx_cluster_surv(). Pass Cluster_surv ",
              "to avoid this, or set `methods` manually if intended.",
              call. = FALSE)
      methods <- .default_cluster_methods()
      stability_methods <- methods
    }
  } else if (is.null(stability_methods)) {
    stability_methods <- methods
  }
  
  # --- Distance-based candidates -----------------------------------------
  # Each needs a label-generating function and a MATCHING stability function
  # (an hclust candidate must be stability-tested with hclust, not PAM).
  distance_based_method_names <- character(0)
  distance_stability_fns <- list()
  distance_matrices_by_method <- list()
  
  if (!is.null(distance_based_candidates)) {
    for (mname in names(distance_based_candidates)) {
      cand <- distance_based_candidates[[mname]]
      dm <- cand$dist_matrix
      algo <- if (is.null(cand$algorithm)) "pam" else cand$algorithm
      
      if (algo == "pam") {
        methods[[mname]] <- cluster_from_distance_matrix(dm)
        distance_stability_fns[[mname]] <- function(d, k) {
          cluster::pam(d, k = k, diss = TRUE)$clustering
        }
      } else if (algo == "hclust") {
        methods[[mname]] <- cluster_hclust_from_distmat(dm)
        distance_stability_fns[[mname]] <- function(d, k) {
          stats::cutree(stats::hclust(d, method = "ward.D2"), k = k)
        }
      } else {
        stop("select_optimal_clustering(): unrecognised algorithm '", algo,
             "' for distance-based candidate '", mname,
             "'. Use 'pam' or 'hclust'.", call. = FALSE)
      }
      distance_matrices_by_method[[mname]] <- dm
      distance_based_method_names <- c(distance_based_method_names, mname)
    }
    say("select_optimal_clustering(): added distance-based candidate(s): ",
        paste(distance_based_method_names, collapse = ", "),
        " -- each routed through its own matching stability check.")
  }
  
  # --- Run every method x k ----------------------------------------------
  # The label vector is stored with each result, so a winning non-k-means
  # clustering is captured here and never regenerated later.
  all_results <- purrr::map_dfr(names(methods), function(mname) {
    say("########## METHOD: ", mname, " ##########")
    cluster_fn <- methods[[mname]]
    stability_fn <- stability_methods[[mname]]
    is_distance_based <- mname %in% distance_based_method_names
    
    purrr::map_dfr(k_range, function(k) {
      # Same seed as inside .compute_stability(), so coverage, size and
      # homogeneity are evaluated on the same clustering as the stability ARI.
      set.seed(123)
      labels <- tryCatch(cluster_fn(X, k), error = function(e) NULL)
      if (is.null(labels) || any(is.na(labels))) {
        return(tibble::tibble(method = mname, k = k, coverage_ok = FALSE,
                              size_ok = FALSE, mean_ari = NA,
                              duration_homog_rate = NA,
                              pathway_homog_rate = NA, homogeneity_rate = NA,
                              n_tested_homog = NA, labels = list(NULL)))
      }
      
      coverage_ok <- .check_coverage(labels, share_df, sample_ids,
                                     required_types)
      size_ok <- .check_min_cluster_size(labels, min_cluster_size)
      
      if (!coverage_ok || !size_ok) {
        return(tibble::tibble(method = mname, k = k, coverage_ok = coverage_ok,
                              size_ok = size_ok, mean_ari = NA,
                              duration_homog_rate = NA,
                              pathway_homog_rate = NA, homogeneity_rate = NA,
                              n_tested_homog = NA, labels = list(NULL)))
      }
      
      # Stability: distance-based methods use the double-indexed bootstrap
      # with their own algorithm; everything else uses the generic path.
      if (is_distance_based) {
        stab <- compute_stability_distmat(
          distance_matrices_by_method[[mname]], k,
          n_boot = ari_boot,
          cluster_fn = distance_stability_fns[[mname]]
        )
      } else {
        stab <- .compute_stability(X, k, stability_fn, n_boot = ari_boot)
      }
      
      # Homogeneity: duration-based is always computed; pathway-shape is
      # computed for EVERY method when pathway_dist_matrix is supplied, so
      # k-means is checked for pathway similarity too. The two rates are
      # averaged into one unified rate.
      duration_homog <- .compute_homogeneity_rate(
        labels, sample_ids, share_df, segs_prep, required_types, min_n,
        n_perm_homog, fdr_threshold
      )
      
      if (!is.null(pathway_dist_matrix)) {
        pathway_homog <- pathway_homogeneity_score(
          labels, sample_ids, pathway_dist_matrix,
          min_n = min_n, n_perm = n_perm_homog, fdr_threshold = fdr_threshold
        )
        combined_rate <- mean(c(duration_homog$rate, pathway_homog$rate),
                              na.rm = TRUE)
      } else {
        pathway_homog <- list(rate = NA)
        combined_rate <- duration_homog$rate
      }
      
      tibble::tibble(method = mname, k = k, coverage_ok = TRUE, size_ok = TRUE,
                     mean_ari = stab$mean_ari,
                     duration_homog_rate = duration_homog$rate,
                     pathway_homog_rate = pathway_homog$rate,
                     homogeneity_rate = combined_rate,
                     n_tested_homog = duration_homog$n_tested,
                     labels = list(labels))
    })
  })
  
  say("=== Full results (all methods x k) ===")
  show(all_results %>%
         dplyr::select(method, k, coverage_ok, size_ok, mean_ari,
                       homogeneity_rate))
  
  # --- Eligible = passed both hard constraints ---------------------------
  eligible <- all_results %>%
    dplyr::filter(coverage_ok, size_ok, !is.na(mean_ari))
  
  if (nrow(eligible) == 0) {
    stop("select_optimal_clustering(): no method/k combination satisfied ",
         "both hard constraints.", call. = FALSE)
  }
  
  # --- Composite score, z-scored within each method's own eligible k -----
  .safe_scale <- function(x) {
    # scale() returns NaN when all values are identical; no information to
    # weight in that case, so return 0.
    if (length(unique(x)) <= 1) return(rep(0, length(x)))
    as.numeric(scale(x))
  }
  
  eligible <- eligible %>%
    dplyr::group_by(method) %>%
    dplyr::mutate(ari_z = .safe_scale(mean_ari),
                  homog_z = .safe_scale(homogeneity_rate),
                  composite_score = 0.5 * ari_z + 0.5 * homog_z) %>%
    dplyr::ungroup()
  
  # --- Method-level comparison on RAW values (comparable across methods) -
  method_summary <- eligible %>%
    dplyr::group_by(method) %>%
    dplyr::summarise(best_ari = max(mean_ari),
                     best_homogeneity_rate = max(homogeneity_rate),
                     n_eligible_k = dplyr::n(), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(best_ari + best_homogeneity_rate))
  
  say("=== Method-level comparison (raw metrics, comparable across methods) ===")
  show(method_summary)
  
  best_method <- method_summary$method[1]
  say(">>> SELECTED METHOD: ", best_method, " <<<")
  
  # --- Within the selected method: pick k by composite score -------------
  method_eligible <- eligible %>%
    dplyr::filter(method == best_method) %>%
    dplyr::arrange(dplyr::desc(composite_score))
  selected_k <- method_eligible$k[1]
  
  say("=== Composite score within ", best_method, " ===")
  show(method_eligible %>%
         dplyr::select(k, mean_ari, homogeneity_rate, composite_score))
  say(">>> SELECTED K: ", selected_k, " <<<")
  
  # --- Sensitivity analysis: does the k choice hold across weightings? ---
  weight_grid <- seq(0, 1, by = 0.1)
  sensitivity_table <- purrr::map_dfr(weight_grid, function(w) {
    tmp <- method_eligible %>%
      dplyr::mutate(score = w * ari_z + (1 - w) * homog_z) %>%
      dplyr::arrange(dplyr::desc(score))
    tibble::tibble(weight_ari = w, weight_homog = 1 - w,
                   winning_k = tmp$k[1])
  })
  win_summary <- sensitivity_table %>% dplyr::count(winning_k, sort = TRUE)
  
  say("=== Sensitivity analysis (", best_method, ") ===")
  show(sensitivity_table)
  say("Win count across all weightings:")
  show(win_summary)
  
  # --- Winning labels: usable immediately, no regeneration ---------------
  winning_labels <- eligible %>%
    dplyr::filter(method == best_method, k == selected_k) %>%
    dplyr::pull(labels)
  winning_labels <- winning_labels[[1]]
  
  usage_note <- if (best_method == "kmeans") {
    sprintf(paste0(
      "Winning method is kmeans. If this was built from an existing ",
      "Cluster_surv, the equivalent, already-validated production column is ",
      "Cluster_surv$Cluster_k%d. result$winning_cluster_labels is provided ",
      "for consistency regardless."),
      selected_k)
  } else {
    sprintf(paste0(
      "Winning method is '%s', which has no equivalent production function ",
      "in mectx (only kmeans is wrapped by tx_cluster_surv()). Use ",
      "result$winning_cluster_labels directly for all downstream analysis ",
      "(twin panels, biomarker tests, etc.). Do not regenerate this ",
      "clustering yourself: %s is not guaranteed to be reproducible ",
      "run-to-run."),
      best_method, best_method)
  }
  
  summary_statement <- sprintf(
    paste0("Selected clustering approach: %s (k = %d). Best raw ARI = %.3f, ",
           "best homogeneity rate = %.3f. Winning k confirmed in %d of %d ",
           "tested stability/homogeneity weightings."),
    best_method, selected_k,
    method_summary %>% dplyr::filter(method == best_method) %>%
      dplyr::pull(best_ari),
    method_summary %>% dplyr::filter(method == best_method) %>%
      dplyr::pull(best_homogeneity_rate),
    win_summary %>% dplyr::filter(winning_k == selected_k) %>% dplyr::pull(n),
    nrow(sensitivity_table)
  )
  say("============================================================")
  say(summary_statement)
  say(usage_note)
  say("============================================================")
  
  # --- Optional: similarity scores ---------------------------------------
  similarity_scores <- NULL
  if (compute_similarity_scores) {
    say("Computing similarity scores (each method judged by its own ",
        "distance measure)...")
    
    # Euclidean distance on X, computed once, shared by all flat-feature
    # methods (they use the same feature space).
    X_dist <- as.matrix(stats::dist(X))
    dimnames(X_dist) <- list(sample_ids, sample_ids)
    
    method_winners_sim <- eligible %>%
      dplyr::group_by(method) %>%
      dplyr::slice_max(composite_score, n = 1, with_ties = FALSE) %>%
      dplyr::ungroup()
    
    similarity_scores <- purrr::map_dfr(seq_len(nrow(method_winners_sim)),
                                        function(i) {
                                          m_name <- method_winners_sim$method[i]
                                          m_labels <- method_winners_sim$labels[[i]]
                                          
                                          dist_ref <- if (m_name %in% names(distance_matrices_by_method)) {
                                            distance_matrices_by_method[[m_name]]
                                          } else {
                                            X_dist
                                          }
                                          
                                          score <- tryCatch(
                                            .compute_method_similarity_score(m_labels, sample_ids, dist_ref),
                                            error = function(e) NA
                                          )
                                          tibble::tibble(method = m_name, similarity_score = score)
                                        }) %>%
      dplyr::arrange(dplyr::desc(similarity_score))
    
    say("Similarity scores computed for ", nrow(similarity_scores),
        " method(s).")
  }
  
  # --- Optional: one column per method in a copy of Cluster_surv ---------
  # Each method's own best row is found by an isolated filter on `eligible`,
  # never by row position in a shared table, so labels cannot be swapped
  # between methods.
  cluster_surv_all_methods <- NULL
  if (attach_all_method_columns) {
    if (is.null(Cluster_surv)) {
      warning("select_optimal_clustering(): attach_all_method_columns = TRUE ",
              "requires Cluster_surv -- skipping; Cluster_surv_all_methods ",
              "will be NULL.", call. = FALSE)
    } else {
      cluster_surv_all_methods <- Cluster_surv
      all_method_names <- unique(eligible$method)
      
      for (m_name in all_method_names) {
        this_method_rows <- eligible[eligible$method == m_name, , drop = FALSE]
        best_row_idx <- which.max(this_method_rows$composite_score)
        m_k <- this_method_rows$k[best_row_idx]
        m_labels <- this_method_rows$labels[[best_row_idx]]
        
        if (length(m_labels) != length(sample_ids)) {
          warning("select_optimal_clustering(): method '", m_name,
                  "' label length mismatch -- skipping its column in ",
                  "Cluster_surv_all_methods.", call. = FALSE)
          next
        }
        
        named_labels <- stats::setNames(as.vector(m_labels), sample_ids)
        col_name <- paste0("Cluster_", m_name, "_", m_k)
        cluster_surv_all_methods[[col_name]] <-
          named_labels[match(cluster_surv_all_methods$sample,
                             names(named_labels))]
        say("attach_all_method_columns: attached ", col_name)
      }
    }
  }
  
  list(
    selected_method = best_method,
    selected_k = selected_k,
    winning_cluster_labels = stats::setNames(winning_labels, sample_ids),
    summary_statement = summary_statement,
    usage_note = usage_note,
    all_results = all_results,
    eligible = eligible,
    method_summary = method_summary,
    sensitivity_table = sensitivity_table,
    win_summary = win_summary,
    Cluster_surv_all_methods = cluster_surv_all_methods,
    similarity_scores = similarity_scores
  )
}