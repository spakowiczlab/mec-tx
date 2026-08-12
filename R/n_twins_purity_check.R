# ============================================================
# MEC-TX analysis: n_twins_purity_check()
# R/n_twins_purity_check.R
# ============================================================

#' Check the Natural Full-Purity Twin Pool Size Before Calling tx_focus_dt()
#'
#' Computes, for a specific cluster and focus treatment type, the number of
#' patients who are dominant on that treatment type within the cluster
#' (\code{n_dominant_in_cluster}), and the subset of those who meet FULL
#' treatment purity --- \code{share == 1.0} --- for that type
#' (\code{n_full_purity}). Designed to be called \emph{before}
#' \code{\link{tx_focus_dt}} so that \code{n_twins} can be set at or below
#' \code{n_full_purity}, avoiding \code{tx_focus_dt}'s automatic purity-
#' threshold relaxation, which pulls in lower-purity, typically
#' shorter-duration patients to fill the requested twin count.
#'
#' @param Cluster_surv A data frame --- the \code{$Cluster_surv} slot from
#'   \code{\link{tx_cluster_surv}}. Must contain \code{sample} and the
#'   column named in \code{kc}.
#' @param share_df A data frame --- the output of \code{\link{treatment_shares}}.
#'   Must contain \code{sample}, \code{dom_type_tx}, and a
#'   \code{share_<focus_type>_tx} column matching \code{focus_type}.
#' @param kc Character string. Name of the cluster assignment column in
#'   \code{Cluster_surv} to use for subsetting (e.g. \code{"Cluster_k8"}).
#' @param cl Integer. Cluster value to restrict the pool to. Must be a
#'   valid level of \code{Cluster_surv[[kc]]}.
#' @param focus_type Character string, length 1. A single canonical MEC-TX
#'   treatment type (\code{"Ancillary"}, \code{"Chemo"}, \code{"Hormone"},
#'   \code{"IO"}, \code{"Small_Molecule"}, \code{"Targeted"},
#'   \code{"Radiation"}, or \code{"Others"}). Multi-type focus (as
#'   supported by \code{tx_focus_dt}'s \code{focus_types} vector) is not
#'   currently supported here --- run once per type and sum manually if
#'   needed.
#'
#' @return A one-row \code{\link[tibble]{tibble}}, invisibly, with columns
#'   \code{kc}, \code{cl}, \code{focus_type}, \code{n_dominant_in_cluster},
#'   and \code{n_full_purity}. A summary is also printed to the console.
#'
#' @details
#' \strong{Why this matters:} \code{tx_focus_dt}'s twin selection ranks
#' candidates by \code{focus_share_tx} (purity) then \code{dur_treated}
#' (duration), and takes the top \code{n_twins}. If \code{n_twins} exceeds
#' the pool of patients meeting the strict \code{min_share_tx} threshold,
#' \code{tx_focus_dt} progressively lowers that threshold in 0.05
#' decrements until enough patients qualify. This is documented behavior,
#' but it means the "extra" patients pulled in are lower-purity and,
#' because purity/duration correlate with prognosis for markers with
#' general (non-treatment-specific) mechanisms, this can introduce a real
#' compositional bias into the resulting twin panel.
#'
#' This function lets you check the natural, undiluted pool size --
#' \code{n_full_purity} -- \emph{before} calling \code{tx_focus_dt}, so
#' \code{n_twins} can be set to avoid triggering threshold relaxation
#' entirely.
#'
#' \strong{Recommended workflow:}
#' \enumerate{
#'   \item Run \code{n_twins_purity_check()} for the cluster/type of interest.
#'   \item Set \code{n_twins <= n_full_purity} in the subsequent
#'     \code{tx_focus_dt()} call.
#'   \item If a larger twin panel is required than \code{n_full_purity}
#'     allows, proceed with awareness that \code{tx_focus_dt} will relax
#'     its purity threshold, and consider checking downstream results for
#'     sensitivity to this dilution (e.g. by comparing twin vs. non-twin
#'     compositional balance on covariates of interest).
#' }
#'
#' @examples
#' set.seed(42)
#' n <- 6
#' spec_ages <- seq(55, 80, by = 5)
#' tx_types <- list(
#'   c('Chemo','IO','Radiation'),
#'   c('Chemo','Targeted','Others'),
#'   c('IO','Radiation','Chemo'),
#'   c('Targeted','Chemo','IO'),
#'   c('Radiation','Others','Chemo'),
#'   c('IO','Targeted','Chemo')
#' )
#' med_data <- do.call(rbind, lapply(seq_len(n), function(i) {
#'   data.frame(
#'     sample                     = paste0('P', i),
#'     Age.At.Specimen.Collection = spec_ages[i],
#'     AgeAtLastContact           = spec_ages[i] + 3,
#'     diagsurvtime               = 3,
#'     Status                     = i %% 2L,
#'     Medication                 = c('DrugA','DrugB','DrugC'),
#'     treatment_group            = tx_types[[i]],
#'     AgeAtMedStart              = spec_ages[i] + c(0.1, 0.5, 1.0),
#'     AgeAtMedStop               = spec_ages[i] + c(0.4, 0.9, 1.3),
#'     AgeAtTreatmentStart.mod    = spec_ages[i] + c(0.1, 0.5, 1.0),
#'     stringsAsFactors           = FALSE
#'   )
#' }))
#' meta <- data.frame(
#'   sample       = paste0('P', seq_len(n)),
#'   diagsurvtime = rep(3, n),
#'   Status       = seq_len(n) %% 2L,
#'   CAlevel      = rep(c('High','Low'), n/2),
#'   stringsAsFactors = FALSE
#' )
#' norm        <- tx_normalize(med_data)
#' intervals   <- tx_intervals(norm)
#' segs        <- prep_segs(intervals)
#' cluster_res <- tx_cluster_surv(meta, norm, k_range = 2,
#'                                umap_neighbors = 5,
#'                                min_feature_variance = 0)
#' share_df    <- treatment_shares(segs)
#'
#' pool_check <- n_twins_purity_check(
#'   Cluster_surv = cluster_res$Cluster_surv,
#'   share_df     = share_df,
#'   kc           = 'Cluster_k2',
#'   cl           = 1,
#'   focus_type   = 'Chemo'
#' )
#' pool_check
#'
#' @seealso \code{\link{tx_focus_dt}}, \code{\link{treatment_shares}},
#'   \code{\link{tx_cluster_surv}}
#'
#' @importFrom dplyr filter left_join select all_of
#' @importFrom tibble tibble
#' @export

n_twins_purity_check <- function(Cluster_surv, share_df, kc, cl, focus_type) {
  
  # ===========================================================================
  # INPUT VALIDATION
  # ===========================================================================
  
  # --- 1. Cluster_surv must be a data frame ---
  if (!is.data.frame(Cluster_surv)) {
    stop(
      "n_twins_purity_check(): 'Cluster_surv' must be a data frame.\n",
      "  --- You passed an object of class: ", paste(class(Cluster_surv), collapse = ", "), ".\n",
      "  --- Pass the '$Cluster_surv' element from tx_cluster_surv() output."
    )
  }
  
  # --- 2. share_df must be a data frame ---
  if (!is.data.frame(share_df)) {
    stop(
      "n_twins_purity_check(): 'share_df' must be a data frame.\n",
      "  --- You passed an object of class: ", paste(class(share_df), collapse = ", "), ".\n",
      "  --- Pass the output of treatment_shares():\n",
      "    n_twins_purity_check(Cluster_surv, treatment_shares(prep_segs(segs)), ...)"
    )
  }
  
  # --- 3. kc column must exist in Cluster_surv ---
  if (!kc %in% names(Cluster_surv)) {
    available_k <- grep("^Cluster_k\\d+$", names(Cluster_surv), value = TRUE)
    stop(
      "n_twins_purity_check(): Cluster column '", kc, "' not found in 'Cluster_surv'.\n",
      "  --- Available cluster columns: ",
      if (length(available_k) > 0) paste(available_k, collapse = ", ") else "none found", "\n",
      "  --- Example: kc = '", if (length(available_k) > 0) available_k[1] else "Cluster_k5", "'"
    )
  }
  
  # --- 4. cl must be a valid cluster level ---
  valid_cls <- unique(Cluster_surv[[kc]])
  if (!cl %in% valid_cls) {
    stop(
      "n_twins_purity_check(): cl = ", cl, " is not a valid cluster for '", kc, "'.\n",
      "  --- Valid cluster values: ", paste(sort(valid_cls), collapse = ", ")
    )
  }
  
  # --- 5. focus_type must be a single valid canonical type ---
  local_valid_types <- c(
    "Ancillary", "Chemo", "Hormone", "IO",
    "Small_Molecule", "Targeted", "Radiation", "Others"
  )
  if (length(focus_type) != 1) {
    stop(
      "n_twins_purity_check(): 'focus_type' must be a single treatment type.\n",
      "  --- You passed ", length(focus_type), " values: ", paste(focus_type, collapse = ", "), "\n",
      "  --- This function checks one type at a time. For multi-type focus,\n",
      "  --- run once per type and combine results manually."
    )
  }
  if (!focus_type %in% local_valid_types) {
    stop(
      "n_twins_purity_check(): '", focus_type, "' is not a recognised treatment type.\n",
      "  --- Valid types: ", paste(local_valid_types, collapse = ", ")
    )
  }
  
  # --- 6. matching share column must exist in share_df ---
  share_col <- paste0("share_", focus_type, "_tx")
  if (!share_col %in% names(share_df)) {
    stop(
      "n_twins_purity_check(): Expected column '", share_col, "' not found in 'share_df'.\n",
      "  --- Columns available: ", paste(names(share_df), collapse = ", "), "\n",
      "  --- Make sure 'share_df' is the output of treatment_shares()."
    )
  }
  if (!"dom_type_tx" %in% names(share_df)) {
    stop(
      "n_twins_purity_check(): 'dom_type_tx' column not found in 'share_df'.\n",
      "  --- Make sure 'share_df' is the output of treatment_shares(), which\n",
      "  --- computes dom_type_tx automatically."
    )
  }
  
  # --- 7. sample overlap between Cluster_surv and share_df ---
  cs_samples <- unique(as.character(Cluster_surv$sample))
  sd_samples <- unique(as.character(share_df$sample))
  overlap    <- intersect(cs_samples, sd_samples)
  if (length(overlap) == 0) {
    stop(
      "n_twins_purity_check(): No sample IDs match between 'Cluster_surv' and 'share_df'.\n",
      "  --- Cluster_surv samples (first 5): ", paste(head(cs_samples, 5), collapse = ", "), "\n",
      "  --- share_df samples (first 5):     ", paste(head(sd_samples, 5), collapse = ", "), "\n",
      "  --- Make sure both come from the same dataset."
    )
  }
  
  # ===========================================================================
  # MAIN FUNCTION BODY
  # ===========================================================================
  
  pool <- Cluster_surv %>%
    dplyr::filter(.data[[kc]] == cl) %>%
    dplyr::left_join(
      share_df %>% dplyr::select(sample, dom_type_tx, dplyr::all_of(share_col)),
      by = "sample"
    ) %>%
    dplyr::filter(dom_type_tx == focus_type)
  
  n_dominant_in_cluster <- nrow(pool)
  n_full_purity <- sum(pool[[share_col]] == 1, na.rm = TRUE)
  
  result <- tibble::tibble(
    kc = kc, cl = cl, focus_type = focus_type,
    n_dominant_in_cluster = n_dominant_in_cluster,
    n_full_purity = n_full_purity
  )
  
  cat(sprintf(
    paste0(
      "n_twins_purity_check(): %s / cluster %s / focus=%s\n",
      "  --- %d patients are %s-dominant in this cluster\n",
      "  --- %d of those meet FULL purity (share == 1.0)\n",
      "  --- Recommend: n_twins <= %d in tx_focus_dt() to avoid threshold-loosening\n"
    ),
    kc, cl, focus_type, n_dominant_in_cluster, focus_type, n_full_purity, n_full_purity
  ))
  
  invisible(result)
}