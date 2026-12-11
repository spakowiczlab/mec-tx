# Sequence-aware distances: DTW and TWED.
#
# Unlike the flat-feature methods, these operate on each patient's ORDERED
# treatment timeline, including explicit gaps. A 3-week gap and an 8-month
# gap become different numbers of consecutive "None" tokens, so both distances
# are sensitive to gap length, not just gap presence.

utils::globalVariables(c("window", "col", "type"))

#' Build each patient's ordered treatment sequence, including explicit gaps
#'
#' Converts the weekly time-grid encoding produced by [tx_cluster_surv()]
#' (`treatment_encoded`, with columns such as `Week4_000_Chemo`) into one
#' ordered token sequence per patient. Each time window becomes one token:
#' the treatment type active in that window, or `"None"`. Reusing the existing
#' encoding guarantees the sequences describe exactly the same time windows as
#' the rest of the clustering pipeline.
#'
#' @param treatment_encoded Data frame with a `sample` column and one binary
#'   column per (time window, treatment type), named like
#'   `Week4_000_Chemo` (for example `res$treatment_encoded`).
#' @param sample_ids Character vector of sample IDs to include; the output
#'   follows this order.
#' @return A named list (names are sample IDs). Each element is a list with
#'   `tokens` (character vector, one per window) and `times` (integer window
#'   index starting at 0).
#' @seealso [build_distance_matrix()]
#'
#' @examples
#' # Three patients, three 4-week windows, two treatment types
#' enc <- data.frame(
#'   sample          = c("A", "B", "C"),
#'   Week4_000_Chemo = c(1, 1, 0),
#'   Week4_000_IO    = c(0, 0, 0),
#'   Week4_001_Chemo = c(1, 0, 0),
#'   Week4_001_IO    = c(0, 0, 1),
#'   Week4_002_Chemo = c(0, 0, 0),
#'   Week4_002_IO    = c(0, 1, 1)
#' )
#' seqs <- build_sequences_from_encoded(enc, c("A", "B", "C"))
#' seqs$A$tokens   # "Chemo" "Chemo" "None"
#' seqs$B$tokens   # "Chemo" "None"  "IO"
#'
#' \dontrun{
#' # With real data, use the encoding returned by tx_cluster_surv()
#' seqs <- build_sequences_from_encoded(res_clust$treatment_encoded,
#'                                      rownames(res_clust$X))
#' }
#'
#' @importFrom dplyr filter mutate pull
#' @importFrom tibble tibble
#' @importFrom stringr str_extract str_remove
#' @export
build_sequences_from_encoded <- function(treatment_encoded, sample_ids) {
  df <- treatment_encoded %>% dplyr::filter(sample %in% sample_ids)
  
  feature_cols <- setdiff(names(df), "sample")
  # parse "Week4_000_Chemo" -> window = "Week4_000", type = "Chemo"
  col_info <- tibble::tibble(col = feature_cols) %>%
    dplyr::mutate(
      window = stringr::str_extract(col, "^Week4_\\d+"),
      type   = stringr::str_remove(col, "^Week4_\\d+_")
    )
  windows_ordered <- sort(unique(col_info$window))
  
  purrr::map(sample_ids, function(sid) {
    row <- df %>% dplyr::filter(sample == sid)
    tokens <- purrr::map_chr(windows_ordered, function(w) {
      cols_this_window <- col_info %>%
        dplyr::filter(window == w) %>%
        dplyr::pull(col)
      cols_this_window <- intersect(cols_this_window, names(row))
      if (length(cols_this_window) == 0) return("None")
      active_cols <- cols_this_window[
        which(as.numeric(row[1, cols_this_window]) == 1)
      ]
      if (length(active_cols) == 0) return("None")
      # look up the TYPE, not the raw column name
      col_info %>% dplyr::filter(col == active_cols[1]) %>% dplyr::pull(type)
    })
    list(tokens = tokens, times = seq_along(windows_ordered) - 1)
  }) %>%
    purrr::set_names(sample_ids)
}

# Local cost: categorical mismatch. Treatment types have no natural ordering
# (Chemo is not "between" IO and Radiation), so the cost is 0 if identical and
# 1 if different, which avoids imposing a false ordinal structure.
.local_cost <- function(a, b) as.numeric(a != b)

#' Dynamic time warping distance between two token sequences
#' @param seq_a,seq_b Character vectors of tokens.
#' @return A single number.
#' @noRd
dtw_distance <- function(seq_a, seq_b) {
  n <- length(seq_a)
  m <- length(seq_b)
  D <- matrix(Inf, n + 1, m + 1)
  D[1, 1] <- 0
  for (i in seq_len(n)) {
    for (j in seq_len(m)) {
      cost <- .local_cost(seq_a[i], seq_b[j])
      D[i + 1, j + 1] <- cost + min(D[i, j + 1], D[i + 1, j], D[i, j])
    }
  }
  D[n + 1, m + 1]
}

#' Time warp edit distance (Marteau 2009) between two token sequences
#'
#' Categorical local cost. `nu` weights timing mismatches; `lambda` is the fixed
#' penalty per insertion or deletion.
#' @param seq_a,times_a Tokens and time index of the first sequence.
#' @param seq_b,times_b Tokens and time index of the second sequence.
#' @param nu Time-penalty weight. Default 0.001.
#' @param lambda Edit penalty. Default 1.
#' @return A single number.
#' @noRd
twed_distance <- function(seq_a, times_a, seq_b, times_b,
                          nu = 0.001, lambda = 1) {
  n <- length(seq_a)
  m <- length(seq_b)
  D <- matrix(0, n + 1, m + 1)
  
  del_a_cost <- function(i) {
    prev_val <- if (i > 1) seq_a[i - 1] else seq_a[i]
    prev_t   <- if (i > 1) times_a[i - 1] else times_a[i]
    .local_cost(seq_a[i], prev_val) + nu * abs(times_a[i] - prev_t) + lambda
  }
  del_b_cost <- function(j) {
    prev_val <- if (j > 1) seq_b[j - 1] else seq_b[j]
    prev_t   <- if (j > 1) times_b[j - 1] else times_b[j]
    .local_cost(seq_b[j], prev_val) + nu * abs(times_b[j] - prev_t) + lambda
  }
  
  for (i in seq_len(n)) D[i + 1, 1] <- D[i, 1] + del_a_cost(i)
  for (j in seq_len(m)) D[1, j + 1] <- D[1, j] + del_b_cost(j)
  
  for (i in seq_len(n)) {
    for (j in seq_len(m)) {
      prev_a_val <- if (i > 1) seq_a[i - 1] else seq_a[i]
      prev_a_t   <- if (i > 1) times_a[i - 1] else times_a[i]
      prev_b_val <- if (j > 1) seq_b[j - 1] else seq_b[j]
      prev_b_t   <- if (j > 1) times_b[j - 1] else times_b[j]
      
      match_cost <- .local_cost(seq_a[i], seq_b[j]) +
        .local_cost(prev_a_val, prev_b_val) +
        nu * (abs(times_a[i] - times_b[j]) + abs(prev_a_t - prev_b_t))
      
      D[i + 1, j + 1] <- min(
        D[i, j + 1] + del_a_cost(i),
        D[i + 1, j] + del_b_cost(j),
        D[i, j] + match_cost
      )
    }
  }
  D[n + 1, m + 1]
}

#' Build the full patient-by-patient DTW or TWED distance matrix
#'
#' Computes the pairwise distance between every pair of patients' treatment
#' sequences. This is a one-time step per dataset; TWED in particular can take
#' a long time on a large cohort because it is a pure-R dynamic program over
#' every pair.
#'
#' @param sequences Output of [build_sequences_from_encoded()].
#' @param method `"dtw"` (dynamic time warping) or `"twed"` (time warp edit
#'   distance).
#' @param nu TWED time-penalty weight. Ignored for DTW. Default 0.001.
#' @param lambda TWED edit penalty. Ignored for DTW. Default 1.
#' @return A symmetric numeric matrix with sample IDs as row and column names.
#' @seealso [select_optimal_clustering()], which accepts the matrix through
#'   `distance_based_candidates` and `pathway_dist_matrix`.
#'
#' @examples
#' enc <- data.frame(
#'   sample          = c("A", "B", "C"),
#'   Week4_000_Chemo = c(1, 1, 0),
#'   Week4_000_IO    = c(0, 0, 0),
#'   Week4_001_Chemo = c(1, 0, 0),
#'   Week4_001_IO    = c(0, 0, 1),
#'   Week4_002_Chemo = c(0, 0, 0),
#'   Week4_002_IO    = c(0, 1, 1)
#' )
#' seqs <- build_sequences_from_encoded(enc, c("A", "B", "C"))
#' build_distance_matrix(seqs, method = "dtw")
#' build_distance_matrix(seqs, method = "twed", nu = 0.001, lambda = 1)
#'
#' \dontrun{
#' # Large cohorts: build once per dataset and save, TWED can be slow
#' dtw_dist  <- build_distance_matrix(seqs, method = "dtw")
#' twed_dist <- build_distance_matrix(seqs, method = "twed")
#' }
#' @export
build_distance_matrix <- function(sequences, method = c("dtw", "twed"),
                                  nu = 0.001, lambda = 1) {
  method <- match.arg(method)
  ids <- names(sequences)
  n <- length(ids)
  if (n < 2) {
    stop("build_distance_matrix(): need at least two sequences.",
         call. = FALSE)
  }
  D <- matrix(0, n, n, dimnames = list(ids, ids))
  
  for (i in seq_len(n - 1)) {
    for (j in (i + 1):n) {
      d <- if (method == "dtw") {
        dtw_distance(sequences[[i]]$tokens, sequences[[j]]$tokens)
      } else {
        twed_distance(sequences[[i]]$tokens, sequences[[i]]$times,
                      sequences[[j]]$tokens, sequences[[j]]$times, nu, lambda)
      }
      D[i, j] <- d
      D[j, i] <- d
    }
  }
  D
}