# tx_lines.R
# Detect lines of therapy from treatment timelines.
#
# Default rules (line_rule = "hierarchy") follow the ESMO EnLiST framework
# (Saini et al., Ann Oncol 2026;37:608-623) and clinical line-of-therapy
# rules, in this order of precedence:
#   1. Adjuvant, neoadjuvant and consolidation therapy stay in line 1.
#   2. A record flagged "due to progression" makes the next drug block a
#      new line.
#   3. Toxicity, trial, radiation and completed treatment do not start a line.
#   4. A clinician line number (MedLineRegimen) higher than the current line
#      is followed.
#   5. With no flag and no label, a change of drug class starts a new line
#      (fallback = "class"); a same-class switch stays in the line.
#   6. Optional gap rule (max_gap, off by default).
# The earlier gap-based algorithm is kept as line_rule = "gap".
#
# KEY DESIGN: Specimen-anchored record filtering
#   AVATAR captures all medications across a patient's lifetime, including
#   drugs from prior cancers (breast, lymphoma, transplant etc.). These are
#   filtered at the RECORD level (not patient level) by requiring:
#     AgeAtMedStart >= Age.At.Specimen.Collection - specimen_buffer
#   This retains all lung cancer records while dropping prior-cancer
#   contamination, without excluding any patients from the analysis.
#
# Architecture:
#   .map_line_regimen()        -- MedLineRegimen strings to standardised labels
#   .line_label_to_rank()      -- label to numeric rank (Maintenance/Palliative NA)
#   .line_number_to_label()    -- numeric to label (1 "First", 7 "Line 7")
#   .merge_to_blocks()         -- overlapping/concurrent intervals to blocks
#   .assign_lines_from_blocks()-- gap algorithm (line_rule = "gap")
#   .flag_consolidation()      -- mark IO-only lines in stage I-III
#   .tx_class(), .flag_class(), .is_adjuvant()
#                              -- drug class, change-of-treatment flag, adjuvant
#   .annotate_blocks()         -- attach flag, label, hold-in-line-1 to blocks
#   .assign_lines_rules()      -- hierarchy walk over blocks
#   .prep_records()            -- annotation rows to relative-time records
#   .collapse_lines()          -- blocks to lines, with line_reason
#   tx_lines()                 -- exported function

# -- helpers -------------------------------------------------------------------

#' Map MedLineRegimen strings to standardised line labels
#' Converts free-text \code{MedLineRegimen} values from the AVATAR
#' Medication file to canonical line labels. Returns \code{NA_character_}
#' for Unknown, Not Applicable, and Not Reported entries --- these are
#' handled by the gap-based algorithm in \code{.assign_lines_from_blocks()}.
#' @param x Character vector of raw \code{MedLineRegimen} values.
#' @return Character vector. One of \code{"Neoadjuvant"}, \code{"First"},
#'   \code{"Second"}, \code{"Third"}, \code{"Fourth"}, \code{"Fifth"},
#'   \code{"Sixth"}, \code{"Maintenance"}, \code{"Palliative"}, or
#'   \code{NA_character_}. Maintenance and Palliative are modifiers ---
#'   not counted as new lines.
#' @importFrom dplyr case_when
#' @noRd
.map_line_regimen <- function(x) {
  dplyr::case_when(
    grepl("Neoadjuvant", x, ignore.case = TRUE)                          ~ "Neoadjuvant",
    grepl("Adjuvant/First|First Line/Regimen|^First Line$", x,
          ignore.case = TRUE)                                             ~ "First",
    grepl("Second Line/Regimen|^Second Line$", x, ignore.case = TRUE)    ~ "Second",
    grepl("Third Line/Regimen|^Third Line$",   x, ignore.case = TRUE)    ~ "Third",
    grepl("Fourth Line/Regimen|^Fourth Line$", x, ignore.case = TRUE)    ~ "Fourth",
    grepl("Fifth Line/Regimen|^Fifth Line$",   x, ignore.case = TRUE)    ~ "Fifth",
    grepl("Sixth Line/Regimen|^Sixth Line$",   x, ignore.case = TRUE)    ~ "Sixth",
    grepl("Maintenance",                       x, ignore.case = TRUE)    ~ "Maintenance",
    grepl("Palliative",                        x, ignore.case = TRUE)    ~ "Palliative",
    grepl("Unknown|Not Applicable|Not Reported", x, ignore.case = TRUE)  ~ NA_character_,
    TRUE                                                                  ~ NA_character_
  )
}


#' Convert line label to integer rank
#' Maps canonical line labels to integer ranks for chronological ordering.
#' Maintenance and Palliative return \code{NA_integer_} --- they are
#' continuations of an existing line, not new lines.
#' @param label Character vector of canonical line labels (output of
#'   \code{.map_line_regimen()}).
#' @return Integer vector. \code{0} = Neoadjuvant, \code{1} = First ...
#'   \code{6} = Sixth. \code{NA_integer_} for Maintenance, Palliative,
#'   and unrecognised labels.
#' @noRd
.line_label_to_rank <- function(label) {
  ranks <- c(
    Neoadjuvant = 0L,
    First       = 1L, Second = 2L, Third  = 3L,
    Fourth      = 4L, Fifth  = 5L, Sixth  = 6L
  )
  vapply(label, function(l) {
    v <- ranks[l]
    if (is.na(v)) NA_integer_ else as.integer(v)
  }, integer(1L), USE.NAMES = FALSE)
}


#' Convert numeric line number to descriptive label
#' Maps integer line numbers to human-readable labels for display in
#' output tables and plots.
#' @param n Integer vector of line numbers. Must be \code{>= 0}.
#' @return Character vector. \code{0} --- \code{"Neoadjuvant"},
#'   \code{1} --- \code{"First"} ... \code{6} --- \code{"Sixth"},
#'   \code{7+} --- \code{"Line 7"}, \code{"Line 8"}, etc.
#' @noRd
.line_number_to_label <- function(n) {
  named <- c("Neoadjuvant", "First", "Second", "Third", "Fourth", "Fifth", "Sixth")
  ifelse(
    n >= 0L & n <= 6L,
    named[n + 1L],
    paste0("Line ", n)
  )
}


#' Merge overlapping or concurrent treatment intervals into blocks
#' For a single patient, sorts intervals by start time and greedily merges
#' any that overlap or are concurrent. Concurrent treatment types are
#' concatenated with \code{"+"} (e.g. \code{"Chemo+IO"}).
#' @param timeline_pt A data frame for a single patient with columns
#'   \code{start_year}, \code{end_year}, and \code{type}.
#' @return A data frame with columns \code{block_start}, \code{block_end},
#'   and \code{block_types}. Returns a zero-row data frame if
#'   \code{timeline_pt} is empty.
#' @noRd
.merge_to_blocks <- function(timeline_pt) {
  if (nrow(timeline_pt) == 0L) {
    return(data.frame(
      block_start = numeric(0), block_end = numeric(0),
      block_types = character(0), stringsAsFactors = FALSE
    ))
  }
  
  df <- timeline_pt[order(timeline_pt$start_year, timeline_pt$end_year), ]
  
  cur_start <- df$start_year[1L]
  cur_end   <- df$end_year[1L]
  cur_types <- df$type[1L]
  blocks    <- list()
  
  for (i in seq_len(nrow(df))[-1L]) {
    if (df$start_year[i] <= cur_end) {
      cur_end   <- max(cur_end, df$end_year[i])
      cur_types <- unique(c(cur_types, df$type[i]))
    } else {
      blocks[[length(blocks) + 1L]] <- data.frame(
        block_start = cur_start,
        block_end   = cur_end,
        block_types = paste(sort(cur_types), collapse = "+"),
        stringsAsFactors = FALSE
      )
      cur_start <- df$start_year[i]
      cur_end   <- df$end_year[i]
      cur_types <- df$type[i]
    }
  }
  
  blocks[[length(blocks) + 1L]] <- data.frame(
    block_start = cur_start,
    block_end   = cur_end,
    block_types = paste(sort(cur_types), collapse = "+"),
    stringsAsFactors = FALSE
  )
  
  do.call(rbind, blocks)
}


#' Assign line numbers by walking treatment blocks chronologically
#' Walks treatment blocks in chronological order for a single patient and
#' increments the line counter whenever the gap between consecutive blocks
#' exceeds \code{gap_threshold}. Blocks within the same line are
#' consolidated into a single record.
#' @param blocks A data frame --- output of \code{.merge_to_blocks()} for
#'   one patient. Must contain \code{block_start}, \code{block_end}, and
#'   \code{block_types}.
#' @param gap_threshold Numeric. Gap in years above which a new line is
#'   triggered.
#' @return A data frame with columns \code{line_number}, \code{line_start},
#'   \code{line_end}, \code{line_types}, \code{line_duration_months},
#'   \code{line_label}, and \code{line_source} (always \code{"computed"}
#'   at this stage --- may be overridden by annotation coalesce in
#'   \code{tx_lines()}). Returns a zero-row data frame if \code{blocks}
#'   is empty.
#' @noRd
.assign_lines_from_blocks <- function(blocks, gap_threshold) {
  if (nrow(blocks) == 0L) {
    return(data.frame(
      line_number = integer(0), line_start = numeric(0),
      line_end    = numeric(0), line_types = character(0),
      line_duration_months = numeric(0), line_label = character(0),
      line_source = character(0), stringsAsFactors = FALSE
    ))
  }
  
  blocks       <- blocks[order(blocks$block_start), ]
  line_ids     <- integer(nrow(blocks))
  current_line <- 1L
  line_ids[1L] <- current_line
  
  for (i in seq_len(nrow(blocks))[-1L]) {
    gap <- blocks$block_start[i] - blocks$block_end[i - 1L]
    if (gap > gap_threshold) current_line <- current_line + 1L
    line_ids[i] <- current_line
  }
  
  blocks$line_id <- line_ids
  
  out <- do.call(rbind, lapply(unique(line_ids), function(lid) {
    b         <- blocks[blocks$line_id == lid, ]
    all_types <- unique(unlist(strsplit(b$block_types, "\\+")))
    data.frame(
      line_number          = lid,
      line_start           = min(b$block_start),
      line_end             = max(b$block_end),
      line_types           = paste(sort(all_types), collapse = "+"),
      line_duration_months = (max(b$block_end) - min(b$block_start)) * 12,
      line_label           = .line_number_to_label(lid),
      line_source          = "computed",
      stringsAsFactors     = FALSE
    )
  }))
  
  out[order(out$line_number), ]
}


#' Flag possible consolidation lines
#' Marks IO-only lines after line 1 in early-stage patients as
#' \code{"possible_consolidation"}. These may represent durvalumab or
#' adjuvant pembrolizumab rather than a true new therapy line and require
#' PI review before counting. Line 1 is always \code{"confirmed"}.
#' @param lines_pt A data frame of lines for a single patient --- output of
#'   \code{.assign_lines_from_blocks()}.
#' @param continuation_types Character vector. Treatment types that may
#'   represent consolidation (e.g. \code{"IO"}).
#' @param continuation_stages Character vector. Stage values where
#'   consolidation therapy is expected (e.g. \code{c("I","II","III")}).
#' @param stage Character scalar or \code{NA}. Stage value for this
#'   patient.
#' @return The input \code{lines_pt} data frame with a \code{line_flag}
#'   column added. Values: \code{"confirmed"} or
#'   \code{"possible_consolidation"}.
#' @noRd
.flag_consolidation <- function(lines_pt, continuation_types,
                                continuation_stages, stage) {
  lines_pt$line_flag <- "confirmed"
  
  if (!is.null(stage) && !is.na(stage) &&
      stage %in% continuation_stages &&
      nrow(lines_pt) > 1L) {
    
    for (i in seq_len(nrow(lines_pt))) {
      if (lines_pt$line_number[i] == 1L) next
      types_in_line <- trimws(unlist(strsplit(lines_pt$line_types[i], "\\+")))
      if (all(types_in_line %in% continuation_types)) {
        lines_pt$line_flag[i] <- "possible_consolidation"
      }
    }
  }
  
  lines_pt
}


# -- hierarchy helpers ---------------------------------------------------------

#' Drug classes used for line decisions (radiation, ancillary, others have none)
#' @noRd
.tx_class <- function(types) {
  intersect(types, c("Chemo", "IO", "Small_Molecule", "Targeted", "Hormone"))
}

#' Classify the ChangeOfTreatment flag
#' @return "progression", "other" (toxicity, trial, radiation, completed
#'   treatment) or NA.
#' @noRd
.flag_class <- function(x) {
  x <- tolower(trimws(as.character(x)))
  dplyr::case_when(
    x == "yes, due to progression" ~ "progression",
    x %in% c("yes, due to toxicity", "yes, due to clinical trial",
             "yes, due to radiation", "completed treatment") ~ "other",
    TRUE ~ NA_character_
  )
}

#' Is a SystemicSurgerySequence value adjuvant / neoadjuvant / both?
#' @noRd
.is_adjuvant <- function(x) {
  grepl("^Systemic therapy (after|before|both)", as.character(x),
        ignore.case = TRUE)
}

#' Attach flag, label and adjuvant/consolidation information to blocks
#'
#' Records are matched to blocks on relative time. A block takes the flag of
#' records that end in it (progression over other), the lowest label of records
#' that start in it, and stay1 when an adjuvant record starts in it or when it
#' is IO/Small_Molecule-only directly after a Chemo + Radiation block.
#' @noRd
.annotate_blocks <- function(blocks, rec, tol) {
  n <- nrow(blocks)
  blocks$flag        <- rep(NA_character_, n)
  blocks$label_rank  <- rep(NA_integer_, n)
  blocks$stay1       <- rep(FALSE, n)
  blocks$stay_reason <- rep(NA_character_, n)
  if (is.null(rec) || nrow(rec) == 0L) return(blocks)
  for (i in seq_len(n)) {
    b0 <- blocks$block_start[i]
    b1 <- blocks$block_end[i]
    starts_in <- rec$rs >= b0 - tol & rec$rs <= b1 + tol
    ends_in   <- rec$re >= b0 - tol & rec$re <= b1 + tol
    fl <- rec$flag[ends_in]
    blocks$flag[i] <- if (any(fl == "progression", na.rm = TRUE)) {
      "progression"
    } else if (any(fl == "other", na.rm = TRUE)) {
      "other"
    } else {
      NA_character_
    }
    types_i <- strsplit(blocks$block_types[i], "\\+")[[1L]]
    lr <- rec$line_rank[starts_in]
    if (any(!is.na(lr)) && length(.tx_class(types_i)) > 0L)
      blocks$label_rank[i] <- as.integer(min(lr, na.rm = TRUE))
    sys_i   <- setdiff(types_i, "Radiation")
    prev_i  <- if (i > 1L) strsplit(blocks$block_types[i - 1L], "\\+")[[1L]] else character(0)
    adj_i   <- any(rec$adj[starts_in], na.rm = TRUE)
    cons_i  <- i > 1L && length(sys_i) > 0L &&
      all(sys_i %in% c("IO", "Small_Molecule")) &&
      all(c("Chemo", "Radiation") %in% prev_i)
    blocks$stay1[i]       <- adj_i || cons_i
    blocks$stay_reason[i] <- if (adj_i) "adjuvant" else if (cons_i) "consolidation" else NA_character_
  }
  blocks
}

#' Walk annotated blocks and assign a line to each (EnLiST hierarchy)
#'
#' Order of precedence for each block with a drug class:
#' held in line 1 (adjuvant / consolidation) > progression flag on the
#' previous block > clinician label > drug-class change (fallback) >
#' optional gap. Blocks with no drug class (radiation only) stay in the line.
#' @return data.frame with columns line and reason.
#' @noRd
.assign_lines_rules <- function(d, follow_label = TRUE, other_blocks = TRUE,
                                max_gap = Inf, label_over_adjuvant = TRUE,
                                fallback_class = TRUE) {
  n       <- nrow(d)
  cls     <- lapply(strsplit(d$block_types, "\\+"), .tx_class)
  has_cls <- lengths(cls) > 0L
  line    <- integer(n)
  reason  <- character(n)
  line[1L]   <- 1L
  reason[1L] <- "first"
  if (follow_label && !is.na(d$label_rank[1L]) && d$label_rank[1L] > 1L &&
      (!d$stay1[1L] || label_over_adjuvant)) {
    line[1L]   <- d$label_rank[1L]
    reason[1L] <- "label"
  }
  last_cls     <- cls[[1L]]
  last_cls_end <- if (has_cls[1L]) d$block_end[1L] else -Inf
  prev_flag    <- d$flag[1L]
  pending_prog <- identical(d$flag[1L], "progression")
  for (i in seq_len(n)[-1L]) {
    cur <- line[i - 1L]
    if (!has_cls[i]) {
      line[i]   <- cur
      reason[i] <- "same_line"
      if (identical(d$flag[i], "progression")) pending_prog <- TRUE
      next
    }
    has_label <- follow_label && !is.na(d$label_rank[i])
    held <- d$stay1[i] && cur == 1L &&
      !(label_over_adjuvant && has_label && d$label_rank[i] > 1L)
    new <- FALSE
    why <- "same_line"
    prev_ok <- is.na(prev_flag) || (!other_blocks && identical(prev_flag, "other"))
    if (held) {
      why <- "held"
    } else if (pending_prog) {
      new <- TRUE
      why <- "progression"
    } else if (has_label) {
      new <- d$label_rank[i] > cur
      if (new) why <- "label"
    } else if (fallback_class && prev_ok && length(last_cls) > 0L &&
               length(intersect(cls[[i]], last_cls)) == 0L) {
      new <- TRUE
      why <- "class_change"
    } else if (is.finite(max_gap) && d$block_start[i] - last_cls_end > max_gap) {
      new <- TRUE
      why <- "gap"
    }
    line[i]   <- cur + as.integer(new)
    reason[i] <- why
    if (follow_label && !held && has_label && d$label_rank[i] > line[i]) {
      line[i]   <- d$label_rank[i]
      reason[i] <- "label"
    }
    pending_prog <- identical(d$flag[i], "progression")
    prev_flag    <- d$flag[i]
    last_cls     <- cls[[i]]
    last_cls_end <- d$block_end[i]
  }
  data.frame(line = line, reason = reason, stringsAsFactors = FALSE)
}

#' One patient's annotation rows to relative-time records
#'
#' Time zero is t0 when supplied (the start_age of tx_normalize(), the clock
#' tx_intervals() uses for relative time); otherwise the patient's earliest
#' annotated start age.
#' @noRd
.prep_records <- function(a, start_col, stop_col, change_col, surg_col,
                          t0 = NULL) {
  st <- as.numeric(a[[start_col]])
  if (is.null(t0) || is.na(t0)) t0 <- suppressWarnings(min(st, na.rm = TRUE))
  if (!is.finite(t0)) return(NULL)
  na_chr <- rep(NA_character_, length(st))
  en  <- if (!is.null(stop_col) && stop_col %in% names(a))
    as.numeric(a[[stop_col]]) else rep(NA_real_, length(st))
  en  <- ifelse(is.na(en) | en < st, st, en)
  chg <- if (!is.null(change_col) && change_col %in% names(a))
    as.character(a[[change_col]]) else na_chr
  sur <- if (!is.null(surg_col) && surg_col %in% names(a))
    as.character(a[[surg_col]]) else na_chr
  rec <- data.frame(rs = st - t0, re = en - t0,
                    flag = .flag_class(chg),
                    line_rank = a$line_rank_ann,
                    adj = .is_adjuvant(sur),
                    stringsAsFactors = FALSE)
  rec[!is.na(rec$rs), , drop = FALSE]
}

#' Collapse blocks into lines, keeping the reason each line began
#' @noRd
.collapse_lines <- function(blocks, res) {
  blocks$line_id <- res$line
  blocks$reason  <- res$reason
  out <- do.call(rbind, lapply(unique(blocks$line_id), function(lid) {
    b <- blocks[blocks$line_id == lid, , drop = FALSE]
    all_types <- unique(unlist(strsplit(b$block_types, "\\+")))
    data.frame(
      line_number          = lid,
      line_start           = min(b$block_start),
      line_end             = max(b$block_end),
      line_types           = paste(sort(all_types), collapse = "+"),
      line_duration_months = (max(b$block_end) - min(b$block_start)) * 12,
      line_label           = .line_number_to_label(lid),
      line_source          = if (b$reason[1L] == "label") "annotated" else "computed",
      line_reason          = b$reason[1L],
      stringsAsFactors     = FALSE
    )
  }))
  out[order(out$line_number), , drop = FALSE]
}



# -- exported function ---------------------------------------------------------


#' Detect Lines of Therapy from Treatment Timelines
#'
#' Assigns lines of therapy to each patient from a treatment timeline. The
#' default rules (\code{line_rule = "hierarchy"}) follow the ESMO EnLiST
#' framework (Saini et al., Ann Oncol 2026;37:608-623) and clinical
#' line-of-therapy rules, with a drug-class fallback where progression is not
#' recorded.
#' The earlier gap-based algorithm is kept as \code{line_rule = "gap"}.
#' Specimen-anchored record filtering removes prior-cancer drug records before
#' any line detection.
#'
#' @param timeline A data frame, the direct output of \code{\link{tx_intervals}}.
#'   Must contain \code{sample}, \code{start_year}, \code{end_year} and
#'   \code{type}.
#' @param annotations A data frame or \code{NULL}. The AVATAR Medication file.
#'   Must contain the columns named in \code{ann_id_col}, \code{ann_line_col}
#'   and \code{ann_start_col}. Optional columns (\code{ann_stop_col},
#'   \code{ann_change_col}, \code{ann_surgery_col}) add stop ages, reasons for
#'   a change and surgery sequence. \code{NULL} runs algorithm-only mode.
#' @param meta A data frame or \code{NULL}. Patient-level metadata with
#'   \code{sample}. Used for the grouping variable, stage, the
#'   \code{ann_id_col} to \code{sample} crosswalk and specimen age.
#' @param group_var Character or \code{NULL}. Column in \code{meta} for a group
#'   comparison of \code{n_lines} and \code{first_line_duration_months}.
#' @param ann_id_col Character. Patient identifier in \code{annotations}.
#'   Default \code{"AvatarKey"}.
#' @param ann_line_col Character. Clinician line column. Default
#'   \code{"MedLineRegimen"}.
#' @param ann_start_col Character. Treatment start age (years). Default
#'   \code{"AgeAtMedStart"}.
#' @param gap_threshold Numeric, years. Used only when
#'   \code{line_rule = "gap"}: a gap longer than this starts a new line.
#'   Default \code{3/52}.
#' @param continuation_types Character vector. Types that may represent
#'   consolidation; IO-only lines after line 1 in stage I-III are flagged
#'   \code{"possible_consolidation"}. Default \code{"IO"}.
#' @param continuation_stages Character vector. Stages where that flag applies.
#'   Default \code{c("I", "II", "III")}.
#' @param stage_col Character or \code{NULL}. Stage column in \code{meta}.
#' @param exclude_types Character vector or \code{NULL}. Types removed from
#'   \code{timeline} before line detection.
#' @param specimen_age_col Character. Specimen age column in \code{meta}.
#'   Default \code{"Age.At.Specimen.Collection"}.
#' @param specimen_buffer Numeric, years. Records starting earlier than
#'   specimen age minus this are dropped. Default \code{0.25}.
#' @param filter_timeline Logical. Apply specimen filtering to
#'   \code{timeline}. Use \code{FALSE} for relative-time timelines. Annotation
#'   filtering always runs. Default \code{TRUE}.
#' @param line_rule \code{"hierarchy"} (default) uses the EnLiST-based rules;
#'   \code{"gap"} uses the earlier gap algorithm with \code{gap_threshold}.
#' @param follow_label Logical. When a clinician line number is higher than the
#'   current line, use it. Default \code{TRUE}.
#' @param label_over_adjuvant Logical. Let a clinician label above 1 override
#'   the rule that keeps adjuvant, neoadjuvant and consolidation therapy in
#'   line 1. Default \code{TRUE}.
#' @param fallback \code{"class"} (default) starts a new line when the drug
#'   class changes and no progression flag or label is available. This is a
#'   stand-in for missing progression data, not an EnLiST rule. \code{"none"}
#'   starts new lines only from progression flags, labels or \code{max_gap}.
#' @param other_blocks Logical. If \code{TRUE} (default), a block flagged for
#'   toxicity, trial, radiation or completed treatment blocks the class-change
#'   fallback for the next block.
#' @param max_gap Numeric, years. A gap longer than this between drug blocks of
#'   a shared class starts a new line. Default \code{Inf} (off), following
#'   EnLiST, which sets no time threshold. Algorithms for data without
#'   progression records use 28-90 days (about 0.08-0.25 years).
#' @param match_tolerance Numeric, years. Tolerance when matching annotation
#'   records to treatment blocks on relative time. Default \code{4/52}, one
#'   grid cell.
#' @param ann_change_col Character or \code{NULL}. Column with the reason for a
#'   change of treatment. Default \code{"ChangeOfTreatment"}. Ignored if absent.
#' @param ann_surgery_col Character or \code{NULL}. Column with the systemic
#'   therapy and surgery sequence. Default \code{"SystemicSurgerySequence"}.
#'   Ignored if absent.
#' @param ann_stop_col Character or \code{NULL}. Treatment stop age column.
#'   Default \code{"AgeAtMedStop"}. Ignored if absent.
#' @param time_zero A data frame with columns \code{sample} and
#'   \code{start_age}, or \code{NULL}. \code{start_age} is each patient's age
#'   at the first treatment grid point, which is the output of
#'   \code{\link{tx_normalize}}; passing that output directly works. It anchors
#'   annotation records to the relative time scale of \code{timeline}. If
#'   \code{NULL} and \code{filter_timeline = TRUE} (absolute ages), time zero
#'   is 0. If \code{NULL} and \code{filter_timeline = FALSE} (relative
#'   time), each patient's earliest annotated start age is used, which is exact
#'   only if no earlier records were clipped or filtered.
#'
#' @return A named list:
#'   \describe{
#'     \item{lines}{One row per patient and line: \code{sample},
#'       \code{line_number}, \code{line_label}, \code{line_types},
#'       \code{line_start}, \code{line_end}, \code{line_duration_months},
#'       \code{line_source} (\code{"annotated"} or \code{"computed"}),
#'       \code{line_reason} (why the line began: \code{"first"},
#'       \code{"progression"}, \code{"label"}, \code{"class_change"},
#'       \code{"gap"}), \code{line_flag}.}
#'     \item{patient_summary}{One row per patient: \code{n_lines},
#'       \code{max_line}, \code{n_lines_observed} (lines actually seen, not
#'       counting skipped clinician line numbers), \code{first_line_label},
#'       \code{first_line_types}, \code{first_line_duration_months},
#'       \code{n_possible_consolidation}.}
#'     \item{group_comparison}{Test results by \code{group_var}, or
#'       \code{NULL}.}
#'     \item{params}{All settings, for reproducibility.}
#'   }
#'   An empty \code{lines} data frame and a warning are returned when no lines
#'   are detected.
#'
#' @details
#' \strong{Rules (hierarchy).} For each treatment block, in order: adjuvant,
#' neoadjuvant and consolidation therapy stay in line 1; a record flagged "due
#' to progression" makes the next drug block a new line; toxicity, trial,
#' radiation and completed treatment do not start a line; a clinician line
#' number higher than the current line is followed; with no flag and no label a
#' change of drug class starts a new line (\code{fallback = "class"}) and a
#' same-class switch stays in the line; an optional gap rule applies last.
#' Drug classes are Chemo, IO, Small_Molecule, Targeted and Hormone. Radiation
#' alone never starts a line.
#'
#' \strong{Not implemented.} Early-stage and advanced-stage lines are not
#' numbered separately (EnLiST eLoT and aLoT), modified lines are not recorded
#' separately, and an adjuvant block without a clinician label stays in line 1
#' because planned and reactive adjuvant changes cannot be told apart.
#'
#' \strong{Specimen-anchored filtering.} AVATAR records all medications over a
#' patient's life. Records starting earlier than
#' \code{specimen_age - specimen_buffer} are dropped at the record level, which
#' removes prior-cancer drugs without excluding patients.
#'
#' \strong{Time zero.} In hierarchy mode annotation records must be on the same
#' clock as \code{timeline}. With \code{filter_timeline = TRUE} the timeline
#' is in absolute ages and records are used as they are. With
#' \code{filter_timeline = FALSE} the timeline is relative
#' (\code{TimeSinceTreatmentStart}); supply \code{time_zero} (the
#' \code{start_age} of \code{tx_normalize()}) for exact alignment, or the
#' earliest annotated start age is used.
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
#' norm      <- tx_normalize(med_data)
#' intervals <- tx_intervals(norm)
#' res <- tx_lines(timeline = intervals, meta = meta, group_var = 'CAlevel')
#' head(res$patient_summary)
#'
#' @seealso \code{\link{tx_intervals}}, \code{tx_duration},
#'   \code{\link{tx_pooled_analysis}}, \code{\link{dominant_exclusive}}
#'
#' @importFrom dplyr case_when
#' @importFrom stats wilcox.test kruskal.test median quantile
#' @export
tx_lines <- function(
    timeline,
    annotations          = NULL,
    meta                 = NULL,
    group_var            = NULL,
    ann_id_col           = "AvatarKey",
    ann_line_col         = "MedLineRegimen",
    ann_start_col        = "AgeAtMedStart",
    gap_threshold        = 3 / 52,
    continuation_types   = c("IO"),
    continuation_stages  = c("I", "II", "III"),
    stage_col            = NULL,
    exclude_types        = NULL,
    specimen_age_col     = "Age.At.Specimen.Collection",
    specimen_buffer      = 0.25,
    filter_timeline      = TRUE,
    line_rule            = c("hierarchy", "gap"),
    follow_label         = TRUE,
    label_over_adjuvant  = TRUE,
    fallback             = c("class", "none"),
    other_blocks         = TRUE,
    max_gap              = Inf,
    match_tolerance      = 4 / 52,
    ann_change_col       = "ChangeOfTreatment",
    ann_surgery_col      = "SystemicSurgerySequence",
    ann_stop_col         = "AgeAtMedStop",
    time_zero            = NULL
) {
  
  # -- 0. Input validation -----------------------------------------------------
  line_rule <- match.arg(line_rule)
  fallback  <- match.arg(fallback)
  
  if (!is.data.frame(timeline))
    stop("[tx_lines] 'timeline' must be a data.frame (tx_intervals() output).")
  
  required_tl <- c("sample", "start_year", "end_year", "type")
  missing_tl  <- setdiff(required_tl, names(timeline))
  if (length(missing_tl) > 0L)
    stop("[tx_lines] 'timeline' missing columns: ", paste(missing_tl, collapse = ", "))
  
  if (!is.null(annotations)) {
    if (!is.data.frame(annotations))
      stop("[tx_lines] 'annotations' must be a data.frame.")
    for (col in c(ann_id_col, ann_line_col, ann_start_col)) {
      if (!col %in% names(annotations))
        stop("[tx_lines] 'annotations' missing column: ", col)
    }
    if (!is.null(ann_change_col)  && !ann_change_col  %in% names(annotations))
      ann_change_col  <- NULL
    if (!is.null(ann_surgery_col) && !ann_surgery_col %in% names(annotations))
      ann_surgery_col <- NULL
    if (!is.null(ann_stop_col)    && !ann_stop_col    %in% names(annotations))
      ann_stop_col    <- NULL
  }
  
  if (!is.numeric(gap_threshold) || gap_threshold <= 0)
    stop("[tx_lines] 'gap_threshold' must be a positive number (years).")
  
  if (!is.numeric(specimen_buffer) || specimen_buffer < 0)
    stop("[tx_lines] 'specimen_buffer' must be >= 0 (years).")
  
  if (!is.numeric(max_gap) || length(max_gap) != 1L || is.na(max_gap) ||
      max_gap <= 0)
    stop("[tx_lines] 'max_gap' must be a positive number of years (Inf = off).")
  
  if (!is.numeric(match_tolerance) || length(match_tolerance) != 1L ||
      is.na(match_tolerance) || match_tolerance < 0)
    stop("[tx_lines] 'match_tolerance' must be >= 0 (years).")
  
  t0_lut <- NULL
  if (!is.null(time_zero)) {
    if (!is.data.frame(time_zero) ||
        !all(c("sample", "start_age") %in% names(time_zero)))
      stop("[tx_lines] 'time_zero' must be a data.frame with columns ",
           "'sample' and 'start_age' (e.g. the tx_normalize() output).")
    t0_lut <- unique(as.data.frame(time_zero)[, c("sample", "start_age")])
    t0_lut <- t0_lut[!duplicated(t0_lut$sample), , drop = FALSE]
  }
  
  # -- 1. Build crosswalk and specimen ages from meta --------------------------
  crosswalk    <- NULL
  specimen_lut <- NULL   # lookup: sample to specimen age
  
  if (!is.null(meta)) {
    if (!is.data.frame(meta))
      stop("[tx_lines] 'meta' must be a data.frame.")
    
    if (all(c(ann_id_col, "sample") %in% names(meta))) {
      crosswalk <- unique(meta[, c(ann_id_col, "sample"), drop = FALSE])
    }
    
    if (specimen_age_col %in% names(meta)) {
      specimen_lut <- unique(meta[, c("sample", specimen_age_col), drop = FALSE])
    }
  }
  
  # -- 2. Specimen-anchored record filtering: TIMELINE -------------------------
  # Skipped when filter_timeline = FALSE (relative time scale from
  # tx_intervals cannot be compared to absolute specimen age).
  
  n_before <- nrow(timeline)
  
  if (isTRUE(filter_timeline) && !is.null(specimen_lut)) {
    timeline <- merge(timeline, specimen_lut, by = "sample", all.x = TRUE)
    keep <- is.na(timeline[[specimen_age_col]]) |
      timeline$start_year >= (timeline[[specimen_age_col]] - specimen_buffer)
    timeline <- timeline[keep, , drop = FALSE]
    timeline[[specimen_age_col]] <- NULL   # drop helper column
    
    n_dropped <- n_before - nrow(timeline)
    message(sprintf(
      "[tx_lines] Specimen filter (timeline): dropped %d of %d records",
      n_dropped, n_before
    ))
  } else if (isFALSE(filter_timeline)) {
    message(
      "[tx_lines] Timeline filter skipped (filter_timeline = FALSE). ",
      "Annotations filter still applied."
    )
  } else {
    message(
      "[tx_lines] Specimen filter skipped for timeline: ",
      "'", specimen_age_col, "' not found in meta."
    )
  }
  
  # -- 3. Exclude treatment types ----------------------------------------------
  if (!is.null(exclude_types) && length(exclude_types) > 0L) {
    timeline <- timeline[!timeline$type %in% exclude_types, , drop = FALSE]
  }
  
  # -- 4. Specimen-anchored record filtering: ANNOTATIONS ----------------------
  # ann_rec: every annotation record (hierarchy mode).
  # ann_mapped: one labelled record per patient (gap mode).
  
  ann_rec    <- NULL
  ann_mapped <- NULL
  
  if (!is.null(annotations) && !is.null(crosswalk)) {
    
    ann_xwalk <- merge(annotations, crosswalk, by = ann_id_col, all.x = TRUE)
    
    if (!is.null(specimen_lut)) {
      ann_xwalk <- merge(ann_xwalk, specimen_lut, by = "sample", all.x = TRUE)
      
      n_ann_before <- nrow(ann_xwalk)
      keep_ann <- is.na(ann_xwalk[[specimen_age_col]]) |
        ann_xwalk[[ann_start_col]] >= (ann_xwalk[[specimen_age_col]] - specimen_buffer)
      ann_xwalk <- ann_xwalk[keep_ann, , drop = FALSE]
      
      message(sprintf(
        "[tx_lines] Specimen filter (annotations): dropped %d of %d records",
        n_ann_before - nrow(ann_xwalk), n_ann_before
      ))
    }
    
    # Map MedLineRegimen to standardised labels and ranks
    ann_xwalk$line_label_ann <- .map_line_regimen(ann_xwalk[[ann_line_col]])
    ann_xwalk$line_rank_ann  <- .line_label_to_rank(ann_xwalk$line_label_ann)
    
    # Hierarchy mode keeps every record (flags matter even without a label)
    ann_rec <- ann_xwalk[!is.na(ann_xwalk$sample), , drop = FALSE]
    
    if (is.null(time_zero) && !isTRUE(filter_timeline) &&
        line_rule == "hierarchy") {
      message("[tx_lines] 'time_zero' not supplied: time zero is taken as each ",
              "patient's earliest annotated start age. Pass time_zero = ",
              "<tx_normalize() output> to align records exactly.")
    }
    
    # Gap mode: one labelled record per patient to anchor line 1
    ann_lab <- ann_xwalk[
      !is.na(ann_xwalk$line_label_ann) &
        !ann_xwalk$line_label_ann %in% c("Maintenance", "Palliative"), ,
      drop = FALSE
    ]
    if (nrow(ann_lab) > 0L) {
      ann_lab <- ann_lab[order(ann_lab$sample, ann_lab$line_rank_ann,
                               ann_lab[[ann_start_col]]), ]
      ann_mapped <- ann_lab[!duplicated(ann_lab$sample),
                            c("sample", "line_label_ann", "line_rank_ann"),
                            drop = FALSE]
    }
  }
  
  if (!is.null(annotations) && is.null(crosswalk)) {
    warning("[tx_lines] 'annotations' supplied but 'meta' has no '", ann_id_col,
            "' and 'sample' columns to link them; running without annotations.")
  }
  if (!is.null(annotations) && !is.null(crosswalk) && is.null(specimen_lut)) {
    message("[tx_lines] Annotation specimen filter skipped: '",
            specimen_age_col, "' not found in meta.")
  }
  
  # -- 5. Per-patient line detection -------------------------------------------
  samples   <- unique(timeline$sample)
  all_lines <- vector("list", length(samples))
  
  for (si in seq_along(samples)) {
    s     <- samples[si]
    tl_pt <- timeline[timeline$sample == s, , drop = FALSE]
    if (nrow(tl_pt) == 0L) next
    
    # Stage for consolidation flagging
    stage_val <- NA_character_
    if (!is.null(stage_col) && !is.null(meta) && stage_col %in% names(meta)) {
      sv <- meta[meta$sample == s, stage_col, drop = TRUE]
      if (length(sv) > 0L) stage_val <- as.character(sv[1L])
    }
    
    # Merge overlapping intervals into blocks
    blocks <- .merge_to_blocks(tl_pt)
    if (nrow(blocks) == 0L) next
    blocks <- blocks[order(blocks$block_start), , drop = FALSE]
    
    if (line_rule == "gap") {
      
      # Earlier algorithm: gap between blocks, line 1 label from annotation
      lines_pt <- .assign_lines_from_blocks(blocks, gap_threshold)
      if (nrow(lines_pt) == 0L) next
      
      if (!is.null(ann_mapped)) {
        ann_pt <- ann_mapped[ann_mapped$sample == s, , drop = FALSE]
        if (nrow(ann_pt) > 0L) {
          idx <- lines_pt$line_number == 1L
          lines_pt$line_label[idx]  <- ann_pt$line_label_ann[1L]
          lines_pt$line_source[idx] <- "annotated"
        }
      }
      lines_pt$line_reason <- ifelse(lines_pt$line_number == 1L, "first", "gap")
      
    } else {
      
      # EnLiST hierarchy
      rec <- NULL
      if (!is.null(ann_rec)) {
        a <- ann_rec[which(ann_rec$sample == s), , drop = FALSE]
        if (nrow(a) > 0L) {
          t0 <- if (isTRUE(filter_timeline)) 0 else NULL
          if (!is.null(t0_lut)) {
            k <- match(s, t0_lut$sample)
            if (!is.na(k)) t0 <- as.numeric(t0_lut$start_age[k])
          }
          rec <- .prep_records(a, ann_start_col, ann_stop_col,
                               ann_change_col, ann_surgery_col, t0)
        }
      }
      blocks   <- .annotate_blocks(blocks, rec, match_tolerance)
      res      <- .assign_lines_rules(
        blocks,
        follow_label        = follow_label,
        other_blocks        = other_blocks,
        max_gap             = max_gap,
        label_over_adjuvant = label_over_adjuvant,
        fallback_class      = fallback == "class"
      )
      lines_pt <- .collapse_lines(blocks, res)
    }
    
    # Flag possible consolidation
    lines_pt <- .flag_consolidation(
      lines_pt, continuation_types, continuation_stages, stage_val
    )
    
    lines_pt$sample <- s
    all_lines[[si]] <- lines_pt
  }
  
  lines_df <- do.call(rbind, all_lines)
  
  if (is.null(lines_df) || nrow(lines_df) == 0L) {
    warning("[tx_lines] No lines detected. Check timeline and filter settings.")
    return(list(
      lines            = data.frame(),
      patient_summary  = NULL,
      group_comparison = NULL,
      params           = .tx_lines_params(match.call())
    ))
  }
  
  # Reorder columns
  col_order <- c("sample", "line_number", "line_label", "line_types",
                 "line_start", "line_end", "line_duration_months",
                 "line_source", "line_reason", "line_flag")
  lines_df <- lines_df[, intersect(col_order, names(lines_df)), drop = FALSE]
  rownames(lines_df) <- NULL
  
  # -- 6. Patient-level summary ------------------------------------------------
  patient_summary <- do.call(rbind, lapply(unique(lines_df$sample), function(s) {
    pt  <- lines_df[lines_df$sample == s, ]
    ln1 <- pt[pt$line_number == min(pt$line_number), ][1L, ]
    data.frame(
      sample                     = s,
      n_lines                    = max(pt$line_number),
      max_line                   = max(pt$line_number),
      n_lines_observed           = nrow(pt),
      first_line_label           = ln1$line_label,
      first_line_types           = ln1$line_types,
      first_line_duration_months = ln1$line_duration_months,
      n_possible_consolidation   = sum(pt$line_flag == "possible_consolidation",
                                       na.rm = TRUE),
      stringsAsFactors           = FALSE
    )
  }))
  
  rownames(patient_summary) <- NULL
  
  # -- 7. Group comparison -----------------------------------------------------
  group_comparison <- NULL
  
  if (!is.null(group_var) && !is.null(meta) && group_var %in% names(meta)) {
    
    grp_lut <- unique(meta[, c("sample", group_var), drop = FALSE])
    grp_df  <- merge(patient_summary, grp_lut, by = "sample", all.x = TRUE)
    grp_df  <- grp_df[!is.na(grp_df[[group_var]]), ]
    
    groups  <- unique(grp_df[[group_var]])
    
    .run_test <- function(vals_list) {
      vals_list <- lapply(vals_list, function(v) v[!is.na(v)])
      ns <- sapply(vals_list, length)
      if (any(ns < 3L)) return(list(p = NA_real_, note = "skipped (min_n < 3)"))
      if (length(vals_list) == 2L) {
        p <- tryCatch(
          wilcox.test(vals_list[[1L]], vals_list[[2L]], exact = FALSE)$p.value,
          error = function(e) NA_real_
        )
        list(p = p, note = "Wilcoxon")
      } else {
        p <- tryCatch(
          kruskal.test(vals_list)$p.value,
          error = function(e) NA_real_
        )
        list(p = p, note = "Kruskal-Wallis")
      }
    }
    
    metrics <- c("n_lines", "first_line_duration_months")
    
    rows <- lapply(metrics, function(m) {
      vals <- lapply(groups, function(g)
        grp_df[grp_df[[group_var]] == g, m, drop = TRUE])
      tr   <- .run_test(vals)
      do.call(rbind, lapply(seq_along(groups), function(i) {
        v <- vals[[i]][!is.na(vals[[i]])]
        data.frame(
          metric    = m,
          group     = as.character(groups[i]),
          n         = length(v),
          mean      = round(mean(v),   3L),
          median    = round(median(v), 3L),
          q25       = round(quantile(v, 0.25), 3L),
          q75       = round(quantile(v, 0.75), 3L),
          p_value   = round(tr$p, 4L),
          test_note = tr$note,
          stringsAsFactors = FALSE
        )
      }))
    })
    
    group_comparison <- do.call(rbind, rows)
    rownames(group_comparison) <- NULL
  }
  
  # -- 8. Return ---------------------------------------------------------------
  list(
    lines            = lines_df,
    patient_summary  = patient_summary,
    group_comparison = group_comparison,
    params           = list(
      line_rule            = line_rule,
      follow_label         = follow_label,
      label_over_adjuvant  = label_over_adjuvant,
      fallback             = fallback,
      other_blocks         = other_blocks,
      max_gap              = max_gap,
      match_tolerance      = match_tolerance,
      gap_threshold        = gap_threshold,
      specimen_buffer      = specimen_buffer,
      specimen_age_col     = specimen_age_col,
      continuation_types   = continuation_types,
      continuation_stages  = continuation_stages,
      exclude_types        = exclude_types,
      group_var            = group_var,
      ann_id_col           = ann_id_col,
      ann_line_col         = ann_line_col,
      ann_start_col        = ann_start_col,
      ann_stop_col         = ann_stop_col,
      ann_change_col       = ann_change_col,
      ann_surgery_col      = ann_surgery_col,
      time_zero_supplied   = !is.null(time_zero),
      filter_timeline      = filter_timeline
    )
  )
}

# -- internal helper -----------------------------------------------------------

.tx_lines_params <- function(call) {
  # Captures call arguments for params slot when early-return occurs
  list(call = deparse(call))
}