# ============================================================
# UME_Analysis.R
# Optional, standalone Bayesian global-inconsistency module
# for the user's arm-based multivariate Bayesian NMA.
#
# IMPORTANT DESIGN
# 1) This script does NOT rerun the full primary posterior/MCDA analysis.
# 2) It re-reads META.txt and repeats the same preprocessing used by
#    MVNMA_HedgesG_RankSplitRhat_Corrected.Rmd.
# 3) It runs a DIC-only consistency-model fit at r_main, because the
#    primary report may not contain a valid DIC yet.
# 4) It fits the multivariate UME posterior model independently.
# 5) For a meaningful DIC comparison, both DIC-only fits use a direct
#    observed-arm likelihood obtained by analytically integrating out
#    the latent z layer in the original model:
#       y_obs ~ MVN(mu + delta, V_sampling + diag(1/prec_tight)).
#    This avoids calculating deviance only for y | z, which would be
#    dominated by the artificial high-precision observation layer.
# 6) The three outcomes remain jointly modelled through a K x K
#    between-study covariance matrix and the same within-study r.
# 7) Refined-UME companion models for frail comparisons are retained
#    as separate exploratory components and are not added to the
#    primary consistency-versus-UME DIC comparison.
#
# This is a custom multivariate extension of the published univariate
# refined UME framework. It requires substantive statistical review and
# local R/JAGS execution before being used as a final manuscript result.
# ============================================================

# ----------------------------
# 0. Packages
# ----------------------------
required_pkgs <- c("rjags", "coda", "dplyr", "tibble", "readr",
                   "posterior", "officer")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace,
                                      logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop(
    "请先安装以下R包：", paste(missing_pkgs, collapse = ", "),
    "。其中rjags还要求电脑已安装JAGS软件。",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

# ----------------------------
# 1. USER SETTINGS
#    Keep these settings consistent with the primary Rmd.
# ----------------------------
file_path <- "META.txt"
out_dir   <- "outputs"

out_names <- c("WM", "IC", "CF")
refTrtName_input <- "CON"
r_main <- 0.5

# Hedges' g settings copied from the primary Rmd
use_hedges_small_sample <- TRUE
use_hedges_sd_variance  <- TRUE

# MCMC settings copied from the primary Rmd
adapt  <- 2000
burnin <- 20000
n.iter <- 60000
thin   <- 5
chains <- 3

dic_n_iter <- 10000
dic_thin   <- 5
JAGS_MASTER_SEED <- 2025L

# The primary consistency-model DIC is re-fitted in this script using
# a DIC-only run, so no previously generated primary DIC is required.

# ----------------------------
# 2. Output folders
# ----------------------------
base_dir <- file.path(out_dir, "MVNMA_MCDA_Output")
ume_dir <- file.path(base_dir, "UME_Analysis")
ume_data_dir <- file.path(ume_dir, "Data_Audit")
ume_model_dir <- file.path(ume_dir, "Model_Output")
ume_diag_dir <- file.path(ume_dir, "Convergence_Diagnostics")
ume_table_dir <- file.path(ume_dir, "Tables")
ume_companion_dir <- file.path(ume_dir, "Companion_Multiarm_Models")

for (d in c(ume_dir, ume_data_dir, ume_model_dir, ume_diag_dir,
            ume_table_dir, ume_companion_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

main_report_path <- file.path(base_dir, "MVNMA_MCDA_Report.docx")

cat("\n============================================================\n")
cat("Optional Bayesian UME analysis\n")
cat("============================================================\n")
cat("Input data: ", file_path, "\n", sep = "")
cat("Primary output folder: ", base_dir, "\n", sep = "")
cat("UME output folder: ", ume_dir, "\n", sep = "")
cat("Outcomes: ", paste(out_names, collapse = ", "), "\n", sep = "")
cat("Within-study correlation r: ", r_main, "\n", sep = "")

if (!file.exists(file_path)) {
  stop("找不到原始数据文件：", file_path,
       "。请将file_path改为主分析使用的META.txt路径。", call. = FALSE)
}

# ----------------------------
# 3. Reproduce primary-model data preparation
# ----------------------------
K <- length(out_names)
stopifnot(K == 3L)
out_mean_cols <- paste0("mean_", out_names)
out_sd_cols   <- paste0("sd_", out_names)
out_n_cols    <- paste0("n_", out_names)
expected_cols <- c("study", "treat",
                   as.vector(rbind(out_mean_cols, out_sd_cols, out_n_cols)))

raw <- read.table(
  file_path, header = TRUE, sep = "\t",
  stringsAsFactors = FALSE, check.names = FALSE,
  na.strings = c("", "NA", " ")
)
colnames(raw) <- trimws(colnames(raw))
missing_cols <- setdiff(expected_cols, colnames(raw))
if (length(missing_cols)) {
  stop("原始数据缺少列：", paste(missing_cols, collapse = ", "), call. = FALSE)
}

raw <- raw %>% dplyr::mutate(.row_id = seq_len(dplyr::n()))
raw$treat <- toupper(trimws(as.character(raw$treat)))
raw$study <- trimws(as.character(raw$study))

# Same treatment ordering as the primary Rmd
treat_levels <- unique(raw$treat)
is_T_code <- all(grepl("^T\\d+$", treat_levels))
if (is_T_code) {
  treat_levels <- treat_levels[order(as.integer(sub("^T", "", treat_levels)))]
} else {
  treat_levels <- sort(treat_levels)
}
refTrtName <- toupper(trimws(refTrtName_input))
if (!refTrtName %in% treat_levels) {
  stop("指定的参照干预 ", refTrtName,
       " 不在数据中。实际干预为：", paste(treat_levels, collapse = ", "),
       call. = FALSE)
}
treat_levels <- c(refTrtName, setdiff(treat_levels, refTrtName))
trt_names <- treat_levels
Ntreat <- length(trt_names)
trtmap <- setNames(seq_along(trt_names), trt_names)
refTrtIdx <- unname(trtmap[[refTrtName]])

num_cols <- c(out_mean_cols, out_sd_cols, out_n_cols)
clean_num <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("[\u2212\u2013\u2014]", "-", x)
  x <- gsub("[,，]", "", x)
  x <- gsub("\u00A0", "", x)
  x[x == ""] <- NA_character_
  suppressWarnings(as.numeric(x))
}
raw <- raw %>% dplyr::mutate(dplyr::across(dplyr::all_of(num_cols), clean_num))

sd_matrix <- as.matrix(raw[, out_sd_cols, drop = FALSE])
neg_sd_rows <- which(rowSums(is.finite(sd_matrix) & sd_matrix < 0) > 0)
if (length(neg_sd_rows)) {
  stop("原始数据存在负SD，请先核对。问题研究：",
       paste(unique(raw$study[neg_sd_rows]), collapse = "; "), call. = FALSE)
}

collapse_dup_arms <- function(dat, mean_cols, sd_cols, n_cols) {
  Kloc <- length(mean_cols)
  dat %>%
    dplyr::group_by(study, treat) %>%
    dplyr::group_modify(function(df, key) {
      out <- tibble::tibble(.arm_order = min(df$.row_id, na.rm = TRUE))
      for (k in seq_len(Kloc)) {
        mcol <- mean_cols[k]
        scol <- sd_cols[k]
        ncol <- n_cols[k]
        mv <- df[[mcol]]
        sv <- df[[scol]]
        nv <- df[[ncol]]
        n_sum <- if (all(is.na(nv))) NA_real_ else sum(nv, na.rm = TRUE)
        okm <- which(!is.na(mv) & !is.na(nv) & nv > 0)
        mean_out <- if (!length(okm)) NA_real_ else
          sum(nv[okm] * mv[okm]) / sum(nv[okm])
        oks <- which(!is.na(mv) & !is.na(sv) & !is.na(nv) & nv > 1)
        sd_out <- if (!length(oks)) {
          NA_real_
        } else if (length(oks) == 1L) {
          sv[oks]
        } else {
          Ntot <- sum(nv[oks])
          m_tot <- sum(nv[oks] * mv[oks]) / Ntot
          ss_within <- sum((nv[oks] - 1) * (sv[oks]^2))
          ss_between <- sum(nv[oks] * (mv[oks] - m_tot)^2)
          sqrt((ss_within + ss_between) / (Ntot - 1))
        }
        out[[ncol]] <- n_sum
        out[[mcol]] <- mean_out
        out[[scol]] <- sd_out
      }
      out
    }) %>%
    dplyr::ungroup()
}

raw <- collapse_dup_arms(raw, out_mean_cols, out_sd_cols, out_n_cols)
raw2 <- raw %>%
  dplyr::group_by(study) %>%
  dplyr::arrange(dplyr::desc(treat == refTrtName), .arm_order,
                 .by_group = TRUE) %>%
  dplyr::mutate(.arm_in_study = dplyr::row_number()) %>%
  dplyr::ungroup()

# Exact same Hedges' J correction as the primary Rmd
hedges_J_exact <- function(df_resid) {
  if (!is.finite(df_resid) || df_resid <= 1) return(NA_real_)
  exp(lgamma(df_resid / 2) - 0.5 * log(df_resid / 2) -
        lgamma((df_resid - 1) / 2))
}

raw2 <- raw2 %>%
  dplyr::group_by(study) %>%
  dplyr::group_modify(function(df, key) {
    for (k in seq_len(K)) {
      mcol <- out_mean_cols[k]
      scol <- out_sd_cols[k]
      ncol <- out_n_cols[k]
      sds <- as.numeric(df[[scol]])
      ns  <- as.numeric(df[[ncol]])
      ms  <- as.numeric(df[[mcol]])
      ok <- which(is.finite(ms) & is.finite(sds) & is.finite(ns) &
                    sds >= 0 & ns > 1)
      if (!length(ok)) {
        df[[paste0(".hedges_df_", out_names[k])]] <- NA_real_
        df[[paste0(".hedges_J_", out_names[k])]] <- 1
        next
      }
      df_resid <- sum(ns[ok] - 1)
      sd_pool <- sqrt(sum((ns[ok] - 1) * sds[ok]^2) / df_resid)
      if (!is.finite(sd_pool) || sd_pool <= 0) {
        stop("Invalid pooled SD in study=", key$study,
             ", outcome=", out_names[k], call. = FALSE)
      }
      J <- if (isTRUE(use_hedges_small_sample) && length(ok) >= 2L)
        hedges_J_exact(df_resid) else 1
      if (!is.finite(J) || J <= 0 || J > 1) {
        stop("Invalid Hedges J in study=", key$study,
             ", outcome=", out_names[k], call. = FALSE)
      }
      df[[mcol]] <- (ms / sd_pool) * J
      df[[scol]] <- (sds / sd_pool) * J
      df[[paste0(".hedges_df_", out_names[k])]] <-
        if (length(ok) >= 2L) df_resid else NA_real_
      df[[paste0(".hedges_J_", out_names[k])]] <- J
    }
    df
  }) %>%
  dplyr::ungroup()

hedges_audit_df <- raw2 %>%
  dplyr::select(study, treat, dplyr::starts_with(".hedges_df_"),
                dplyr::starts_with(".hedges_J_"))
readr::write_csv(hedges_audit_df,
                 file.path(ume_data_dir, "Hedges_small_sample_J_audit.csv"))

add_hedges_sampling_variance <- function(var_vec, df, a) {
  if (!isTRUE(use_hedges_small_sample) ||
      !isTRUE(use_hedges_sd_variance) || a <= 1L) return(var_vec)
  for (k in seq_len(K)) {
    mcol <- out_mean_cols[k]
    ncol <- out_n_cols[k]
    dfcol <- paste0(".hedges_df_", out_names[k])
    if (!(dfcol %in% names(df))) next
    df_k <- as.numeric(df[[dfcol]][a])
    ma <- as.numeric(df[[mcol]][a])
    m0 <- as.numeric(df[[mcol]][1L])
    na <- as.numeric(df[[ncol]][a])
    n0 <- as.numeric(df[[ncol]][1L])
    if (all(is.finite(c(df_k, ma, m0, na, n0))) &&
        df_k > 1 && na > 1 && n0 > 1 && is.finite(var_vec[k])) {
      g_a0 <- ma - m0
      var_vec[k] <- var_vec[k] + (g_a0 * g_a0) / (2 * df_k)
    }
  }
  var_vec
}

# Main-model network indexing
studies <- unique(raw2$study)
Nstudy <- length(studies)
arm_counts <- vapply(studies, function(st) as.integer(sum(raw2$study == st)), integer(1))
if (any(arm_counts < 2L)) {
  stop("发现只有一个治疗臂的研究。当前主模型也按比较性研究建模，请先核对：",
       paste(studies[arm_counts < 2L], collapse = ", "), call. = FALSE)
}
maxA <- max(arm_counts)

safe_solve <- function(M) {
  eps <- 1e-8
  for (rep in 1:6) {
    out <- try(solve(M), silent = TRUE)
    if (!inherits(out, "try-error")) return(out)
    M <- M + diag(eps, nrow(M))
    eps <- eps * 10
  }
  stop("无法求逆研究内协方差矩阵。", call. = FALSE)
}

build_observation_arrays <- function(dat, study_ids, treatment_map, r_now) {
  n_study <- length(study_ids)
  n_arm <- vapply(study_ids, function(st) as.integer(sum(dat$study == st)), integer(1))
  max_arm <- max(n_arm)
  y <- array(NA_real_, dim = c(n_study, max_arm, K))
  WPrec <- array(0, dim = c(n_study, max_arm, K, K))
  prec_tight <- array(1e6, dim = c(n_study, max_arm, K))
  treat_mat <- matrix(NA_integer_, nrow = n_study, ncol = max_arm)

  for (i in seq_along(study_ids)) {
    st <- study_ids[i]
    df <- dat[dat$study == st, , drop = FALSE]
    n_arm[i] <- nrow(df)
    for (a in seq_len(n_arm[i])) {
      if (!is.null(treatment_map)) {
        treat_mat[i, a] <- unname(treatment_map[[df$treat[a]]])
      }
      m_vec <- as.numeric(df[a, out_mean_cols])
      sd_vec <- as.numeric(df[a, out_sd_cols])
      n_vec <- as.numeric(df[a, out_n_cols])
      y[i, a, ] <- m_vec
      var_vec <- rep(1e6, K)
      obs_idx <- which(!is.na(m_vec) & !is.na(sd_vec) &
                         !is.na(n_vec) & n_vec > 0)
      if (length(obs_idx)) {
        var_vec[obs_idx] <- (sd_vec[obs_idx]^2) / n_vec[obs_idx]
      }
      var_vec <- add_hedges_sampling_variance(var_vec, df, a)
      WVar <- diag(var_vec)
      if (length(obs_idx) >= 2L) {
        for (p in seq_len(length(obs_idx) - 1L)) {
          for (q in (p + 1L):length(obs_idx)) {
            k1 <- obs_idx[p]
            k2 <- obs_idx[q]
            cov12 <- r_now * sqrt(var_vec[k1] * var_vec[k2])
            WVar[k1, k2] <- cov12
            WVar[k2, k1] <- cov12
          }
        }
      }
      WPrec[i, a, , ] <- safe_solve(WVar)
    }
  }
  list(Nstudy = n_study, na = n_arm, maxA = max_arm,
       y = y, WPrec = WPrec, prec_tight = prec_tight,
       treat = treat_mat)
}

# ----------------------------
# 4. Network comparison coverage and UME parameter indexing
# ----------------------------
pair_key_fun <- function(id1, id2) {
  lo <- min(id1, id2)
  hi <- max(id1, id2)
  paste(lo, hi, sep = "__")
}

all_pair_rows <- list()
baseline_pair_rows <- list()
nonbaseline_multiarm_rows <- list()

for (st in studies) {
  df <- raw2[raw2$study == st, , drop = FALSE]
  ids <- unname(trtmap[df$treat])
  n_arm <- length(ids)
  if (n_arm < 2L) next

  cmb_all <- t(utils::combn(ids, 2))
  for (j in seq_len(nrow(cmb_all))) {
    lo <- min(cmb_all[j, 1], cmb_all[j, 2])
    hi <- max(cmb_all[j, 1], cmb_all[j, 2])
    all_pair_rows[[length(all_pair_rows) + 1L]] <- data.frame(
      study = st, n_arm = n_arm, pair_key = pair_key_fun(lo, hi),
      treat_lo_id = lo, treat_hi_id = hi,
      pair_type = if (n_arm == 2L) "two_arm" else "multiarm",
      stringsAsFactors = FALSE
    )
  }

  base_id <- ids[1]
  for (a in 2:n_arm) {
    lo <- min(base_id, ids[a])
    hi <- max(base_id, ids[a])
    baseline_pair_rows[[length(baseline_pair_rows) + 1L]] <- data.frame(
      study = st, pair_key = pair_key_fun(lo, hi),
      treat_lo_id = lo, treat_hi_id = hi,
      arm_index = a, stringsAsFactors = FALSE
    )
  }

  if (n_arm >= 3L) {
    cmb_nonbase <- if (n_arm >= 4L) t(utils::combn(ids[-1], 2)) else
      matrix(ids[-1], ncol = 2)
    for (j in seq_len(nrow(cmb_nonbase))) {
      lo <- min(cmb_nonbase[j, 1], cmb_nonbase[j, 2])
      hi <- max(cmb_nonbase[j, 1], cmb_nonbase[j, 2])
      nonbaseline_multiarm_rows[[length(nonbaseline_multiarm_rows) + 1L]] <-
        data.frame(study = st, pair_key = pair_key_fun(lo, hi),
                   treat_lo_id = lo, treat_hi_id = hi,
                   stringsAsFactors = FALSE)
    }
  }
}

all_pair_df <- dplyr::bind_rows(all_pair_rows)
baseline_pair_df <- dplyr::bind_rows(baseline_pair_rows)
nonbaseline_multiarm_df <- dplyr::bind_rows(nonbaseline_multiarm_rows)

if (!nrow(baseline_pair_df)) stop("没有可用于UME模型的基线比较。", call. = FALSE)

ume_pair_table <- baseline_pair_df %>%
  dplyr::distinct(pair_key, treat_lo_id, treat_hi_id) %>%
  dplyr::arrange(treat_lo_id, treat_hi_id) %>%
  dplyr::mutate(pair_id = dplyr::row_number(),
                treat_lo = trt_names[treat_lo_id],
                treat_hi = trt_names[treat_hi_id])
Ncomp <- nrow(ume_pair_table)

# Pair coverage audit: distinguishes primary-UME baseline contrasts from
# non-baseline comparisons in multi-arm trials.
coverage_all <- all_pair_df %>%
  dplyr::group_by(pair_key, treat_lo_id, treat_hi_id) %>%
  dplyr::summarise(
    n_studies_total = dplyr::n_distinct(study),
    n_two_arm_studies = dplyr::n_distinct(study[n_arm == 2L]),
    n_multiarm_studies = dplyr::n_distinct(study[n_arm >= 3L]),
    .groups = "drop"
  )
coverage_base <- baseline_pair_df %>%
  dplyr::group_by(pair_key) %>%
  dplyr::summarise(n_primary_UME_studies = dplyr::n_distinct(study),
                   .groups = "drop")
coverage_nonbase <- nonbaseline_multiarm_df %>%
  dplyr::group_by(pair_key) %>%
  dplyr::summarise(n_nonbaseline_multiarm_studies = dplyr::n_distinct(study),
                   .groups = "drop")

pair_coverage <- coverage_all %>%
  dplyr::left_join(coverage_base, by = "pair_key") %>%
  dplyr::left_join(coverage_nonbase, by = "pair_key") %>%
  dplyr::mutate(
    n_primary_UME_studies = dplyr::coalesce(n_primary_UME_studies, 0L),
    n_nonbaseline_multiarm_studies =
      dplyr::coalesce(n_nonbaseline_multiarm_studies, 0L),
    is_frail_comparison = n_nonbaseline_multiarm_studies > 0L &
      n_two_arm_studies == 0L,
    has_primary_UME_parameter = n_primary_UME_studies > 0L,
    primary_UME_parameter_missing = !has_primary_UME_parameter,
    treat_lo = trt_names[treat_lo_id],
    treat_hi = trt_names[treat_hi_id]
  ) %>%
  dplyr::arrange(treat_lo_id, treat_hi_id)

readr::write_csv(pair_coverage,
                 file.path(ume_data_dir, "UME_pairwise_coverage_audit.csv"))
readr::write_csv(ume_pair_table,
                 file.path(ume_data_dir, "UME_primary_pair_parameter_index.csv"))

frail_pairs <- pair_coverage %>%
  dplyr::filter(is_frail_comparison)
readr::write_csv(frail_pairs,
                 file.path(ume_data_dir, "UME_frail_comparisons_Spineli_definition.csv"))

# Pair/outcome direct information audit for primary UME parameters.
pair_outcome_audit <- list()
for (p in seq_len(Ncomp)) {
  pair_studies <- baseline_pair_df %>%
    dplyr::filter(pair_key == ume_pair_table$pair_key[p]) %>%
    dplyr::pull(study) %>% unique()
  for (k in seq_len(K)) {
    n_informative <- 0L
    for (st in pair_studies) {
      df <- raw2[raw2$study == st, , drop = FALSE]
      lo_name <- ume_pair_table$treat_lo[p]
      hi_name <- ume_pair_table$treat_hi[p]
      lo_row <- which(df$treat == lo_name)
      hi_row <- which(df$treat == hi_name)
      if (length(lo_row) == 1L && length(hi_row) == 1L) {
        mcol <- out_mean_cols[k]
        scol <- out_sd_cols[k]
        ncol <- out_n_cols[k]
        ok_lo <- all(is.finite(c(df[[mcol]][lo_row], df[[scol]][lo_row], df[[ncol]][lo_row])))
        ok_hi <- all(is.finite(c(df[[mcol]][hi_row], df[[scol]][hi_row], df[[ncol]][hi_row])))
        if (ok_lo && ok_hi) n_informative <- n_informative + 1L
      }
    }
    pair_outcome_audit[[length(pair_outcome_audit) + 1L]] <- data.frame(
      pair_key = ume_pair_table$pair_key[p],
      treatment_A = ume_pair_table$treat_lo[p],
      treatment_B = ume_pair_table$treat_hi[p],
      outcome = out_names[k],
      n_studies_with_both_arms_observed = n_informative,
      stringsAsFactors = FALSE
    )
  }
}
pair_outcome_audit <- dplyr::bind_rows(pair_outcome_audit)
readr::write_csv(pair_outcome_audit,
                 file.path(ume_data_dir, "UME_pair_by_outcome_information_audit.csv"))

# ----------------------------
# 5. Build primary UME JAGS data
# ----------------------------
obs_arrays <- build_observation_arrays(raw2, studies, trtmap, r_main)
pair_id_mat <- matrix(1L, nrow = Nstudy, ncol = maxA)
pair_sign_mat <- matrix(0, nrow = Nstudy, ncol = maxA)

for (i in seq_along(studies)) {
  df <- raw2[raw2$study == studies[i], , drop = FALSE]
  ids <- unname(trtmap[df$treat])
  for (a in 2:length(ids)) {
    lo <- min(ids[1], ids[a])
    hi <- max(ids[1], ids[a])
    key <- pair_key_fun(lo, hi)
    p <- match(key, ume_pair_table$pair_key)
    if (is.na(p)) stop("UME比较参数索引失败：", key, call. = FALSE)
    pair_id_mat[i, a] <- as.integer(p)
    pair_sign_mat[i, a] <- if (ids[a] == hi) 1 else -1
  }
}

jags_data_ume <- list(
  Nstudy = Nstudy,
  na = obs_arrays$na,
  Ncomp = Ncomp,
  K = K,
  pair_id = pair_id_mat,
  pair_sign = pair_sign_mat,
  y = obs_arrays$y,
  WPrec = obs_arrays$WPrec,
  prec_tight = obs_arrays$prec_tight
)

saveRDS(
  list(data = jags_data_ume, pair_table = ume_pair_table,
       pair_coverage = pair_coverage, pair_outcome_audit = pair_outcome_audit,
       raw2_processed = raw2, settings = list(out_names = out_names,
       r_main = r_main, reference = refTrtName,
       Hedges_J = use_hedges_small_sample,
       Hedges_variance = use_hedges_sd_variance)),
  file.path(ume_data_dir, "UME_prepared_data_and_audit.rds")
)

# ----------------------------
# 6. Primary multivariate UME JAGS model
# ----------------------------
jags_model_ume <- "
model{
  for (k in 1:K){ zero[k] <- 0 }

  # Independent mean effect vector for every comparison represented
  # by a baseline-arm contrast in at least one study.
  for (p in 1:Ncomp){
    for (k in 1:K){
      ume_mean[p,k] ~ dnorm(0, 1.0E-4)
    }
  }

  # Study-specific baseline outcome means
  for (i in 1:Nstudy){
    for (k in 1:K){
      mu[i,k] ~ dnorm(0, 1.0E-4)
    }
  }

  # Shared between-study covariance across WM, IC and CF
  for (k in 1:K){
    for (j in 1:K){
      R[k,j] <- equals(k,j) * 0.1
    }
  }
  Prec ~ dwish(R, K+1)

  for (i in 1:Nstudy){
    for (k in 1:K){
      delta[i,1,k] <- 0
      w[i,1,k] <- 0
      sw[i,1,k] <- 0
    }

    for (a in 2:na[i]){
      scale[i,a] <- 2*(a-1)/a
      u_raw[i,a,1:K] ~ dmnorm(zero[1:K], Prec)

      for (k in 1:K){
        sw[i,a,k] <- sum(w[i,1:(a-1),k])/(a-1)
        basic[i,a,k] <- pair_sign[i,a] * ume_mean[pair_id[i,a],k]
        u[i,a,k] <- u_raw[i,a,k] / sqrt(scale[i,a])
        delta[i,a,k] <- basic[i,a,k] + sw[i,a,k] + u[i,a,k]
        w[i,a,k] <- delta[i,a,k] - basic[i,a,k]
      }
    }

    for (a in 1:na[i]){
      for (k in 1:K){
        mu_y[i,a,k] <- mu[i,k] + delta[i,a,k]
      }
      z[i,a,1:K] ~ dmnorm(mu_y[i,a,1:K], WPrec[i,a,1:K,1:K])
      for (k in 1:K){
        y[i,a,k] ~ dnorm(z[i,a,k], prec_tight[i,a,k])
      }
    }
  }
}
"

# ----------------------------
# 7. Helpers: deterministic JAGS seeds, DIC and diagnostics
# ----------------------------
seed_from_label <- function(label) {
  value <- as.double(JAGS_MASTER_SEED)
  for (byte in as.integer(charToRaw(enc2utf8(label)))) {
    value <- (value * 131 + byte) %% 2147483646
  }
  as.integer(value + 1)
}

make_chain_inits <- function(model_label, n_chains, init_fun) {
  init_list <- vector("list", n_chains)
  seed_rows <- vector("list", n_chains)
  for (ch in seq_len(n_chains)) {
    r_seed <- seed_from_label(paste(model_label, ch, "R_init", sep = "|"))
    j_seed <- seed_from_label(paste(model_label, ch, "JAGS", sep = "|"))
    set.seed(r_seed)
    ini <- init_fun()
    ini$.RNG.name <- "base::Mersenne-Twister"
    ini$.RNG.seed <- j_seed
    init_list[[ch]] <- ini
    seed_rows[[ch]] <- data.frame(
      model = model_label, chain = ch,
      R_initialization_seed = r_seed,
      JAGS_seed = j_seed,
      stringsAsFactors = FALSE
    )
  }
  list(inits = init_list, seeds = dplyr::bind_rows(seed_rows))
}

extract_dic_total <- function(dic_samp) {
  # rjags::dic.samples() returns an object of class "dic" with
  # components $deviance and $penalty. It does NOT return a summary
  # table containing named Dbar/pD/DIC fields. Sum the node-wise
  # contributions, matching print.dic() in rjags.
  sum_dic_component <- function(x) {
    if (is.null(x)) return(NA_real_)
    z <- suppressWarnings(as.numeric(unlist(x, recursive = TRUE,
                                            use.names = FALSE)))
    z <- z[is.finite(z)]
    if (!length(z)) return(NA_real_)
    sum(z)
  }

  if (!inherits(dic_samp, "dic")) {
    stop("dic.samples() did not return an object inheriting from class 'dic'.",
         call. = FALSE)
  }

  Dbar_now <- sum_dic_component(dic_samp$deviance)
  pD_now <- sum_dic_component(dic_samp$penalty)
  DIC_now <- if (is.finite(Dbar_now) && is.finite(pD_now)) {
    Dbar_now + pD_now
  } else {
    NA_real_
  }

  if (!all(is.finite(c(Dbar_now, pD_now, DIC_now)))) {
    stop(
      "无法从rjags::dic.samples对象提取有效Dbar/pD/DIC。请检查保存的dic对象和JAGS输出。",
      call. = FALSE
    )
  }

  tibble::tibble(Dbar = Dbar_now, pD = pD_now, DIC = DIC_now)
}

get_rank_diagnostics <- function(mcmc_draws, parameter_pattern = NULL) {
  draws <- posterior::as_draws_array(mcmc_draws)
  diag <- posterior::summarise_draws(
    draws,
    Rhat_rank_split = posterior::rhat,
    ESS_bulk = posterior::ess_bulk,
    ESS_tail = posterior::ess_tail
  ) %>%
    dplyr::transmute(
      parameter = as.character(variable),
      Rhat_rank_split = as.numeric(Rhat_rank_split),
      ESS_bulk = as.numeric(ESS_bulk),
      ESS_tail = as.numeric(ESS_tail)
    )
  if (!is.null(parameter_pattern)) {
    diag <- diag %>% dplyr::filter(grepl(parameter_pattern, parameter))
  }
  diag
}

# ----------------------------
# 8. Build direct observed-arm likelihood and calculate comparable DICs
# ----------------------------
# The original model uses:
#   z ~ MVN(mu_y, V_sampling)
#   y | z ~ N(z, diag(1 / prec_tight))
# Integrating z out gives:
#   y_obs ~ MVN(mu_y_obs, V_sampling_obs + diag(1 / prec_tight_obs))
# JAGS cannot partially observe a dmnorm vector. Therefore, observed
# outcome subsets are grouped by their missingness pattern, and each
# fully observed subset is modelled with its corresponding marginal
# multivariate-normal likelihood.

build_direct_observation_likelihood <- function(obs_arrays) {
  records_by_pattern <- list()
  audit_rows <- list()

  for (i in seq_len(Nstudy)) {
    for (a in seq_len(obs_arrays$na[i])) {
      y_arm <- as.numeric(obs_arrays$y[i, a, ])
      obs_idx <- which(is.finite(y_arm))
      if (!length(obs_idx)) next

      WPrec_full <- matrix(obs_arrays$WPrec[i, a, , ], nrow = K, ncol = K)
      V_sampling <- solve(WPrec_full)
      tight_prec <- as.numeric(obs_arrays$prec_tight[i, a, ])
      V_total <- V_sampling + diag(1 / tight_prec, nrow = K)
      V_obs <- V_total[obs_idx, obs_idx, drop = FALSE]
      P_obs <- safe_solve(V_obs)
      key <- paste(obs_idx, collapse = "_")

      rec <- list(
        study_idx = as.integer(i),
        arm_idx = as.integer(a),
        y = y_arm[obs_idx],
        WPrec = P_obs,
        outcome_idx = as.integer(obs_idx)
      )
      records_by_pattern[[key]] <- c(records_by_pattern[[key]], list(rec))

      audit_rows[[length(audit_rows) + 1L]] <- data.frame(
        study = studies[i], arm_index = a,
        observed_outcomes = paste(out_names[obs_idx], collapse = "+"),
        n_observed_outcomes = length(obs_idx),
        stringsAsFactors = FALSE
      )
    }
  }

  if (!length(records_by_pattern)) {
    stop("没有任何可用于DIC的已观测结局数据。", call. = FALSE)
  }

  # Sort patterns deterministically by number and identity of outcomes.
  pattern_keys <- names(records_by_pattern)
  pattern_order <- order(vapply(strsplit(pattern_keys, "_", fixed = TRUE), length, integer(1)),
                         pattern_keys)
  pattern_keys <- pattern_keys[pattern_order]

  pattern_data <- list()
  likelihood_lines <- character(0)
  pattern_audit <- list()

  for (pp in seq_along(pattern_keys)) {
    key <- pattern_keys[pp]
    recs <- records_by_pattern[[key]]
    idx <- recs[[1]]$outcome_idx
    m <- length(idx)
    nrec <- length(recs)
    tag <- paste0("pat", pp)

    study_idx <- vapply(recs, `[[`, integer(1), "study_idx")
    arm_idx <- vapply(recs, `[[`, integer(1), "arm_idx")
    y_mat <- matrix(NA_real_, nrow = nrec, ncol = m)
    WPrec_arr <- array(NA_real_, dim = c(nrec, m, m))
    for (q in seq_len(nrec)) {
      y_mat[q, ] <- recs[[q]]$y
      WPrec_arr[q, , ] <- recs[[q]]$WPrec
    }

    pattern_data[[paste0("Nobs_", tag)]] <- as.integer(nrec)
    pattern_data[[paste0("study_", tag)]] <- as.integer(study_idx)
    pattern_data[[paste0("arm_", tag)]] <- as.integer(arm_idx)
    pattern_data[[paste0("y_", tag)]] <- y_mat
    pattern_data[[paste0("WPrec_", tag)]] <- WPrec_arr

    mu_lines <- vapply(seq_len(m), function(j) {
      sprintf(
        "    mu_obs_%s[q,%d] <- mu[study_%s[q],%d] + delta[study_%s[q],arm_%s[q],%d]",
        tag, j, tag, idx[j], tag, tag, idx[j]
      )
    }, character(1))

    if (m == 1L) {
      likelihood_lines <- c(
        likelihood_lines,
        sprintf("  for (q in 1:Nobs_%s) {", tag),
        mu_lines,
        sprintf("    y_%s[q,1] ~ dnorm(mu_obs_%s[q,1], WPrec_%s[q,1,1])", tag, tag, tag),
        "  }"
      )
    } else {
      likelihood_lines <- c(
        likelihood_lines,
        sprintf("  for (q in 1:Nobs_%s) {", tag),
        mu_lines,
        sprintf("    y_%s[q,1:%d] ~ dmnorm(mu_obs_%s[q,1:%d], WPrec_%s[q,1:%d,1:%d])",
                tag, m, tag, m, tag, m, m),
        "  }"
      )
    }

    pattern_audit[[length(pattern_audit) + 1L]] <- data.frame(
      pattern = tag,
      outcomes = paste(out_names[idx], collapse = "+"),
      n_outcomes = m,
      n_arm_observations = nrec,
      stringsAsFactors = FALSE
    )
  }

  list(
    data = pattern_data,
    likelihood_code = paste(likelihood_lines, collapse = "\n"),
    arm_audit = dplyr::bind_rows(audit_rows),
    pattern_audit = dplyr::bind_rows(pattern_audit)
  )
}

direct_obs <- build_direct_observation_likelihood(obs_arrays)
readr::write_csv(direct_obs$arm_audit,
                 file.path(ume_data_dir, "DIC_observed_arm_likelihood_audit.csv"))
readr::write_csv(direct_obs$pattern_audit,
                 file.path(ume_data_dir, "DIC_missingness_pattern_audit.csv"))

build_dic_model_string <- function(model_type, likelihood_code) {
  model_type <- match.arg(model_type, c("consistency", "UME"))
  lines <- c("model{", "  for (k in 1:K){ zero[k] <- 0 }")

  if (model_type == "consistency") {
    lines <- c(lines,
      "  for (t in 1:Ntreat){",
      "    for (k in 1:K){",
      "      d_raw[t,k] ~ dnorm(0, 1.0E-4)",
      "      d[t,k] <- d_raw[t,k] - d_raw[refTrt,k]",
      "    }",
      "  }"
    )
  } else {
    lines <- c(lines,
      "  for (p in 1:Ncomp){",
      "    for (k in 1:K){ ume_mean[p,k] ~ dnorm(0, 1.0E-4) }",
      "  }"
    )
  }

  lines <- c(lines,
    "  for (i in 1:Nstudy){",
    "    for (k in 1:K){ mu[i,k] ~ dnorm(0, 1.0E-4) }",
    "  }",
    "  for (k in 1:K){",
    "    for (j in 1:K){ R[k,j] <- equals(k,j) * 0.1 }",
    "  }",
    "  Prec ~ dwish(R, K+1)",
    "  for (i in 1:Nstudy){",
    "    for (k in 1:K){",
    "      delta[i,1,k] <- 0",
    "      w[i,1,k] <- 0",
    "      sw[i,1,k] <- 0",
    "    }",
    "    for (a in 2:na[i]){",
    "      scale[i,a] <- 2*(a-1)/a",
    "      u_raw[i,a,1:K] ~ dmnorm(zero[1:K], Prec)",
    "      for (k in 1:K){",
    "        sw[i,a,k] <- sum(w[i,1:(a-1),k])/(a-1)"
  )

  if (model_type == "consistency") {
    lines <- c(lines,
      "        basic[i,a,k] <- d[treat[i,a],k] - d[treat[i,1],k]"
    )
  } else {
    lines <- c(lines,
      "        basic[i,a,k] <- pair_sign[i,a] * ume_mean[pair_id[i,a],k]"
    )
  }

  lines <- c(lines,
    "        u[i,a,k] <- u_raw[i,a,k] / sqrt(scale[i,a])",
    "        delta[i,a,k] <- basic[i,a,k] + sw[i,a,k] + u[i,a,k]",
    "        w[i,a,k] <- delta[i,a,k] - basic[i,a,k]",
    "      }",
    "    }",
    "  }",
    likelihood_code,
    "}"
  )
  paste(lines, collapse = "\n")
}

run_dic_only_model <- function(model_type) {
  model_type <- match.arg(model_type, c("consistency", "UME"))
  if (model_type == "consistency") {
    model_data <- c(
      list(Nstudy = Nstudy, na = obs_arrays$na, Ntreat = Ntreat, K = K,
           treat = obs_arrays$treat, refTrt = refTrtIdx),
      direct_obs$data
    )
    init_fun <- function() list(
      d_raw = matrix(rnorm(Ntreat * K, 0, 0.1), nrow = Ntreat, ncol = K),
      mu = matrix(0, nrow = Nstudy, ncol = K),
      Prec = diag(K)
    )
    label <- "Consistency_DIC_only"
    model_type_label <- "Primary multivariate Bayesian consistency model"
  } else {
    model_data <- c(
      list(Nstudy = Nstudy, na = obs_arrays$na, Ncomp = Ncomp, K = K,
           pair_id = pair_id_mat, pair_sign = pair_sign_mat),
      direct_obs$data
    )
    init_fun <- function() list(
      ume_mean = matrix(rnorm(Ncomp * K, 0, 0.1), nrow = Ncomp, ncol = K),
      mu = matrix(0, nrow = Nstudy, ncol = K),
      Prec = diag(K)
    )
    label <- "UME_DIC_only"
    model_type_label <- "Multivariate refined UME (primary component)"
  }

  model_string <- build_dic_model_string(model_type, direct_obs$likelihood_code)
  seed_obj <- make_chain_inits(label, chains, init_fun)
  readr::write_csv(seed_obj$seeds,
                   file.path(ume_data_dir, paste0(label, "_seed_manifest.csv")))

  cat("\nFitting ", model_type_label, " for DIC only...\n", sep = "")
  jm_dic <- rjags::jags.model(
    file = textConnection(model_string),
    data = model_data,
    inits = seed_obj$inits,
    n.chains = chains,
    n.adapt = adapt,
    quiet = FALSE
  )
  cat("Burn-in for ", label, ": ", burnin, " iterations per chain\n", sep = "")
  update(jm_dic, burnin)

  dic_obj <- rjags::dic.samples(
    model = jm_dic,
    n.iter = dic_n_iter,
    thin = dic_thin,
    type = "pD"
  )
  dic_fit <- extract_dic_total(dic_obj) %>%
    dplyr::mutate(model = model_type_label, r_assumed = r_main, .before = 1)

  saveRDS(dic_obj, file.path(ume_model_dir, paste0(label, "_dic_object.rds")))
  saveRDS(model_string, file.path(ume_model_dir, paste0(label, "_model_string.rds")))
  saveRDS(list(data = model_data, inits = seed_obj$inits,
               settings = list(r_main = r_main, adapt = adapt, burnin = burnin,
                               dic_n_iter = dic_n_iter, dic_thin = dic_thin,
                               chains = chains)),
          file.path(ume_model_dir, paste0(label, "_data_inits_settings.rds")))
  writeLines(model_string,
             file.path(ume_model_dir, paste0(label, "_model_string.txt")))
  writeLines(capture.output(print(dic_obj)),
             file.path(ume_model_dir, paste0(label, "_dic_print.txt")))
  readr::write_csv(dic_fit,
                   file.path(ume_table_dir, paste0(label, "_DIC.csv")))

  rm(jm_dic)
  gc(verbose = FALSE)
  dic_fit
}

cat("\nDIC calculation uses the direct observed-arm likelihood (latent z integrated out).\n")
cat("Running the primary consistency-model DIC-only fit at r = ", r_main, "...\n", sep = "")
main_fit <- run_dic_only_model("consistency")
cat("Running the multivariate UME DIC-only fit at r = ", r_main, "...\n", sep = "")
ume_dic <- run_dic_only_model("UME")

input_mtime <- file.info(file_path)$mtime
report_mtime <- if (file.exists(main_report_path)) file.info(main_report_path)$mtime else
  as.POSIXct(NA_real_, origin = "1970-01-01", tz = "UTC")
main_fit$DIC_source <- "Re-fitted consistency model using direct observed-arm likelihood and rjags::dic.samples"
ume_dic$DIC_source <- "Re-fitted UME model using the same direct observed-arm likelihood and rjags::dic.samples"

# ----------------------------
# 9. Run primary multivariate UME model
# ----------------------------
ume_init_fun <- function() {
  list(
    ume_mean = matrix(rnorm(Ncomp * K, 0, 0.1), nrow = Ncomp, ncol = K),
    mu = matrix(0, nrow = Nstudy, ncol = K),
    Prec = diag(K)
  )
}

ume_init <- make_chain_inits("UME_primary_r_main", chains, ume_init_fun)
readr::write_csv(ume_init$seeds,
                 file.path(ume_data_dir, "UME_JAGS_seed_manifest.csv"))
saveRDS(ume_init$inits,
        file.path(ume_data_dir, "UME_primary_initial_values.rds"))

cat("\nRunning primary multivariate UME model...\n")
ume_jm <- rjags::jags.model(
  file = textConnection(jags_model_ume),
  data = jags_data_ume,
  inits = ume_init$inits,
  n.chains = chains,
  n.adapt = adapt
)
cat("UME burn-in: ", burnin, " iterations per chain\n", sep = "")
update(ume_jm, burnin)

ume_mcmc <- rjags::coda.samples(
  model = ume_jm,
  variable.names = c("ume_mean", "Prec"),
  n.iter = n.iter,
  thin = thin
)

# DIC is computed separately with the direct observed-arm likelihood model
# in Section 8. Do not call dic.samples() on the latent-z augmentation model:
# that would monitor y | z rather than the intended observed-arm likelihood.

# MCMC summaries and rank-normalized split-Rhat
ume_diag <- get_rank_diagnostics(ume_mcmc, "^(ume_mean\\[|Prec\\[)")
readr::write_csv(ume_diag,
                 file.path(ume_diag_dir, "UME_Rhat_rank_split_ESS.csv"))

valid_rhat <- ume_diag$Rhat_rank_split[is.finite(ume_diag$Rhat_rank_split)]
valid_bulk <- ume_diag$ESS_bulk[is.finite(ume_diag$ESS_bulk)]
valid_tail <- ume_diag$ESS_tail[is.finite(ume_diag$ESS_tail)]
ume_diag_summary <- tibble::tibble(
  max_Rhat_rank_split = if (length(valid_rhat)) max(valid_rhat) else NA_real_,
  min_ESS_bulk = if (length(valid_bulk)) min(valid_bulk) else NA_real_,
  min_ESS_tail = if (length(valid_tail)) min(valid_tail) else NA_real_,
  parameters_checked = nrow(ume_diag),
  chains = chains, burnin = burnin, iterations_per_chain = n.iter, thin = thin
)
readr::write_csv(ume_diag_summary,
                 file.path(ume_diag_dir, "UME_convergence_summary.csv"))

if (length(valid_rhat) && max(valid_rhat) >= 1.01) {
  warning("UME模型至少有一个秩归一化split-Rhat >= 1.01，请检查轨迹图并考虑延长MCMC。", call. = FALSE)
}

# Extract posterior draws
ume_mat <- do.call(rbind, lapply(ume_mcmc, as.matrix))
iterN_ume <- nrow(ume_mat)
ume_post <- array(NA_real_, dim = c(iterN_ume, Ncomp, K))
for (p in seq_len(Ncomp)) {
  for (k in seq_len(K)) {
    nm <- paste0("ume_mean[", p, ",", k, "]")
    if (!(nm %in% colnames(ume_mat))) {
      stop("UME后验参数缺失：", nm, call. = FALSE)
    }
    ume_post[, p, k] <- ume_mat[, nm]
  }
}

ume_effects <- list()
for (p in seq_len(Ncomp)) {
  for (k in seq_len(K)) {
    n_info <- pair_outcome_audit$n_studies_with_both_arms_observed[
      pair_outcome_audit$pair_key == ume_pair_table$pair_key[p] &
        pair_outcome_audit$outcome == out_names[k]
    ]
    if (!length(n_info) || n_info[1] == 0L) {
      m <- l <- u <- NA_real_
      status <- "No direct study with both arms reporting this outcome"
    } else {
      v <- ume_post[, p, k]
      m <- mean(v, na.rm = TRUE)
      l <- as.numeric(stats::quantile(v, 0.025, na.rm = TRUE))
      u <- as.numeric(stats::quantile(v, 0.975, na.rm = TRUE))
      status <- "Estimated in primary UME component"
    }
    ume_effects[[length(ume_effects) + 1L]] <- tibble::tibble(
      outcome = out_names[k],
      treatment_A = ume_pair_table$treat_lo[p],
      treatment_B = ume_pair_table$treat_hi[p],
      effect_direction = paste0(ume_pair_table$treat_hi[p], " minus ", ume_pair_table$treat_lo[p]),
      mean = m, lower95 = l, upper95 = u,
      n_primary_UME_studies = pair_coverage$n_primary_UME_studies[
        match(ume_pair_table$pair_key[p], pair_coverage$pair_key)
      ],
      n_studies_with_both_arms_observed = if (length(n_info)) n_info[1] else 0L,
      status = status
    )
  }
}
ume_effects_df <- dplyr::bind_rows(ume_effects)
readr::write_csv(ume_effects_df,
                 file.path(ume_table_dir, "UME_primary_pairwise_effects.csv"))

# Extract between-study covariance and heterogeneity from UME posterior
Prec_post <- array(NA_real_, dim = c(iterN_ume, K, K))
for (k in seq_len(K)) {
  for (j in seq_len(K)) {
    nm <- paste0("Prec[", k, ",", j, "]")
    if (!(nm %in% colnames(ume_mat))) stop("缺少Prec参数：", nm, call. = FALSE)
    Prec_post[, k, j] <- ume_mat[, nm]
  }
}
Sigma_post <- array(NA_real_, dim = c(iterN_ume, K, K))
for (it in seq_len(iterN_ume)) Sigma_post[it, , ] <- solve(Prec_post[it, , ])

tau_post <- matrix(NA_real_, nrow = iterN_ume, ncol = K)
for (k in seq_len(K)) tau_post[, k] <- sqrt(Sigma_post[, k, k])
ume_tau <- tibble::tibble(
  outcome = out_names,
  tau_mean = colMeans(tau_post, na.rm = TRUE),
  tau_l95 = apply(tau_post, 2, stats::quantile, probs = 0.025, na.rm = TRUE),
  tau_u95 = apply(tau_post, 2, stats::quantile, probs = 0.975, na.rm = TRUE)
)
readr::write_csv(ume_tau, file.path(ume_table_dir, "UME_between_study_tau.csv"))

# ----------------------------
# 10. Refined-UME companion models for frail comparisons
# ----------------------------
# Spineli's refinement fits a separate consistency NMA in the subset of
# multi-arm trials to recover non-baseline comparisons omitted by the
# primary UME component. Each connected multi-arm subnetwork is fitted
# separately. The companion model has its own between-study covariance.

find_components <- function(nodes, edge_df) {
  nodes <- unique(as.character(nodes))
  if (!length(nodes)) return(list())
  adj <- stats::setNames(vector("list", length(nodes)), nodes)
  if (nrow(edge_df)) {
    for (i in seq_len(nrow(edge_df))) {
      a <- as.character(edge_df$treat_lo[i])
      b <- as.character(edge_df$treat_hi[i])
      adj[[a]] <- unique(c(adj[[a]], b))
      adj[[b]] <- unique(c(adj[[b]], a))
    }
  }
  visited <- stats::setNames(rep(FALSE, length(nodes)), nodes)
  comps <- list()
  for (node in nodes) {
    if (visited[[node]]) next
    queue <- node
    visited[[node]] <- TRUE
    comp <- character(0)
    while (length(queue)) {
      cur <- queue[1]
      queue <- queue[-1]
      comp <- c(comp, cur)
      neigh <- adj[[cur]]
      for (nb in neigh) {
        if (!visited[[nb]]) {
          visited[[nb]] <- TRUE
          queue <- c(queue, nb)
        }
      }
    }
    comps[[length(comps) + 1L]] <- unique(comp)
  }
  comps
}

multiarm_studies <- studies[arm_counts >= 3L]
companion_effects_all <- list()
companion_fit_all <- list()
companion_diag_all <- list()
companion_seed_all <- list()

if (nrow(frail_pairs) > 0L && length(multiarm_studies) > 0L) {
  multiarm_edges <- all_pair_df %>%
    dplyr::filter(n_arm >= 3L) %>%
    dplyr::distinct(treat_lo_id, treat_hi_id) %>%
    dplyr::mutate(treat_lo = trt_names[treat_lo_id],
                  treat_hi = trt_names[treat_hi_id])
  multiarm_nodes <- unique(c(multiarm_edges$treat_lo, multiarm_edges$treat_hi))
  components <- find_components(multiarm_nodes, multiarm_edges)

  for (cc in seq_along(components)) {
    comp_treats <- components[[cc]]
    comp_frail <- frail_pairs %>%
      dplyr::filter(treat_lo %in% comp_treats, treat_hi %in% comp_treats)
    if (!nrow(comp_frail)) next

    comp_studies <- multiarm_studies[vapply(multiarm_studies, function(st) {
      trts_st <- unique(raw2$treat[raw2$study == st])
      all(trts_st %in% comp_treats)
    }, logical(1))]
    if (!length(comp_studies)) next

    comp_treat_names <- trt_names[trt_names %in% comp_treats]
    comp_map <- stats::setNames(seq_along(comp_treat_names), comp_treat_names)
    comp_ref_name <- if (refTrtName %in% comp_treat_names) refTrtName else comp_treat_names[1]
    comp_ref_idx <- unname(comp_map[[comp_ref_name]])
    comp_arrays <- build_observation_arrays(raw2, comp_studies, comp_map, r_main)
    Ncomp_treat <- length(comp_treat_names)
    Nstudy_comp <- length(comp_studies)
    maxA_comp <- comp_arrays$maxA

    jags_data_comp <- list(
      Nstudy = Nstudy_comp,
      na = comp_arrays$na,
      Ntreat = Ncomp_treat,
      K = K,
      treat = comp_arrays$treat,
      y = comp_arrays$y,
      refTrt = comp_ref_idx,
      WPrec = comp_arrays$WPrec,
      prec_tight = comp_arrays$prec_tight
    )

    jags_model_consistency <- "
    model{
      for (k in 1:K){ zero[k] <- 0 }
      for (t in 1:Ntreat){
        for (k in 1:K){
          d_raw[t,k] ~ dnorm(0, 1.0E-4)
          d[t,k] <- d_raw[t,k] - d_raw[refTrt,k]
        }
      }
      for (i in 1:Nstudy){
        for (k in 1:K){ mu[i,k] ~ dnorm(0, 1.0E-4) }
      }
      for (k in 1:K){
        for (j in 1:K){ R[k,j] <- equals(k,j) * 0.1 }
      }
      Prec ~ dwish(R, K+1)
      for (i in 1:Nstudy){
        for (k in 1:K){
          delta[i,1,k] <- 0
          w[i,1,k] <- 0
          sw[i,1,k] <- 0
        }
        for (a in 2:na[i]){
          scale[i,a] <- 2*(a-1)/a
          u_raw[i,a,1:K] ~ dmnorm(zero[1:K], Prec)
          for (k in 1:K){
            sw[i,a,k] <- sum(w[i,1:(a-1),k])/(a-1)
            basic[i,a,k] <- d[treat[i,a],k] - d[treat[i,1],k]
            u[i,a,k] <- u_raw[i,a,k] / sqrt(scale[i,a])
            delta[i,a,k] <- basic[i,a,k] + sw[i,a,k] + u[i,a,k]
            w[i,a,k] <- delta[i,a,k] - basic[i,a,k]
          }
        }
        for (a in 1:na[i]){
          for (k in 1:K){ mu_y[i,a,k] <- mu[i,k] + delta[i,a,k] }
          z[i,a,1:K] ~ dmnorm(mu_y[i,a,1:K], WPrec[i,a,1:K,1:K])
          for (k in 1:K){ y[i,a,k] ~ dnorm(z[i,a,k], prec_tight[i,a,k]) }
        }
      }
    }
    "

    comp_label <- paste0("UME_companion_component_", cc)
    comp_init_fun <- function() {
      list(
        d_raw = matrix(rnorm(Ncomp_treat * K, 0, 0.1),
                       nrow = Ncomp_treat, ncol = K),
        mu = matrix(0, nrow = Nstudy_comp, ncol = K),
        Prec = diag(K)
      )
    }
    comp_init <- make_chain_inits(comp_label, chains, comp_init_fun)
    companion_seed_all[[comp_label]] <- comp_init$seeds

    cat("\nRunning refined-UME companion consistency model: ", comp_label, "\n", sep = "")
    jm_comp <- rjags::jags.model(
      file = textConnection(jags_model_consistency),
      data = jags_data_comp,
      inits = comp_init$inits,
      n.chains = chains,
      n.adapt = adapt
    )
    update(jm_comp, burnin)
    mcmc_comp <- rjags::coda.samples(
      model = jm_comp,
      variable.names = c("d", "Prec"),
      n.iter = n.iter,
      thin = thin
    )
    # Companion models are used only to estimate frail-comparison effects.
    # Their latent-z conditional DIC is not calculated or included in the
    # primary consistency-versus-UME DIC comparison.

    diag_comp <- get_rank_diagnostics(mcmc_comp, "^(d\\[|Prec\\[)")
    # The component reference d[ref, k] is fixed at zero.
    ref_rows <- grepl(paste0("^d\\[", comp_ref_idx, ","), diag_comp$parameter)
    diag_comp$Rhat_rank_split[ref_rows] <- NA_real_
    diag_comp$ESS_bulk[ref_rows] <- NA_real_
    diag_comp$ESS_tail[ref_rows] <- NA_real_
    diag_comp$component <- cc
    companion_diag_all[[comp_label]] <- diag_comp

    comp_mat <- do.call(rbind, lapply(mcmc_comp, as.matrix))
    n_draw_comp <- nrow(comp_mat)
    d_post_comp <- array(NA_real_, dim = c(n_draw_comp, Ncomp_treat, K))
    for (tt in seq_len(Ncomp_treat)) {
      for (k in seq_len(K)) {
        nm <- paste0("d[", tt, ",", k, "]")
        if (!(nm %in% colnames(comp_mat))) stop("Companion缺少参数：", nm, call. = FALSE)
        d_post_comp[, tt, k] <- comp_mat[, nm]
      }
    }

    comp_pairs_to_report <- comp_frail
    for (rr in seq_len(nrow(comp_pairs_to_report))) {
      lo_name <- comp_pairs_to_report$treat_lo[rr]
      hi_name <- comp_pairs_to_report$treat_hi[rr]
      lo_idx <- unname(comp_map[[lo_name]])
      hi_idx <- unname(comp_map[[hi_name]])
      for (k in seq_len(K)) {
        # Check that at least one multi-arm study contains both arms with
        # observed mean, SD and n for this outcome.
        n_obs_pair <- 0L
        for (st in comp_studies) {
          df <- raw2[raw2$study == st, , drop = FALSE]
          ir <- which(df$treat == lo_name)
          jr <- which(df$treat == hi_name)
          if (length(ir) == 1L && length(jr) == 1L) {
            mcol <- out_mean_cols[k]; scol <- out_sd_cols[k]; ncol <- out_n_cols[k]
            ok1 <- all(is.finite(c(df[[mcol]][ir], df[[scol]][ir], df[[ncol]][ir])))
            ok2 <- all(is.finite(c(df[[mcol]][jr], df[[scol]][jr], df[[ncol]][jr])))
            if (ok1 && ok2) n_obs_pair <- n_obs_pair + 1L
          }
        }
        if (n_obs_pair > 0L) {
          v <- d_post_comp[, hi_idx, k] - d_post_comp[, lo_idx, k]
          m <- mean(v, na.rm = TRUE)
          l <- as.numeric(stats::quantile(v, 0.025, na.rm = TRUE))
          u <- as.numeric(stats::quantile(v, 0.975, na.rm = TRUE))
          status <- "Estimated by multi-arm-only companion consistency model"
        } else {
          m <- l <- u <- NA_real_
          status <- "No multi-arm study with both arms reporting this outcome"
        }
        companion_effects_all[[length(companion_effects_all) + 1L]] <- tibble::tibble(
          component = cc,
          outcome = out_names[k],
          treatment_A = lo_name,
          treatment_B = hi_name,
          effect_direction = paste0(hi_name, " minus ", lo_name),
          mean = m, lower95 = l, upper95 = u,
          n_multiarm_studies_with_both_arms_observed = n_obs_pair,
          is_primary_UME_parameter = comp_pairs_to_report$pair_key[rr] %in% ume_pair_table$pair_key,
          status = status
        )
      }
    }

    # Between-study heterogeneity for this companion component
    Prec_comp <- array(NA_real_, dim = c(n_draw_comp, K, K))
    for (k in seq_len(K)) {
      for (j in seq_len(K)) {
        nm <- paste0("Prec[", k, ",", j, "]")
        Prec_comp[, k, j] <- comp_mat[, nm]
      }
    }
    Sigma_comp <- array(NA_real_, dim = c(n_draw_comp, K, K))
    for (it in seq_len(n_draw_comp)) Sigma_comp[it, , ] <- solve(Prec_comp[it, , ])
    tau_comp <- matrix(NA_real_, nrow = n_draw_comp, ncol = K)
    for (k in seq_len(K)) tau_comp[, k] <- sqrt(Sigma_comp[, k, k])
    tau_comp_df <- tibble::tibble(
      component = cc,
      outcome = out_names,
      tau_mean = colMeans(tau_comp, na.rm = TRUE),
      tau_l95 = apply(tau_comp, 2, stats::quantile, 0.025, na.rm = TRUE),
      tau_u95 = apply(tau_comp, 2, stats::quantile, 0.975, na.rm = TRUE)
    )

    companion_fit_all[[comp_label]] <- list(
      component = cc,
      treatments = comp_treat_names,
      studies = comp_studies,
      reference = comp_ref_name,
      tau = tau_comp_df
    )
    readr::write_csv(
      diag_comp,
      file.path(ume_companion_dir, paste0(comp_label, "_Rhat_ESS.csv"))
    )
    readr::write_csv(
      tau_comp_df,
      file.path(ume_companion_dir, paste0(comp_label, "_tau.csv"))
    )
    saveRDS(
      list(mcmc = mcmc_comp, diagnostics = diag_comp,
           component = cc, treatments = comp_treat_names,
           studies = comp_studies, reference = comp_ref_name),
      file.path(ume_companion_dir, paste0(comp_label, "_fit.rds"))
    )
  }
} else {
  cat("No frail comparisons detected; companion multi-arm models were skipped.\n")
}

companion_effects_df <- if (length(companion_effects_all)) {
  dplyr::bind_rows(companion_effects_all)
} else {
  tibble::tibble()
}
if (nrow(companion_effects_df)) {
  readr::write_csv(companion_effects_df,
                   file.path(ume_table_dir, "UME_frail_comparison_companion_estimates.csv"))
}

if (length(companion_diag_all)) {
  companion_diag_df <- dplyr::bind_rows(companion_diag_all)
  readr::write_csv(companion_diag_df,
                   file.path(ume_diag_dir, "UME_companion_Rhat_ESS_all_components.csv"))
}
if (length(companion_seed_all)) {
  readr::write_csv(dplyr::bind_rows(companion_seed_all),
                   file.path(ume_data_dir, "UME_companion_JAGS_seed_manifest.csv"))
}
if (length(companion_fit_all)) {
  saveRDS(companion_fit_all,
          file.path(ume_companion_dir, "UME_companion_components_summary.rds"))
}

# ----------------------------
# 11. Compare primary consistency-model DIC with UME DIC
# ----------------------------
main_DIC_value <- as.numeric(main_fit$DIC[1])
ume_DIC_value <- as.numeric(ume_dic$DIC[1])

delta_dic <- if (is.finite(main_DIC_value) && is.finite(ume_DIC_value)) {
  main_DIC_value - ume_DIC_value
} else {
  NA_real_
}

interpretation <- if (!is.finite(delta_dic)) {
  "DIC comparison unavailable: one or both DIC estimates are not finite"
} else if (delta_dic > 0) {
  "UME has a lower DIC; relaxing consistency constraints improves the fit-complexity trade-off"
} else if (delta_dic < 0) {
  "Consistency model has a lower DIC; the additional UME flexibility does not improve the fit-complexity trade-off"
} else {
  "The two models have the same DIC to the reported precision"
}

model_comparison <- tibble::tibble(
  model = c("Primary multivariate Bayesian consistency model",
            "Multivariate refined UME (primary component)"),
  Dbar = c(as.numeric(main_fit$Dbar[1]), as.numeric(ume_dic$Dbar[1])),
  pD = c(as.numeric(main_fit$pD[1]), as.numeric(ume_dic$pD[1])),
  DIC = c(main_DIC_value, ume_DIC_value),
  DIC_source = c(main_fit$DIC_source[1], ume_dic$DIC_source[1])
)
comparison_summary <- tibble::tibble(
  r_assumed = r_main,
  delta_DIC_main_minus_UME = delta_dic,
  interpretation = interpretation,
  primary_DIC_source = main_fit$DIC_source[1],
  UME_DIC_source = ume_dic$DIC_source[1],
  input_file_mtime = as.character(input_mtime),
  primary_report_mtime = as.character(report_mtime)
)

readr::write_csv(model_comparison,
                 file.path(ume_table_dir, "UME_vs_primary_consistency_DIC_comparison.csv"))
readr::write_csv(comparison_summary,
                 file.path(ume_table_dir, "UME_DIC_comparison_interpretation.csv"))

# ----------------------------
# 12. Save model objects, settings and session information
# ----------------------------
saveRDS(
  list(
    model = "Multivariate refined UME primary component",
    mcmc = ume_mcmc,
    initial_values = ume_init$inits,
    consistency_dic = main_fit,
    dic = ume_dic,
    diagnostics = ume_diag,
    pair_table = ume_pair_table,
    pair_coverage = pair_coverage,
    pair_outcome_audit = pair_outcome_audit,
    effects = ume_effects_df,
    tau = ume_tau,
    main_model_fit = main_fit,
    model_comparison = model_comparison,
    settings = list(file_path = file_path, out_names = out_names,
      refTrtName = refTrtName, r_main = r_main,
      use_hedges_small_sample = use_hedges_small_sample,
      use_hedges_sd_variance = use_hedges_sd_variance,
      adapt = adapt, burnin = burnin, n.iter = n.iter,
      thin = thin, chains = chains, dic_n_iter = dic_n_iter,
      dic_thin = dic_thin, seed = JAGS_MASTER_SEED)
  ),
  file.path(ume_model_dir, "UME_primary_model_complete.rds")
)

readr::write_csv(
  tibble::tibble(
    item = c("Input file", "Output directory", "Outcomes", "Reference treatment",
             "Within-study r", "Hedges J correction", "Hedges variance term",
             "Studies", "Treatments", "Primary UME comparisons",
             "Frail comparisons", "Chains", "Burn-in", "Iterations per chain", "Thinning",
             "DIC iterations per model", "DIC thinning"),
    value = c(file_path, ume_dir, paste(out_names, collapse = ", "), refTrtName,
              r_main, use_hedges_small_sample, use_hedges_sd_variance,
              Nstudy, Ntreat, Ncomp, nrow(frail_pairs), chains, burnin,
              n.iter, thin, dic_n_iter, dic_thin)
  ),
  file.path(ume_data_dir, "UME_run_settings.csv")
)

capture.output(sessionInfo(),
               file = file.path(ume_dir, "sessionInfo.txt"))

# ----------------------------
# 13. Create a separate Word report
# ----------------------------
add_table_to_doc <- function(doc, dat, heading) {
  doc <- officer::body_add_par(doc, heading, style = "heading 2")
  if (is.null(dat) || !nrow(dat)) {
    doc <- officer::body_add_par(doc, "No estimable results for this section.", style = "Normal")
  } else {
    doc <- officer::body_add_table(doc, value = as.data.frame(dat))
  }
  officer::body_add_par(doc, "", style = "Normal")
}

report_ume_path <- file.path(ume_dir, "UME_Analysis_Report.docx")
doc <- officer::read_docx()
doc <- officer::body_add_par(doc, "Multivariate Bayesian UME Global Inconsistency Assessment",
                              style = "heading 1")
doc <- officer::body_add_par(
  doc,
  paste0("Outcomes: ", paste(out_names, collapse = ", "),
         "; reference: ", refTrtName,
         "; within-study correlation r = ", r_main,
         "; studies = ", Nstudy,
         "; treatments = ", Ntreat),
  style = "Normal"
)
doc <- officer::body_add_par(doc, paste0("Generated: ", Sys.Date()), style = "Normal")
doc <- officer::body_add_par(doc, "This is an optional supplementary analysis. It does not modify or replace the primary consistency model or its Word report.", style = "Normal")
doc <- officer::body_add_par(doc, "", style = "Normal")

doc <- add_table_to_doc(doc, model_comparison,
                        "Table 1. Primary consistency model versus multivariate UME model")
doc <- add_table_to_doc(doc, comparison_summary,
                        "Table 2. DIC difference and interpretation")
doc <- add_table_to_doc(doc, ume_effects_df,
                        "Table 3. Primary UME estimates for baseline-arm comparisons")
doc <- add_table_to_doc(doc, pair_coverage,
                        "Table 4. Network comparison coverage and frail-comparison audit")
doc <- add_table_to_doc(doc, ume_tau,
                        "Table 5. Between-study heterogeneity under the primary UME model")
doc <- add_table_to_doc(doc, ume_diag_summary,
                        "Table 6. UME MCMC convergence summary")
if (nrow(companion_effects_df)) {
  doc <- add_table_to_doc(doc, companion_effects_df,
                          "Table 7. Frail-comparison estimates from multi-arm-only companion models")
}

doc <- officer::body_add_par(doc, "Interpretation notes", style = "heading 2")
doc <- officer::body_add_par(
  doc,
  "The primary UME component estimates unrelated mean effects for the treatment comparisons represented by each study's baseline-arm contrasts. It retains the multivariate outcome structure and the conditional random-effects adjustment for multi-arm trials.",
  style = "Normal"
)
doc <- officer::body_add_par(
  doc,
  "For frail comparisons among non-baseline arms in multi-arm trials that are not investigated in any two-arm trial, separate companion consistency models are fitted within connected multi-arm subnetworks. These companion models have their own between-study covariance parameters and are used to estimate frail comparisons; their DIC values are not calculated or added to the primary UME DIC comparison.",
  style = "Normal"
)
doc <- officer::body_add_par(
  doc,
  "A lower UME DIC indicates improved fit after relaxing consistency constraints, but DIC is a model-comparison measure rather than a conventional hypothesis test. Interpret it alongside residual deviance, effective parameter count, convergence diagnostics, network structure and transitivity.",
  style = "Normal"
)
doc <- officer::body_add_par(
  doc,
  "For DIC only, the latent z layer in the original arm-level model was analytically integrated out. The DIC-only models therefore use the marginal observed-arm likelihood with covariance V_sampling + diag(1/prec_tight), grouped by each arm's observed outcome pattern. The consistency and UME DICs are calculated with the same observed data, likelihood representation, within-study correlation r, heterogeneity structure and MCMC settings.",
  style = "Normal"
)
doc <- officer::body_add_par(
  doc,
  "The multivariate extension is custom-built to retain the three-outcome covariance structure of the primary model. It should be checked by running the script in the target R/JAGS environment and by inspecting the JAGS output, trace plots and sensitivity to prior and within-study correlation assumptions before manuscript use.",
  style = "Normal"
)
doc <- officer::body_add_par(doc, "Methodological references", style = "heading 2")
doc <- officer::body_add_par(
  doc,
  "Dias S, Welton NJ, Sutton AJ, Caldwell DM, Lu G, Ades AE. Evidence synthesis for decision making 4: inconsistency in networks of evidence based on randomized controlled trials. Medical Decision Making. 2013;33(5):641-656. doi:10.1177/0272989X12455847.",
  style = "Normal"
)
doc <- officer::body_add_par(
  doc,
  "Spineli LM. A Revised Framework to Evaluate the Consistency Assumption Globally in a Network of Interventions. Medical Decision Making. 2022;42(5):637-648. doi:10.1177/0272989X211068005.",
  style = "Normal"
)

print(doc, target = report_ume_path)

# ----------------------------
# 14. Final console summary
# ----------------------------
cat("\n============================================================\n")
cat("UME ANALYSIS FINISHED\n")
cat("============================================================\n")
cat("Consistency Dbar: ", round(as.numeric(main_fit$Dbar[1]), 3), "\n", sep = "")
cat("Consistency pD:   ", round(as.numeric(main_fit$pD[1]), 3), "\n", sep = "")
cat("Consistency DIC:  ", round(as.numeric(main_fit$DIC[1]), 3), "\n", sep = "")
cat("UME Dbar: ", round(as.numeric(ume_dic$Dbar[1]), 3), "\n", sep = "")
cat("UME pD:   ", round(as.numeric(ume_dic$pD[1]), 3), "\n", sep = "")
cat("UME DIC:  ", round(as.numeric(ume_dic$DIC[1]), 3), "\n", sep = "")
cat("Delta DIC (consistency - UME): ", delta_dic, "\n", sep = "")
cat("Report: ", report_ume_path, "\n", sep = "")
cat("All UME outputs are stored separately in: ", ume_dir, "\n", sep = "")
cat("The primary model Rmd and Word report were not modified. A separate consistency-model DIC-only fit was run for a like-for-like comparison.\n")
