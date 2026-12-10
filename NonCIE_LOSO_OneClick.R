# ============================================================
# NON-CIE LOSO: same joint MV-NMA + MCDA model as CIE_LOSO_Sensitivity.R
# Optimized version:
#   1) KEEP "Outcome Config Block" (you decide which 3 outcomes run together)
#   2) ADD "Collapse duplicate arms" (same study + same treat repeated rows)
#   3) Preserve your original behavior as much as possible:
#        - baseline arm order within study follows original file row order
#        - within-study SD standardization still uses CON SD first (if exists)
# ============================================================

# ----------------------------
# 0. Packages
# ----------------------------
packs <- c("rjags","coda","tidyverse","ggplot2",
           "meta","netmeta","patchwork","reshape2","igraph","ggraph","scales","ggrepel",
           "officer","flextable","posterior")
for(p in packs){
  if(!requireNamespace(p, quietly=TRUE)) install.packages(p)
}
library(rjags); library(coda); library(tidyverse); library(ggplot2)
library(netmeta); library(patchwork); library(reshape2)
library(igraph); library(ggraph); library(scales); library(ggrepel)
library(officer); library(flextable)

set.seed(2025)

# Reproducibility: fixed R initial values AND fixed JAGS RNG per chain.
# Run this setup before running any individual model block below.
# Seeds depend on model label, r, outcome names and chain, not loop order.
# The recorded seeds belong to NEW runs; they do not recover historical seeds.
JAGS_MASTER_SEED <- 2025L
jags_seed_registry <- new.env(parent = emptyenv())

seed_from_label <- function(label) {
  value <- as.double(JAGS_MASTER_SEED)
  for (byte in as.integer(charToRaw(enc2utf8(label)))) {
    value <- (value * 131 + byte) %% 2147483646
  }
  as.integer(value + 1)
}

fixed_jags_inits <- function(init_fun, model_label, r_value, n_chains,
                             outcomes = out_names, output_dir = base_dir) {
  stopifnot(is.function(init_fun), length(n_chains) == 1L,
            is.finite(n_chains), n_chains >= 1, n_chains == as.integer(n_chains))
  # Restore the caller's R RNG state after generating deterministic initial values.
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  key <- paste(model_label, paste(outcomes, collapse = ","),
               formatC(r_value, digits = 15, format = "g", decimal.mark = "."), sep = "|")
  rows <- vector("list", n_chains)
  initial_values <- lapply(seq_len(n_chains), function(chain) {
    r_seed <- seed_from_label(paste(key, chain, "R_initial_values", sep = "|"))
    jags_seed <- seed_from_label(paste(key, chain, "JAGS_sampling", sep = "|"))
    set.seed(r_seed)
    x <- if ("chain" %in% names(formals(init_fun))) init_fun(chain = chain) else init_fun()
    stopifnot(is.list(x))
    x$.RNG.state <- NULL
    x$.RNG.name <- "base::Mersenne-Twister"
    x$.RNG.seed <- jags_seed
    rows[[chain]] <<- data.frame(model_key = key, model = model_label,
      outcomes = paste(outcomes, collapse = ","), r = r_value, chain = chain,
      master_seed = JAGS_MASTER_SEED, R_initialization_seed = r_seed,
      JAGS_RNG = x$.RNG.name, JAGS_seed = jags_seed,
      stringsAsFactors = FALSE)
    x
  })
  assign(key, do.call(rbind, rows), envir = jags_seed_registry)
  seed_table <- do.call(rbind, as.list(jags_seed_registry))
  rownames(seed_table) <- NULL
  if (anyDuplicated(seed_table$JAGS_seed)) {
    stop("Duplicate chain seeds detected; choose another JAGS_MASTER_SEED and rerun setup.")
  }
  seed_dir <- file.path(output_dir, "Reproducibility")
  dir.create(seed_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(seed_table, file.path(seed_dir, "JAGS_seed_manifest.csv"), row.names = FALSE)
  saveRDS(list(model_key = key, seeds = do.call(rbind, rows), inits = initial_values),
          file.path(seed_dir, paste0("initial_values_", seed_from_label(key), ".rds")))
  versions <- c(R = R.version.string, JAGS = as.character(rjags::jags.version()),
    vapply(c("rjags", "coda", "meta", "netmeta"),
      function(pkg) as.character(utils::packageVersion(pkg)), character(1)))
  utils::write.csv(data.frame(software = names(versions), version = unname(versions)),
                   file.path(seed_dir, "software_versions.csv"), row.names = FALSE)
  capture.output(utils::sessionInfo(), file = file.path(seed_dir, "sessionInfo.txt"))
  initial_values
}


# Avoid accidental time-limit issues in some environments
setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE)

# ----------------------------
# 1) User settings  (IMPORTANT)
# ----------------------------
file_path <- "META.txt"       # <- CHANGE input
out_dir   <- "outputs"    # <- CHANGE output
expected_total_studies <- 32L  # set NA_integer_ to allow another dataset
expected_CIE_studies <- 10L
expected_nonCIE_studies <- 22L
make_publication <- TRUE
write_publication_word <- TRUE
# Optional previous CIE LOSO folder; comparisons are for provenance, not reused fits.
previous_CIE_run <- "" # optional: set to an existing CIE LOSO output folder

adapt  <- 2000
burnin <- 20000
n.iter <- 60000
thin   <- 5
chains <- 3

r_values <- c(0.5)  # within-study corr sensitivity
r_main   <- 0.5              # main analysis r for paper figures

# SMALL-SAMPLE CORRECTION (Hedges' g, arm-based approximation)
# TRUE: study-outcome J(df) applies to all arms in the same study;
# additional g^2/(2*df) approximates uncertainty of estimating pooled SD.
# In multi-arm trials, cross-arm covariance from the shared estimated SD is
# not fully modelled; see explanation accompanying this file.
use_hedges_small_sample <- TRUE
use_hedges_sd_variance  <- TRUE

make_figures     <- TRUE     # set FALSE to skip all figures
make_word_report <- TRUE     # set FALSE to skip Word report
run_inconsistency_checks <- TRUE  # netmeta-based (can be slow)

# ============================================================
# 2) OUTCOME CONFIG BLOCK (ONLY EDIT HERE)
#    You decide which 3 outcomes run together
# ============================================================
out_names <- c("WM", "IC", "CF")#("Bal","QoL","Fat")  #("WM", "IC", "CF")        # <- CHANGE to your 3 outcomes
higher_is_better <- c(TRUE, TRUE,TRUE)  # FALSE,   # <- for ranking/MCDA later
stopifnot(length(out_names) == 3)
K <- length(out_names)
# ============================================================
# USER INPUT: reference (control) treatment
# ============================================================
refTrtName_input <- "CON"#"CONTROL"   # <--- 你在这里手动填对照组/参照组，如 "T1"

# Derived columns (DO NOT EDIT)
out_mean_cols <- paste0("mean_", out_names)
out_sd_cols   <- paste0("sd_",   out_names)
out_n_cols    <- paste0("n_",    out_names)

expected_cols <- c("study","treat", as.vector(rbind(out_mean_cols, out_sd_cols, out_n_cols)))

# ----------------------------
# 3) MCDA: FIXED weight schemes
# ----------------------------
weight_schemes <- list(
  equal     = c(1, 1, 1),        # MAIN: equal weighting
  lower_CF  = c(0.4, 0.4, 0.2), # sensitivity: lower CF weighting
  higher_CF = c(0.3, 0.3, 0.4)  # sensitivity: higher CF weighting
)
weight_schemes <- lapply(weight_schemes, function(w) w/sum(w))

# ----------------------------
# 4) MCDA: UNCERTAIN weights (Dirichlet / SMAA)
# ----------------------------
conc <- 10
equal_w <- weight_schemes$equal
alpha_dirichlet <- equal_w * conc
rdirichlet1 <- function(alpha){
  x <- rgamma(length(alpha), shape=alpha, rate=1)
  x / sum(x)
}

# ----------------------------
# 5) OUTPUT folders
# ----------------------------
base_dir <- file.path(out_dir, "NonCIE_LOSO_Output", format(Sys.time(), "%Y%m%d_%H%M%S"))
fig_dir  <- file.path(base_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

report_path <- file.path(base_dir, "MVNMA_MCDA_Report.docx")

cat("Base output folder:\n", base_dir, "\n")
cat("Figures will be saved to:\n", fig_dir, "\n")
cat("Word report will be saved to:\n", report_path, "\n\n")

# ----------------------------
# 6) Read & clean data
# ----------------------------
raw <- read.table(file_path, header=TRUE, sep="\t",
                  stringsAsFactors=FALSE, check.names=FALSE,
                  na.strings=c("", "NA", " "))

colnames(raw) <- trimws(colnames(raw))

# ---- check columns
miss_cols <- setdiff(expected_cols, colnames(raw))
if(length(miss_cols) > 0){
  stop("数据缺少以下列：", paste(miss_cols, collapse=", "))
}

# ---- keep original row order id
raw <- raw %>% mutate(.row_id = seq_len(n()))

# ============================================================
# 6.1) TREATMENT CONFIG (AUTO + MANUAL REFERENCE)
# ============================================================
raw$treat <- toupper(trimws(as.character(raw$treat)))
raw$study <- trimws(as.character(raw$study))

treat_levels <- unique(raw$treat)

is_T_code <- all(grepl("^T\\d+$", treat_levels))
if(is_T_code){
  treat_levels <- treat_levels[order(as.integer(sub("^T","",treat_levels)))]
} else {
  treat_levels <- sort(treat_levels)
}

# ---- manual reference
refTrtName <- toupper(trimws(refTrtName_input))
if(!refTrtName %in% treat_levels){
  stop("你指定的参照组 refTrtName_input=", refTrtName_input,
       " 不在 treat 中。检测到：", paste(treat_levels, collapse=", "))
}

# ---- optional: keep only T1-T8 (uncomment if needed)
# keep <- paste0("T", 1:8)
# treat_levels <- intersect(treat_levels, keep)
# raw <- raw %>% filter(treat %in% treat_levels)
# if(!refTrtName %in% treat_levels) stop("参照组不在保留集合里，请调整。")

# put reference first (recommended)
treat_levels <- c(refTrtName, setdiff(treat_levels, refTrtName))

trt_names <- treat_levels
Ntreat <- length(trt_names)
trtmap <- setNames(seq_along(trt_names), trt_names)
refTrtIdx <- trtmap[[refTrtName]]

cat("Treatments detected (ordered):\n")
print(trt_names)
cat("Reference treatment (manual):", refTrtName, "\n\n")

# ============================================================
# 7) Collapse duplicate arms (same study + same treat repeated rows)
# ============================================================
collapse_dup_arms <- function(dat, mean_cols, sd_cols, n_cols){

  stopifnot(length(mean_cols) == length(sd_cols),
            length(sd_cols) == length(n_cols))
  Kloc <- length(mean_cols)

  dat %>%
    group_by(study, treat) %>%
    group_modify(function(df, key){

      out <- tibble(.arm_order = min(df$.row_id, na.rm = TRUE))

      for(k in seq_len(Kloc)){
        mcol <- mean_cols[k]
        scol <- sd_cols[k]
        ncol <- n_cols[k]

        mv <- df[[mcol]]; sv <- df[[scol]]; nv <- df[[ncol]]

        n_sum <- if(all(is.na(nv))) NA_real_ else sum(nv, na.rm=TRUE)

        okm <- which(!is.na(mv) & !is.na(nv) & nv > 0)
        mean_out <- if(length(okm)==0) NA_real_ else sum(nv[okm]*mv[okm]) / sum(nv[okm])

        oks <- which(!is.na(mv) & !is.na(sv) & !is.na(nv) & nv > 1)
        sd_out <- if(length(oks)==0){
          NA_real_
        } else if(length(oks)==1){
          sv[oks]
        } else {
          Ntot  <- sum(nv[oks])
          m_tot <- sum(nv[oks]*mv[oks]) / Ntot
          ss_within  <- sum((nv[oks]-1) * (sv[oks]^2))
          ss_between <- sum(nv[oks] * (mv[oks] - m_tot)^2)
          sqrt((ss_within + ss_between) / (Ntot - 1))
        }

        out[[ncol]] <- n_sum
        out[[mcol]] <- mean_out
        out[[scol]] <- sd_out
      }
      out
    }) %>%
    ungroup()
}

dup_report <- raw %>%
  count(study, treat, name="n_rows") %>%
  filter(n_rows > 1)

if(nrow(dup_report) > 0){
  cat("Duplicate arms detected (study+treat) pairs:", nrow(dup_report), "\n")
  print(dup_report)
} else {
  cat("No duplicate arms detected.\n")
}
# ============================================================
# 6.2) NUMERIC CLEANING (MUST DO before collapsing duplicates)
#   - fix Unicode minus: − (U+2212), – (en dash), — (em dash)
#   - remove commas / NBSP
#   - coerce to numeric
# ============================================================
num_cols <- c(out_mean_cols, out_sd_cols, out_n_cols)

clean_num <- function(x){
  x <- trimws(as.character(x))
  x <- gsub("[\u2212\u2013\u2014]", "-", x)  # − – —
  x <- gsub("[,，]", "", x)                  # commas
  x <- gsub("\u00A0", "", x)                 # NBSP
  x[x == ""] <- NA
  suppressWarnings(as.numeric(x))
}

raw <- raw %>%
  mutate(across(all_of(num_cols), clean_num))

# （可选）快速检查是否还有非数值残留
bad_cols <- num_cols[!sapply(raw[num_cols], is.numeric)]
if(length(bad_cols) > 0){
  stop("这些列仍不是 numeric（请检查原始数据是否含文字/单位）：",
       paste(bad_cols, collapse=", "))
}

# Never silently square a negative SD: this is a data-extraction error.
sd_matrix <- as.matrix(raw[, out_sd_cols, drop = FALSE])
neg_sd_rows <- which(rowSums(is.finite(sd_matrix) & sd_matrix < 0) > 0)
if (length(neg_sd_rows)) {
  stop("原始数据存在负SD，请核对论文并修正，不允许自动取绝对值。问题行：\n",
       paste(paste0(raw$study[neg_sd_rows], " [", raw$treat[neg_sd_rows], "]"),
             collapse = "; "))
}

raw <- collapse_dup_arms(raw, out_mean_cols, out_sd_cols, out_n_cols)
cat("Duplicate arms collapsed.\n")

# ============================================================
# 8) Put reference arm first within each study (baseline arm)
#     - if CON exists, still prefer CON for SD standardization (optional)
# ============================================================
sd_ref_treat <- refTrtName

raw2 <- raw %>%
  group_by(study) %>%
  arrange(desc(treat == refTrtName), .arm_order, .by_group = TRUE) %>%
  mutate(.arm_in_study = row_number()) %>%
  ungroup()

# ============================================================
# 9) Study-outcome pooled-SD standardization + Hedges' J correction
# ============================================================
# Keep original unstandardised arm values for frequentist Hedges' g
# diagnostics (meta::pairwise(sm="SMD")). The joint Bayesian arm-based
# model below remains an APPROXIMATION to a full multivariate Hedges-g
# contrast-likelihood; it does not claim an exact cross-arm SMD covariance.
raw2_prestd <- raw2

hedges_J_exact <- function(df_resid) {
  if (!is.finite(df_resid) || df_resid <= 1) return(NA_real_)
  exp(lgamma(df_resid / 2) - 0.5 * log(df_resid / 2) -
        lgamma((df_resid - 1) / 2))
}

# J is constant across the arms of a study/outcome, so multi-arm contrasts
# retain their algebraic consistency after bias correction.
raw2 <- raw2 %>%
  group_by(study) %>%
  group_modify(function(df, key) {
    for (k in seq_len(K)) {
      mcol <- out_mean_cols[k]
      scol <- out_sd_cols[k]
      ncol <- out_n_cols[k]
      sds <- as.numeric(df[[scol]])
      ns  <- as.numeric(df[[ncol]])
      ms  <- as.numeric(df[[mcol]])
      ok <- which(is.finite(ms) & is.finite(sds) & is.finite(ns) &
                  sds >= 0 & ns > 1)
      if (length(ok) == 0L) {
        df[[paste0(".hedges_df_", out_names[k])]] <- NA_real_
        df[[paste0(".hedges_J_", out_names[k])]] <- 1
        next
      }
      df_resid <- sum(ns[ok] - 1)
      sd_pool <- sqrt(sum((ns[ok] - 1) * sds[ok]^2) / df_resid)
      if (!is.finite(sd_pool) || sd_pool <= 0)
        stop("Invalid pooled SD in study=", key$study,
             " outcome=", out_names[k])
      # No contrast with a single observed arm, hence J=1 for that outcome.
      J <- if (isTRUE(use_hedges_small_sample) && length(ok) >= 2L)
             hedges_J_exact(df_resid) else 1
      if (!is.finite(J) || J <= 0 || J > 1)
        stop("Invalid Hedges J in study=", key$study,
             " outcome=", out_names[k])
      df[[mcol]] <- (ms / sd_pool) * J
      df[[scol]] <- (sds / sd_pool) * J
      df[[paste0(".hedges_df_", out_names[k])]] <-
        if (length(ok) >= 2L) df_resid else NA_real_
      df[[paste0(".hedges_J_", out_names[k])]] <- J
    }
    df
  }) %>%
  ungroup()

# This audit is important: for two arms, df = n1+n2-2;
# for three or more arms, df = sum_j(n_j-1) for arms with that outcome.
hedges_audit_df <- raw2 %>%
  select(study, treat, starts_with(".hedges_df_"), starts_with(".hedges_J_"))
readr::write_csv(hedges_audit_df,
                 file.path(base_dir, "Hedges_small_sample_J_audit.csv"))

# Approximate extra SMD sampling variance from estimation of pooled SD.
# Apply ONLY to a non-baseline arm contrast (g_a - g_baseline) and avoid
# changing the reference-arm variance twice. The shared-SD cross-contrast
# covariance in multi-arm trials is still approximated.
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

cat("Within-study SD standardization + Hedges J correction:",
    use_hedges_small_sample, "\n")
cat("Approximate g^2/(2df) sampling variance term:",
    use_hedges_sd_variance, "\n")


# ============================================================
# 10) JAGS indexing structures (DO NOT re-derive treatments again)
# ============================================================
studies <- unique(raw2$study)
Nstudy  <- length(studies)

arms_by_study <- raw2 %>% group_by(study) %>% summarise(narm=n(), .groups="drop")
maxA <- max(arms_by_study$narm)

cat("Reference treatment used (for d anchoring):", refTrtName, "\n")
safe_solve <- function(M){
  eps <- 1e-8
  for(rep in 1:6){
    out <- try(solve(M), silent=TRUE)
    if(!inherits(out,"try-error")) return(out)
    M <- M + diag(eps, nrow(M))
    eps <- eps * 10
  }
  stop("Cannot invert within-study covariance.")
}

# ----------------------------
# 11) JAGS model (arm-based MV-NMA, K outcomes)
# ----------------------------
jags_model <- "
model{

  for (k in 1:K){ zero[k] <- 0 }

  for (t in 1:Ntreat){
    for (k in 1:K){
      d_raw[t,k] ~ dnorm(0, 1.0E-4)
      d[t,k] <- d_raw[t,k] - d_raw[refTrt,k]
    }
  }

  for (i in 1:Nstudy){
    for (k in 1:K){
      mu[i,k] ~ dnorm(0, 1.0E-4)
    }
  }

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
        basic[i,a,k] <- d[treat[i,a],k] - d[treat[i,1],k]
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

inits <- function(){
  d_raw_init <- matrix(rnorm(Ntreat*K,0,0.1), nrow=Ntreat, ncol=K)
  list(d_raw=d_raw_init,
       mu=matrix(0,nrow=Nstudy,ncol=K),
       Prec=diag(K))
}


# CIE leave-one-study-out: entire trial removed across all three outcomes.
target <- "CIE"
stopifnot(target %in% trt_names, !anyNA(raw2$study), all(nzchar(raw2$study)), !anyNA(raw2$treat))
if(!setequal(trt_names,c("CON","AE","CIE","MCT","SBE"))) stop("Unexpected treatment nodes: ",paste(trt_names,collapse=", "))
if(!r_main %in% r_values) stop("r_main must be included in r_values.")
full_data <- raw2
if (any(table(full_data$study) < 2)) stop("Single-arm studies found; check input before fitting.")
# Reject partially observed arm triplets rather than silently treating them as valid.
for(k in seq_len(K)) {
  m <- full_data[[out_mean_cols[k]]]; sd <- full_data[[out_sd_cols[k]]]; n <- full_data[[out_n_cols[k]]]
  if(any(is.finite(m) & (!is.finite(sd) | !is.finite(n) | n <= 1 | sd < 0)))
    stop("Invalid observed arm triplet for ", out_names[k], "; check original input.")
}
all_ids <- sort(unique(full_data$study))
cie_ids <- sort(unique(full_data$study[full_data$treat == target]))
ids <- setdiff(all_ids, cie_ids)
stopifnot(length(intersect(ids, cie_ids)) == 0L, length(ids) > 0L)
roster <- full_data %>% group_by(study) %>% summarise(treatments=paste(sort(unique(treat)),collapse=";"),contains_CIE=any(treat==target),.groups="drop") %>% mutate(selected_for_omission=!contains_CIE)
write_csv(roster,file.path(base_dir,"00_study_roster.csv"))
expected_counts <- c(expected_total_studies,expected_CIE_studies,expected_nonCIE_studies)
actual_counts <- c(length(all_ids),length(cie_ids),length(ids))
cat("Total / CIE / non-CIE studies:", actual_counts, "\n")
if(any(!is.na(expected_counts) & expected_counts != actual_counts)) stop("Unexpected study counts. Review 00_study_roster.csv and input file; edit expected counts only if intended.")
writeLines(c(paste("Input:",normalizePath(file_path,winslash="/")),paste("MD5:",unname(tools::md5sum(file_path))),paste("Correlation:",paste(r_values,collapse=",")),paste("MCMC:",adapt,burnin,n.iter,thin,chains)),file.path(base_dir,"00_input_provenance.txt"))
scenarios <- tibble(scenario = c("Full", sprintf("OTHER_%03d", seq_along(ids))), omitted_study = c(NA_character_, ids))
write_csv(scenarios, file.path(base_dir,"00_scenarios.csv"))
# Outcome-specific connectivity: only arms with usable outcome data form edges.
network_check <- function(dat) {
  bind_rows(lapply(seq_len(K), function(k) {
    ok <- is.finite(dat[[out_mean_cols[k]]]) & is.finite(dat[[out_sd_cols[k]]]) & is.finite(dat[[out_n_cols[k]]]) & dat[[out_n_cols[k]]] > 1
    groups <- split(dat$treat[ok], dat$study[ok])
    edges <- lapply(groups, function(x) {x <- unique(x); if(length(x)>1) t(combn(x,2)) else matrix(character(),0,2)})
    edge <- do.call(rbind, edges)
    g <- igraph::make_empty_graph(directed=FALSE) %>% igraph::add_vertices(length(trt_names), name=trt_names)
    if(length(edge)) g <- igraph::add_edges(g, as.vector(t(edge)))
    cc <- igraph::components(g)
    tibble(outcome=out_names[k], connected=cc$no==1L, components=cc$no,
           disconnected_treatments=paste(trt_names[cc$membership != cc$membership[refTrtName]], collapse=";"),
           direct_studies=sum(lengths(groups)>=2))
  }))
}
fit_one <- function(raw2, scenario, r_now) {
  studies <- unique(raw2$study); Nstudy <- length(studies)
  maxA <- max(table(raw2$study))
  # Local initializer must use the reduced number of studies.
  inits <- function() list(d_raw=matrix(rnorm(Ntreat*K,0,0.1),Ntreat,K),mu=matrix(0,Nstudy,K),Prec=diag(K))
  y <- array(NA_real_, dim=c(Nstudy, maxA, K))
  treat_mat <- matrix(NA_integer_, nrow=Nstudy, ncol=maxA)
  na <- integer(Nstudy)

  WPrec <- array(0, dim=c(Nstudy, maxA, K, K))
  prec_tight <- array(1e6, dim=c(Nstudy, maxA, K))

  for(i in seq_along(studies)){
    st <- studies[i]
    df <- raw2 %>% filter(study == st)
    na[i] <- nrow(df)

    for(a in 1:na[i]){
      treat_mat[i,a] <- trtmap[[ df$treat[a] ]]

      m_vec  <- as.numeric(df[a, out_mean_cols])
      sd_vec <- as.numeric(df[a, out_sd_cols])
      n_vec  <- as.numeric(df[a, out_n_cols])

      y[i,a,] <- m_vec

      var_vec <- rep(1e6, K)
      obs_idx <- which(!is.na(m_vec) & !is.na(sd_vec) & !is.na(n_vec) & n_vec > 0)
      if(length(obs_idx) > 0){
        var_vec[obs_idx] <- (sd_vec[obs_idx]^2) / n_vec[obs_idx]
      }
      var_vec <- add_hedges_sampling_variance(var_vec, df, a)

      WVar <- diag(var_vec)
      if(length(obs_idx) >= 2){
        for(p in 1:(length(obs_idx)-1)){
          for(q in (p+1):length(obs_idx)){
            k1 <- obs_idx[p]; k2 <- obs_idx[q]
            cov12 <- r_now * sqrt(var_vec[k1]*var_vec[k2])
            WVar[k1,k2] <- cov12
            WVar[k2,k1] <- cov12
          }
        }
      }

      WPrec[i,a,,] <- safe_solve(WVar)
    }
  }

  jags_data <- list(
    Nstudy=Nstudy, na=na, Ntreat=Ntreat, K=K,
    treat=treat_mat, y=y, refTrt=refTrtIdx,
    WPrec=WPrec, prec_tight=prec_tight
  )

  cat("Compiling JAGS model...\n")
  jm <- jags.model(textConnection(jags_model),
                   data=jags_data,
                   inits=fixed_jags_inits(inits, scenario, r_now, chains),
                   n.chains=chains, n.adapt=adapt)

  cat("Burn-in...\n")
  update(jm, burnin)

  params <- c("d","Prec")
  mcmc_draws <- coda.samples(jm, variable.names=params, n.iter=n.iter, thin=thin)

  rank_diag <- posterior::summarise_draws(posterior::as_draws_array(mcmc_draws),
    Rhat=posterior::rhat, ESS_bulk=posterior::ess_bulk, ESS_tail=posterior::ess_tail) %>%
    filter(!grepl("^d\\[1,", variable))
  good <- all(is.finite(rank_diag$Rhat) & rank_diag$Rhat < 1.01 &
              is.finite(rank_diag$ESS_bulk) & rank_diag$ESS_bulk >= 400 &
              is.finite(rank_diag$ESS_tail) & rank_diag$ESS_tail >= 400)
  mcmc_mat <- do.call(rbind,lapply(mcmc_draws,as.matrix)); iterN <- nrow(mcmc_mat)
  d_post <- array(NA_real_,c(iterN,Ntreat,K))
  for(t in seq_len(Ntreat)) for(k in seq_len(K)) d_post[,t,k] <- mcmc_mat[,sprintf("d[%d,%d]",t,k)]
  set.seed(seed_from_label(paste(scenario,r_now,"MCDA")))
  d_post_for_util <- d_post
  for(k in 1:K){
    if(!higher_is_better[k]){
      d_post_for_util[,,k] <- -d_post_for_util[,,k]
    }
  }

  mcda_by_w <- list()

  # fixed schemes
  for(ws_name in names(weight_schemes)){
    w_now <- weight_schemes[[ws_name]]

    utility_post <- matrix(NA_real_, nrow=iterN, ncol=Ntreat)
    for(t in 1:Ntreat){
      utility_post[,t] <- d_post_for_util[,t,] %*% w_now
    }

    ranks_overall <- t(apply(-utility_post, 1, rank, ties.method="random"))

    mcda_df <- tibble(
      treatment = trt_names,
      utility_mean = colMeans(utility_post),
      utility_l95  = apply(utility_post, 2, quantile, 0.025),
      utility_u95  = apply(utility_post, 2, quantile, 0.975),
      utility_sd   = apply(utility_post, 2, sd),
      mean_rank_overall = colMeans(ranks_overall),
      P_best = colMeans(ranks_overall == 1),
      P_top3 = colMeans(ranks_overall <= min(3, Ntreat)),
      weight_scheme = ws_name,
      w1=w_now[1], w2=w_now[2], w3=w_now[3],
      r_assumed = r_now
    )
    mcda_by_w[[ws_name]] <- mcda_df
  }

  # uncertain Dirichlet weights
  utility_post_unc <- matrix(NA_real_, nrow=iterN, ncol=Ntreat)
  for(it in 1:iterN){
    w_it <- rdirichlet1(alpha_dirichlet)
    for(t in 1:Ntreat){
      utility_post_unc[it,t] <- sum(d_post_for_util[it,t,] * w_it)
    }
  }
  ranks_unc <- t(apply(-utility_post_unc, 1, rank, ties.method="random"))

  mcda_unc_df <- tibble(
    treatment = trt_names,
    utility_mean = colMeans(utility_post_unc),
    utility_l95  = apply(utility_post_unc, 2, quantile, 0.025),
    utility_u95  = apply(utility_post_unc, 2, quantile, 0.975),
    utility_sd   = apply(utility_post_unc, 2, sd),
    mean_rank_overall = colMeans(ranks_unc),
    P_best = colMeans(ranks_unc == 1),
    P_top3 = colMeans(ranks_unc <= min(3, Ntreat)),
    weight_scheme = "uncertain",
    w1=NA_real_, w2=NA_real_, w3=NA_real_,
    r_assumed = r_now,
    dirichlet_conc = conc
  )
  mcda_by_w[["uncertain"]] <- mcda_unc_df

  effects <- bind_rows(lapply(seq_len(K),function(k) bind_rows(lapply(setdiff(seq_len(Ntreat),trtmap[[target]]),function(b) {
    v <- d_post[,trtmap[[target]],k]-d_post[,b,k]
    tibble(outcome=out_names[k], comparator=trt_names[b], mean=mean(v), lower95=quantile(v,.025), upper95=quantile(v,.975), P_CIE_better=mean(v*(if(higher_is_better[k]) 1 else -1)>0))
  }))))
  ranks <- bind_rows(lapply(seq_len(K),function(k){
    rr <- t(apply(-d_post_for_util[,,k],1,rank,ties.method="average"))
    tibble(outcome=out_names[k],treatment=trt_names,mean_rank=colMeans(rr),SUCRA=(Ntreat-colMeans(rr))/(Ntreat-1),P_best=colMeans(rr==1))
  }))
  mcda <- bind_rows(mcda_by_w) %>% group_by(weight_scheme) %>% mutate(rank=rank(mean_rank_overall,ties.method="min")) %>% ungroup()
  # All ten unordered treatment contrasts, expressed as treatment1 minus treatment2.
  # This is an extra export from the same posterior draws, not a second model.
  pairs <- combn(seq_len(Ntreat),2,simplify=FALSE)
  all_effects <- bind_rows(lapply(seq_len(K),function(k) bind_rows(lapply(pairs,function(pair) {
    v <- d_post[,pair[1],k]-d_post[,pair[2],k]
    tibble(outcome=out_names[k],treatment1=trt_names[pair[1]],treatment2=trt_names[pair[2]],mean=mean(v),lower95=unname(quantile(v,.025)),upper95=unname(quantile(v,.975)),P_treatment1_better=mean(v*(if(higher_is_better[k]) 1 else -1)>0))
  }))))
  list(effects=effects,all_effects=all_effects,ranks=ranks,mcda=mcda,diagnostics=rank_diag,good=good)
}
results <- list(); statuses <- list(); networks <- list()
for(i in seq_len(nrow(scenarios))) {
  sc <- scenarios$scenario[i]; omit <- scenarios$omitted_study[i]
  dat <- if(is.na(omit)) full_data else filter(full_data,study != omit)
  if(!is.na(omit)) stopifnot(!omit %in% dat$study, n_distinct(dat$study)==length(all_ids)-1L, all(cie_ids %in% dat$study))
  net <- network_check(dat)
  networks[[sc]] <- mutate(net,scenario=sc,omitted_study=omit)
  for(r in r_values) {
    key <- paste(sc,r,sep="_"); cat("\nRunning",key,"omit",omit,"\n")
    # Conservative reporting rule: no cross-scenario MCDA if any domain is disconnected.
    res <- if(!all(net$connected)) structure(list(message="Outcome network disconnected"),class=c("simpleError","error","condition")) else tryCatch(fit_one(dat,sc,r),error=identity)
    status <- if(inherits(res,"error")) "not_estimated" else if(res$good) "pass" else "check_mcmc"
    statuses[[key]] <- tibble(scenario=sc,omitted_study=omit,r_assumed=r,status=status,reason=if(inherits(res,"error")) conditionMessage(res) else if(!res$good) "Rhat/ESS threshold not met" else "",n_studies=n_distinct(dat$study))
    if(!inherits(res,"error")) {
      results[[key]] <- res
      saveRDS(res,file.path(base_dir,paste0(key,".rds")))
    }
    write_csv(bind_rows(statuses),file.path(base_dir,"05_status.csv"))
    write_csv(bind_rows(networks),file.path(base_dir,"05_network_connectivity.csv"))
    if(sc=="Full" && status!="pass") stop("Baseline not validated. See 05_status.csv and available RDS; do not interpret LOSO comparisons.")
  }
}
write_csv(bind_rows(networks),file.path(base_dir,"05_network_connectivity.csv"))
status_df <- bind_rows(statuses)
if(!length(results)) stop("No fitted scenarios. See status file.")
collect <- function(nm) bind_rows(lapply(names(results),function(key){
  st <- statuses[[key]]; x <- results[[key]][[nm]]
  mutate(x,scenario=st$scenario,omitted_study=st$omitted_study,r_assumed=st$r_assumed,status=st$status)
}))
effects <- collect("effects"); ranks <- collect("ranks"); mcda <- collect("mcda"); diagnostics <- collect("diagnostics")
write_csv(diagnostics,file.path(base_dir,"05_parameter_diagnostics.csv"))
write_csv(filter(effects,scenario=="Full"),file.path(base_dir,"01_Baseline_NMA.csv"))
base_effect <- filter(effects,scenario=="Full") %>% select(outcome,comparator,r_assumed,baseline_mean=mean,baseline_lower=lower95,baseline_upper=upper95,baseline_status=status)
effects <- left_join(effects,base_effect,by=c("outcome","comparator","r_assumed")) %>% mutate(delta=mean-baseline_mean,abs_delta=abs(delta),excludes_zero=lower95>0|upper95<0,baseline_excludes_zero=baseline_lower>0|baseline_upper<0,significance_changed=excludes_zero!=baseline_excludes_zero)
write_csv(effects,file.path(base_dir,"02_NonCIE_LOSO_Effect.csv")); write_csv(ranks,file.path(base_dir,"03_NonCIE_LOSO_SUCRA.csv"))
base_mcda <- filter(mcda,scenario=="Full") %>% select(treatment,weight_scheme,r_assumed,baseline_rank=rank,baseline_utility=utility_mean,baseline_P_best=P_best,baseline_status=status)
mcda <- left_join(mcda,base_mcda,by=c("treatment","weight_scheme","r_assumed")) %>% mutate(rank_change=rank-baseline_rank,utility_change=utility_mean-baseline_utility,P_best_change=P_best-baseline_P_best)
write_csv(mcda,file.path(base_dir,"04_NonCIE_LOSO_MCDA.csv"))
# Check the independently refitted baseline against the previous targeted run if available.
# Identical data, software versions and RNG settings should give matching results.
prior_e_path <- file.path(previous_CIE_run,"02_CIE_LOSO_Effect.csv")
prior_m_path <- file.path(previous_CIE_run,"04_CIE_LOSO_MCDA.csv")
if(nzchar(previous_CIE_run) && all(file.exists(c(prior_e_path,prior_m_path)))) {
  tryCatch({
    prev_e <- readr::read_csv(prior_e_path,show_col_types=FALSE) %>% filter(scenario=="Full",r_assumed==r_main) %>% select(outcome,comparator,prior_mean=mean,prior_lower=lower95,prior_upper=upper95)
    prev_m <- readr::read_csv(prior_m_path,show_col_types=FALSE) %>% filter(scenario=="Full",r_assumed==r_main) %>% select(treatment,weight_scheme,prior_utility=utility_mean,prior_rank=rank,prior_P_best=P_best)
    chk_e <- filter(effects,scenario=="Full",r_assumed==r_main) %>% select(outcome,comparator,mean,lower95,upper95) %>% full_join(prev_e,by=c("outcome","comparator")) %>% mutate(mean_diff=mean-prior_mean,lower_diff=lower95-prior_lower,upper_diff=upper95-prior_upper)
    chk_m <- filter(mcda,scenario=="Full",r_assumed==r_main) %>% select(treatment,weight_scheme,utility_mean,rank,P_best) %>% full_join(prev_m,by=c("treatment","weight_scheme")) %>% mutate(utility_diff=utility_mean-prior_utility,rank_diff=rank-prior_rank,P_best_diff=P_best-prior_P_best)
    write_csv(chk_e,file.path(base_dir,"00_Baseline_Check_Effects.csv")); write_csv(chk_m,file.path(base_dir,"00_Baseline_Check_MCDA.csv"))
    dv <- c(chk_e$mean_diff,chk_e$lower_diff,chk_e$upper_diff,chk_m$utility_diff,chk_m$rank_diff,chk_m$P_best_diff)
    if(any(!is.finite(dv)) || any(abs(dv)>1e-8)) warning("New baseline differs from previous CIE LOSO baseline. Review baseline check CSVs before combining the two analyses.")
  },error=function(err) warning("Previous baseline comparison could not be completed: ",conditionMessage(err)))
}
all_effects <- collect("all_effects")
all_baseline <- filter(all_effects,scenario=="Full") %>% select(outcome,treatment1,treatment2,r_assumed,baseline_mean=mean,baseline_lower=lower95,baseline_upper=upper95,baseline_status=status)
all_effects <- left_join(all_effects,all_baseline,by=c("outcome","treatment1","treatment2","r_assumed")) %>% mutate(delta=mean-baseline_mean,abs_delta=abs(delta),ci_class=case_when(lower95>0~"positive",upper95<0~"negative",TRUE~"includes_zero"),baseline_ci_class=case_when(baseline_lower>0~"positive",baseline_upper<0~"negative",TRUE~"includes_zero"),ci_changed=ci_class!=baseline_ci_class)
write_csv(all_effects,file.path(base_dir,"02b_All_Network_Contrasts.csv"))
all_summary <- all_effects %>% filter(status=="pass",baseline_status=="pass",scenario!="Full") %>% group_by(r_assumed,outcome,treatment1,treatment2) %>% summarise(n_valid=n(),min_mean=min(mean),max_mean=max(mean),max_abs_delta=max(abs_delta),most_influential=omitted_study[which.max(abs_delta)],n_ci_changed=sum(ci_changed),.groups="drop")
write_csv(all_summary,file.path(base_dir,"06_All_Network_Contrast_summary.csv"))
valid_e <- filter(effects,status=="pass",baseline_status=="pass",scenario!="Full")
valid_m <- filter(mcda,status=="pass",baseline_status=="pass",scenario!="Full",treatment==target)
es <- valid_e %>% group_by(r_assumed,outcome,comparator) %>% summarise(n_valid=n(),min_mean=min(mean),max_mean=max(mean),max_abs_delta=max(abs_delta),most_influential=omitted_study[which.max(abs_delta)],n_significance_changed=sum(significance_changed),.groups="drop")
ms <- valid_m %>% group_by(r_assumed,weight_scheme) %>% summarise(n_valid=n(),best_rank=min(rank),worst_rank=max(rank),n_rank1=sum(rank==1),min_utility=min(utility_mean),max_utility=max(utility_mean),min_P_best=min(P_best),max_P_best=max(P_best),.groups="drop")
write_csv(es,file.path(base_dir,"06_effect_summary.csv")); write_csv(ms,file.path(base_dir,"06_MCDA_summary.csv"))
writeLines(c("Non-CIE LOSO: only passing scenarios with passing baseline included in summaries.",capture.output(print(status_df,n=Inf)),capture.output(print(es,n=Inf)),capture.output(print(ms,n=Inf))),file.path(base_dir,"06_Sensitivity_Summary.txt"))

cat("\nModel output:",base_dir,"\n")

# Publication figures/tables are generated from the saved CSVs, not from new fits.
model_output_dir <- base_dir
if(isTRUE(make_publication)) {
  tryCatch(local({
# ============================================================================
# Non-CIE leave-one-study-out: publication figures and supplementary tables
# Reads existing MV-NMA / MCDA results; does NOT refit any model.
# Run with RStudio Source. Save this file as UTF-8.
# ============================================================================

# 1. User settings ------------------------------------------------------------
# Set this to the folder containing 02_NonCIE_LOSO_Effect.csv, 04_NonCIE_LOSO_MCDA.csv
# and 05_status.csv. Blank: look beside this script / in working directory,
# then select the newest complete run under the original analysis folder.
input_dir <- model_output_dir
original_output_root <- "outputs/NonCIE_LOSO_Output"
r_target <- r_main
figure_label <- "Supplementary Figure Sx"
table_effect_label <- "Supplementary Table Sx"
table_mcda_label <- "Supplementary Table Sy"
figure_font <- "sans"              # portable sans-serif; use Arial if desired
word_font <- "Times New Roman"
dpi <- 600
install_missing_packages <- TRUE
write_word_tables <- write_publication_word
make_all_contrasts_figure <- TRUE   # three extra figures (four CIE comparisons per domain)

# 2. Packages and input folder ------------------------------------------------
pkgs <- c("ggplot2", "patchwork", "dplyr", "tidyr")
if (write_word_tables) pkgs <- c(pkgs, "officer", "flextable")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) {
  if (!install_missing_packages) stop("Install R packages: ", paste(missing, collapse=", "))
  install.packages(missing, repos="https://cloud.r-project.org")
}
if (!all(vapply(pkgs, requireNamespace, logical(1), quietly=TRUE))) {
  stop("Some packages could not be installed. See the R console.")
}
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr)})

required <- c("02_NonCIE_LOSO_Effect.csv", "04_NonCIE_LOSO_MCDA.csv", "05_status.csv", "00_scenarios.csv")
complete_dir <- function(p) length(p)==1L && !is.na(p) && nzchar(p) &&
  dir.exists(p) && all(file.exists(file.path(p, required)))
script_file <- tryCatch(sys.frame(1)$ofile, error=function(e) NULL)
script_dir <- if (!is.null(script_file) && length(script_file)==1L) dirname(normalizePath(script_file, mustWork=FALSE)) else ""
if (!nzchar(input_dir)) {
  local_dirs <- unique(c(script_dir, getwd()))
  found <- local_dirs[vapply(local_dirs, complete_dir, logical(1))]
  if (length(found)) input_dir <- found[1]
  if (!nzchar(input_dir) && dir.exists(original_output_root)) {
    dirs <- unique(c(original_output_root, list.dirs(original_output_root, recursive=TRUE)))
    found <- dirs[vapply(dirs, complete_dir, logical(1))]
    if (length(found)) {
      times <- file.info(file.path(found, required[1]))$mtime
      input_dir <- found[order(times, decreasing=TRUE, na.last=TRUE)[1]]
    }
  }
  if (!nzchar(input_dir)) {
    if (!interactive()) stop("Set input_dir at the top of the script.")
    message("Choose 02_NonCIE_LOSO_Effect.csv from the desired LOSO run.")
    input_dir <- dirname(file.choose())
  }
}
if (!complete_dir(input_dir)) stop("Required CSV files not found in: ", input_dir)
input_dir <- normalizePath(input_dir, winslash="/", mustWork=TRUE)
message("Reading LOSO results from: ", input_dir)
read_input <- function(f) read.csv(file.path(input_dir,f), stringsAsFactors=FALSE,
                                  check.names=FALSE, na.strings=c("NA", ""), fileEncoding="UTF-8-BOM")
e <- read_input(required[1]); m <- read_input(required[2]); s <- read_input(required[3])
check_cols <- function(d, cols, name) {
  absent <- setdiff(cols, names(d))
  if(length(absent)) stop(name, " is missing columns: ", paste(absent,collapse=", "))
}
check_cols(e,c("scenario","omitted_study","r_assumed","status","outcome","comparator","mean","lower95","upper95","P_CIE_better","delta","significance_changed"),required[1])
check_cols(m,c("scenario","omitted_study","r_assumed","status","weight_scheme","treatment","rank","mean_rank_overall","utility_mean","utility_l95","utility_u95","P_best","w1","w2","w3","dirichlet_conc"),required[2])
check_cols(s,c("scenario","omitted_study","r_assumed","status","n_studies","reason"),required[3])
select_r <- function(d) d[!is.na(d$r_assumed) & abs(d$r_assumed-r_target)<1e-8,,drop=FALSE]
e <- select_r(e); m <- select_r(m); s <- select_r(s)
if(!nrow(s) || !nrow(e) || !nrow(m)) stop("No complete results for r = ",r_target)
if(anyNA(s$scenario) || anyDuplicated(s$scenario) || sum(s$scenario=="Full")!=1) stop("Invalid scenario IDs in status CSV.")
s <- s[order(s$scenario!="Full",s$scenario),,drop=FALSE]
scenario_ids <- s$scenario
if(length(scenario_ids)<2) stop("No leave-one-study-out scenarios were found.")
planned <- read_input(required[4])
if(anyNA(planned$scenario)||anyDuplicated(planned$scenario)||!setequal(planned$scenario,s$scenario)) stop("Run is incomplete: status CSV does not cover the planned scenarios.")
planned_omit <- planned$omitted_study[match(s$scenario,planned$scenario)]
if(!identical(as.character(planned_omit),as.character(s$omitted_study))) stop("Planned omitted-study IDs do not agree with status CSV.")
if(any(!startsWith(s$scenario[s$scenario!="Full"],"OTHER_"))) stop("Not a non-CIE LOSO run.")
if(anyNA(s$status) || s$status[s$scenario=="Full"]!="pass") stop("Baseline not validated.")
for(d in list(e,m)) {
  ix <- match(d$scenario,s$scenario)
  if(anyNA(ix)||anyNA(d$status)||any(d$status!=s$status[ix])) stop("Effect/MCDA status disagrees with model status.")
  expected_omit <- s$omitted_study[ix]
  same <- (is.na(expected_omit)&is.na(d$omitted_study)) | (!is.na(expected_omit)&!is.na(d$omitted_study)&expected_omit==d$omitted_study)
  if(anyNA(same)||any(!same)) stop("Omitted study IDs disagree across files.")
}
valid_ids <- s$scenario[s$status=="pass"]
failed_ids <- setdiff(scenario_ids,valid_ids)
if(length(failed_ids)) { warning("Non-passing scenarios shown as unavailable; excluded from numerical summaries."); print(s[s$status!="pass",,drop=FALSE]) }
e <- e[e$scenario %in% valid_ids,,drop=FALSE]; m <- m[m$scenario %in% valid_ids,,drop=FALSE]
if(length(valid_ids)<2) stop("No passing omitted-study model; inspect 05_status.csv.")
if(anyNA(s$omitted_study[s$scenario!="Full"]) || anyDuplicated(s$omitted_study[s$scenario!="Full"])) stop("Missing or duplicated omitted study IDs.")
if(anyNA(s$n_studies) || any(s$n_studies[s$scenario!="Full"] != s$n_studies[s$scenario=="Full"]-1)) stop("LOSO study counts do not equal full model minus one.")
outcomes <- c("WM","IC","CF")
comparators <- c("CON","AE","MCT","SBE")
treatments <- c("CIE","SBE","MCT","AE","CON")
weights <- c("equal","lower_CF","higher_CF","uncertain")
weight_names <- c(equal="Equal weights", lower_CF="Lower CF weight", higher_CF="Higher CF weight", uncertain="Uncertain weights")
check_grid <- function(d, expected, keys, name) {
  if (anyNA(d[,keys,drop=FALSE]) || anyDuplicated(d[,keys,drop=FALSE])) stop(name,": duplicate or missing keys.")
  got <- d[,keys,drop=FALSE]
  if(nrow(anti_join(expected,got,by=keys)) || nrow(anti_join(got,expected,by=keys))) stop(name,": incomplete or unexpected combinations.")
}
check_grid(e,expand.grid(scenario=valid_ids,outcome=outcomes,comparator=comparators,stringsAsFactors=FALSE),c("scenario","outcome","comparator"),"Effects")
check_grid(m,expand.grid(scenario=valid_ids,weight_scheme=weights,treatment=treatments,stringsAsFactors=FALSE),c("scenario","weight_scheme","treatment"),"MCDA")
check_finite <- function(d, cols) for (nm in cols) if(!is.numeric(d[[nm]]) || any(!is.finite(d[[nm]]))) stop("Non-finite or nonnumeric column: ",nm)
check_finite(e,c("mean","lower95","upper95","P_CIE_better","delta"))
check_finite(m,c("rank","mean_rank_overall","utility_mean","utility_l95","utility_u95","P_best"))
if(any(e$lower95>e$upper95)||any(m$utility_l95>m$utility_u95)||any(e$P_CIE_better<0|e$P_CIE_better>1)||any(m$P_best<0|m$P_best>1)||any(!m$rank %in% 1:5)) stop("Invalid intervals, probability or rank.")
# Confirm the original ranking convention: smaller posterior mean rank is better.
rank_check <- m %>% group_by(scenario,weight_scheme) %>% mutate(expected_rank=base::rank(mean_rank_overall,ties.method="min")) %>% ungroup()
if(any(rank_check$rank!=rank_check$expected_rank)) stop("MCDA rank column does not match the original ranking convention.")
prob_check <- m %>% group_by(scenario,weight_scheme) %>% summarise(p=sum(P_best),.groups="drop")
if(any(abs(prob_check$p-1)>1e-5)) stop("P_best does not sum to 1 within an MCDA scenario.")
for(w in weights) {
  z <- unique(m[m$weight_scheme==w,c("w1","w2","w3","dirichlet_conc")])
  if(nrow(z)!=1) stop("Weight specifications changed across scenarios: ",w)
  if(w!="uncertain" && (anyNA(z[1,1:3]) || abs(sum(unlist(z[1,1:3]))-1)>1e-6)) stop("Invalid fixed weights: ",w)
  if(w=="uncertain" && (is.na(z$dirichlet_conc)||z$dirichlet_conc<=0)) stop("Missing Dirichlet concentration.")
}

# 3. Display names, actual credible-interval changes, output path --------------
# Original study IDs are preserved in all source-data exports. These aliases
# affect display only; check them against the final manuscript bibliography.
study_alias <- c("Benzing_2019"="Benzing 2019", "Chang_2022"="Chang 2022",
  "Ji_2023"="Ji 2023", "Kavyani_2026_Handball"="Kavyani 2026",
  "Nejati_Derakhshan_2021_EXCIR"="Nejati & Derakhshan 2021",
  "Pan 2016/2019"="Pan 2016/2019", "Quan_2026"="Quan 2026",
  "SoltaniKouhbanan 2021"="Soltani Kouhbanan 2021",
  "Zhu_2025"="Zhu 2025", "Zhu_2026"="Zhu 2026")
pretty_study <- function(x) {
  a <- unname(study_alias[x]); ifelse(is.na(a),gsub("_"," ",x,fixed=TRUE),a)
}
s$study_label <- ifelse(s$scenario=="Full","Full model",pretty_study(s$omitted_study))
s$study_label[s$status!="pass"] <- paste0(s$study_label[s$status!="pass"]," [not pass]")
if(anyDuplicated(s$study_label)) stop("Two study labels are identical; update study_alias to distinguish them.")
labels_by_id <- setNames(s$study_label,s$scenario)
# Ensure files refer to the same omitted study, not just the same scenario number.
for(d in list(e,m)) {
  expected <- s$omitted_study[match(d$scenario,s$scenario)]
  same <- (is.na(expected)&is.na(d$omitted_study)) | (!is.na(expected)&!is.na(d$omitted_study)&expected==d$omitted_study)
  if(anyNA(same)||any(!same)) stop("Omitted study IDs disagree across source files.")
}
e$study_label <- unname(labels_by_id[e$scenario]); m$study_label <- unname(labels_by_id[m$scenario])
e$ci_class <- ifelse(e$lower95>0,"positive",ifelse(e$upper95<0,"negative","includes_zero"))
baseline <- e %>% filter(scenario=="Full") %>% select(outcome,comparator,base_mean=mean,base_class=ci_class)
e <- left_join(e,baseline,by=c("outcome","comparator")) %>% mutate(delta_recomputed=mean-base_mean,ci_changed=ci_class!=base_class)
if(any(abs(e$delta-e$delta_recomputed)>1e-8)) stop("Delta column does not match the full model.")
# Check the original flag, which measures excluding zero versus including zero.
flag <- (e$ci_class!="includes_zero") != (e$base_class!="includes_zero")
if(anyNA(e$significance_changed)||any(as.logical(e$significance_changed)!=flag)) stop("Credible interval flag disagrees with actual intervals.")
e$scenario_y <- factor(e$scenario,levels=rev(scenario_ids))
m$scenario_y <- factor(m$scenario,levels=rev(scenario_ids))
e$series <- factor(ifelse(e$scenario=="Full","Full model","LOSO"),levels=c("Full model","LOSO"))
output_dir <- file.path(input_dir,paste0("Publication_NonCIE_LOSO_r",r_target,"_",format(Sys.time(),"%Y%m%d_%H%M%S")))
if(!dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)) stop("Cannot create a new output directory: ",output_dir)

# 4. Academic figure style -----------------------------------------------------
cols <- c("Full model"="#64748B","LOSO"="#0D9488")
rank_cols <- c("1"="#0F766E","2"="#80C9B9","3"="#D0E9DF","4"="#F2DDB5","5"="#DFA58B")
base_theme <- theme_minimal(base_size=10,base_family=figure_font)+
  theme(plot.background=element_rect(fill="white",colour=NA),
        panel.background=element_rect(fill="white",colour=NA),
        panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
        panel.grid.major.x=element_line(colour="#E1E5E8",linewidth=.35),
        axis.text=element_text(colour="#25323A",size=9),axis.title=element_text(colour="#25323A",size=10),
        axis.title.y=element_blank(),axis.ticks=element_blank(),
        plot.title=element_text(face="bold",size=11,hjust=0),
        plot.subtitle=element_text(size=9,colour="#52616B"),
        plot.margin=margin(7,12,7,5),legend.position="bottom")
# Use a common scale for A-C; no clipping or hand-drawn intervals.
axis_spec <- function(d) {
  limits <- range(c(0,d$lower95,d$upper95)); br <- pretty(limits,n=5)
  list(limits=range(br,limits),breaks=br)
}
common_scale <- axis_spec(filter(e,comparator=="CON"))
forest <- function(dat,title,scale=axis_spec(dat),show_legend=FALSE,small=FALSE) {
  ggplot(dat,aes(y=scenario_y,x=mean,colour=series))+
    geom_hline(yintercept=length(scenario_ids)-.5,colour="#D3D9DD",linewidth=.4)+
    geom_vline(xintercept=0,linetype="dashed",colour="#67727C",linewidth=.5)+
    geom_segment(aes(x=lower95,xend=upper95,yend=scenario_y),linewidth=.8,lineend="round")+
    geom_point(size=2.6)+
    scale_colour_manual(values=cols,drop=FALSE)+
    scale_y_discrete(labels=labels_by_id,drop=FALSE)+
    scale_x_continuous(breaks=scale$breaks,limits=scale$limits,expand=expansion(mult=.045))+
    labs(title=title,x="SMD (95% CrI)",colour=NULL)+base_theme+
    theme(legend.position=if(show_legend) "bottom" else "none",
          axis.text.y=element_text(size=if(small) 7.1 else 9))
}
pA <- forest(filter(e,outcome=="WM",comparator=="CON"),"A  Working memory",common_scale)
pB <- forest(filter(e,outcome=="IC",comparator=="CON"),"B  Inhibitory control",common_scale)
pC <- forest(filter(e,outcome=="CF",comparator=="CON"),"C  Cognitive flexibility",common_scale)
heat <- m %>% filter(weight_scheme=="equal") %>% mutate(treatment=factor(treatment,levels=treatments),rank_fill=factor(rank,levels=1:5),ink=ifelse(rank==1,"white","#25342F"))
pD <- ggplot(heat,aes(x=treatment,y=scenario_y,fill=rank_fill))+
  geom_tile(width=.95,height=.91,colour="white",linewidth=.35)+
  geom_text(aes(label=rank,colour=ink),size=3.6,family=figure_font,fontface="plain")+
  scale_colour_identity()+scale_fill_manual(values=rank_cols,drop=FALSE)+
  scale_x_discrete(position="top",expand=expansion(add=.15))+
  scale_y_discrete(labels=labels_by_id,drop=FALSE)+
  labs(title="D  MCDA ranking stability",subtitle="Equal weights",x=NULL,y=NULL,fill="Rank")+
  base_theme+theme(panel.grid=element_blank(),legend.position="none",axis.text.x=element_text(face="bold"))
# A-C use the same axis and the same scenario order; D uses exported MCDA ranks.
fig <- (pA | pB) / (pC | pD) + plot_layout(widths=c(1,1)) +
  plot_annotation(caption="A-C: CIE versus CON. Blue-gray: full model; teal: one non-CIE study omitted. D: rank 1 = best; rank 5 = worst. Blank rows: not pass.",
    theme=theme(plot.caption=element_text(family=figure_font,size=9,hjust=0,colour="#42515C"),plot.margin=margin(8,12,8,12)))

save_figure <- function(p,stem,w,h) {
  # Vector PDF + lossless 600-dpi PNG + TIFF. No rasterized PDF fallback.
  pdf_device <- if(capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggsave(file.path(output_dir,paste0(stem,".pdf")),plot=p,device=pdf_device,width=w,height=h,units="in",bg="white")
  ggsave(file.path(output_dir,paste0(stem,".png")),plot=p,width=w,height=h,units="in",dpi=dpi,bg="white")
  ggsave(file.path(output_dir,paste0(stem,".tiff")),plot=p,width=w,height=h,units="in",dpi=dpi,compression="lzw",bg="white")
}
fig_h <- max(8.7,2*(.26*length(scenario_ids)+1.35))
save_figure(fig,"Figure_Sx_NonCIE_LOSO",14.5,fig_h)
# Extra compact figure: posterior P(best) for CIE under all four weight schemes.
# Full-model probability is a separate blue-gray point, not a confidence interval.
prob <- m %>% filter(treatment=="CIE") %>% mutate(weight_label=factor(weight_scheme,levels=weights,labels=unname(weight_names[weights])),series=factor(ifelse(scenario=="Full","Full model","LOSO"),levels=c("Full model","LOSO")))
prob_full <- prob %>% filter(scenario=="Full")
prob_fig <- ggplot(prob,aes(x=100*P_best,y=scenario_y,colour=series))+
  geom_vline(data=prob_full,aes(xintercept=100*P_best),linetype="dashed",colour="#64748B",linewidth=.45)+
  geom_point(size=2.3)+facet_wrap(~weight_label,nrow=1)+
  scale_y_discrete(labels=labels_by_id,drop=FALSE)+scale_colour_manual(values=cols,guide="none")+
  scale_x_continuous(limits=c(0,100),breaks=seq(0,100,25))+
  labs(x="Posterior probability of CIE being best (%)",y=NULL,caption="Dashed line: full model. Blank rows labelled [not pass] are excluded from summaries.")+base_theme+
  theme(strip.text=element_text(face="bold"),plot.caption=element_text(hjust=0,size=8))
save_figure(prob_fig,"Figure_Sy_NonCIE_Pbest",13,max(5,.25*length(scenario_ids)+1.7))
if(make_all_contrasts_figure) {
  # One panel for each outcome and each comparator (same scale throughout).
  # Useful for showing CF comparisons whose credible-interval class changes.
  all_scale <- axis_spec(e)
  ps <- lapply(outcomes,function(o) lapply(comparators,function(b) forest(filter(e,outcome==o,comparator==b),paste(o,"| CIE vs",b),all_scale,small=TRUE)))
  ps <- unlist(ps,recursive=FALSE)
  for(j in seq_along(outcomes)) {
    allfig <- wrap_plots(ps[((j-1)*length(comparators)+1):(j*length(comparators))],ncol=2,byrow=TRUE)+plot_annotation(caption="Blue-gray: full model; teal: one non-CIE study omitted. Blank rows labelled [not pass] are not interpreted.",theme=theme(plot.caption=element_text(family=figure_font,size=9,hjust=0)))
    save_figure(allfig,paste0("Figure_Sx_extra_CIE_Contrasts_",outcomes[j]),14.5,fig_h)
  }
}

# 5. Supplementary tables: reproducible values and editable Word --------------
num <- function(x,d=2) formatC(ifelse(abs(x)<.5*10^-d,0,x),format="f",digits=d)
interval <- function(a,b,c,d=2) paste0(num(a,d)," (",num(b,d),", ",num(c,d),")")
range_fmt <- function(x,d=3) paste0(num(min(x),d)," to ",num(max(x),d))
# Table 1: one row per scenario and comparator (92 rows if 22 omissions). [a] indicates
# a change in credible interval classification relative to the full model.
t1 <- e %>% mutate(effect_ci=paste0(interval(mean,lower95,upper95),ifelse(ci_changed & scenario!="Full"," [a]","")),
                      outcome=factor(outcome,levels=outcomes)) %>%
  select(scenario,study_label,comparator,outcome,effect_ci) %>%
  pivot_wider(names_from=outcome,values_from=effect_ci) %>%
  arrange(match(comparator,comparators),match(scenario,scenario_ids))
t1 <- expand.grid(scenario=scenario_ids,comparator=comparators,stringsAsFactors=FALSE) %>% left_join(t1 %>% select(-study_label),by=c("scenario","comparator")) %>% mutate(study_label=unname(labels_by_id[scenario]),across(all_of(outcomes),~replace_na(.x,"Not available"))) %>% arrange(match(comparator,comparators),match(scenario,scenario_ids))
t1csv <- t1 %>% transmute(Scenario=scenario,`Omitted study`=study_label,Comparison=paste("CIE vs",comparator),
  `WM SMD (95% CrI)`=WM,`IC SMD (95% CrI)`=IC,`CF SMD (95% CrI)`=CF)
# Table 2: summary for each weighting scheme and scenario-level detail.
mc <- m %>% filter(treatment=="CIE")
weight_description <- function(w) {
  z <- mc[mc$weight_scheme==w & mc$scenario=="Full",,drop=FALSE]
  if(w=="uncertain") paste0("Dirichlet (concentration ",num(z$dirichlet_conc,0),")")
  else paste0("WM/IC/CF: ",paste(num(c(z$w1,z$w2,z$w3),if(w=="equal") 3 else 2),collapse=" / "))
}
t2sum <- bind_rows(lapply(weights,function(w) {
  f <- filter(mc,weight_scheme==w,scenario=="Full"); x <- filter(mc,weight_scheme==w,scenario!="Full")
  data.frame(`Weighting scheme`=unname(weight_names[w]),`Full utility`=num(f$utility_mean,3),
    `LOSO utility range`=range_fmt(x$utility_mean,3),`Full P(best), %`=num(100*f$P_best,2),
    `LOSO P(best), %`=range_fmt(100*x$P_best,2),`LOSO rank range`=paste(min(x$rank),max(x$rank),sep="-"),
    `Rank 1, n/N`=paste0(sum(x$rank==1),"/",nrow(x)),`Valid, n/N`=paste0(nrow(x),"/",length(scenario_ids)-1L),check.names=FALSE)
}))
rank_wide <- m %>% select(scenario,weight_scheme,treatment,rank) %>% pivot_wider(names_from=treatment,values_from=rank)
t2detail <- mc %>% select(scenario,study_label,weight_scheme,utility_mean,utility_l95,utility_u95,P_best) %>%
  left_join(rank_wide,by=c("scenario","weight_scheme")) %>%
  arrange(match(weight_scheme,weights),match(scenario,scenario_ids)) %>%
  transmute(Scenario=scenario,`Weighting scheme`=unname(weight_names[weight_scheme]),`Omitted study`=study_label,
    `CIE utility (95% CrI)`=interval(utility_mean,utility_l95,utility_u95,3),`P(best), %`=num(100*P_best,2),CIE,SBE,MCT,AE,CON)
# Keep all planned scenarios in detail tables, including unestimated/nonpassing rows.
t2detail <- expand.grid(Scenario=scenario_ids,`Weighting scheme`=unname(weight_names[weights]),stringsAsFactors=FALSE) %>% left_join(t2detail %>% select(-`Omitted study`),by=c("Scenario","Weighting scheme")) %>% mutate(`Omitted study`=unname(labels_by_id[Scenario])) %>% select(Scenario,`Weighting scheme`,`Omitted study`,everything()) %>% arrange(match(`Weighting scheme`,unname(weight_names[weights])),match(Scenario,scenario_ids))
write.csv(t1csv,file.path(output_dir,"Table_Sx_Effects.csv"),row.names=FALSE,na="")
write.csv(t2sum,file.path(output_dir,"Table_Sy_MCDA_Summary.csv"),row.names=FALSE,na="")
write.csv(t2detail,file.path(output_dir,"Table_Sy_MCDA_Scenario_Detail.csv"),row.names=FALSE,na="")
# Machine-readable exact values retained separately: no rounding.
write.csv(e %>% select(-scenario_y,-series),file.path(output_dir,"Source_Data_Effects.csv"),row.names=FALSE,na="")
write.csv(m %>% select(-scenario_y),file.path(output_dir,"Source_Data_MCDA.csv"),row.names=FALSE,na="")
write.csv(s,file.path(output_dir,"Source_Data_Model_Status.csv"),row.names=FALSE,na="")
write.csv(e %>% filter(comparator=="CON",scenario!="Full") %>% select(scenario,omitted_study,outcome,mean,lower95,upper95,delta_recomputed,ci_class,ci_changed),file.path(output_dir,"CIE_vs_CON_Influence.csv"),row.names=FALSE,na="")
write.csv(mc %>% filter(scenario!="Full") %>% select(scenario,omitted_study,weight_scheme,utility_mean,rank,P_best,rank_change,utility_change,P_best_change),file.path(output_dir,"CIE_MCDA_Influence.csv"),row.names=FALSE,na="")
write.csv(e %>% filter(ci_changed,scenario!="Full") %>% select(scenario,omitted_study,outcome,comparator,mean,lower95,upper95,base_class,ci_class,delta_recomputed),file.path(output_dir,"Source_Data_CrI_Changes.csv"),row.names=FALSE,na="")

if(write_word_tables) {
  # Native editable Word tables, not screenshots. Three horizontal rules;
  # no vertical gridlines. Landscape pages keep all outcome columns readable.
  new_doc <- function() {
    doc <- officer::read_docx()
    officer::body_set_default_section(doc,officer::prop_section(
      page_size=officer::page_size(orient="landscape",width=8.27,height=11.69),
      page_margins=officer::page_mar(top=.55,bottom=.55,left=.65,right=.65)))
  }
  add_text <- function(doc,txt,size=10,bold=FALSE) officer::body_add_fpar(doc,
    officer::fpar(officer::ftext(txt,prop=officer::fp_text(font.family=word_font,font.size=size,bold=bold))))
  academic_table <- function(d,widths,full_rows=integer(0),font_size=10) {
    ft <- flextable::flextable(d)
    ft <- flextable::border_remove(ft)
    top_rule <- officer::fp_border(color="#25323A",width=1.1)
    mid_rule <- officer::fp_border(color="#25323A",width=.6)
    ft <- flextable::hline_top(ft,border=top_rule,part="header")
    ft <- flextable::hline_bottom(ft,border=mid_rule,part="header")
    ft <- flextable::hline_bottom(ft,border=top_rule,part="body")
    ft <- flextable::font(ft,fontname=word_font,part="all")
    ft <- flextable::fontsize(ft,size=font_size,part="all")
    ft <- flextable::bold(ft,bold=TRUE,part="header")
    ft <- flextable::align(ft,align="center",part="all")
    ft <- flextable::align(ft,j=1,align="left",part="all")
    ft <- flextable::valign(ft,valign="center",part="all")
    ft <- flextable::padding(ft,padding.top=2,padding.bottom=2,padding.left=4,padding.right=4,part="all")
    if(length(full_rows)) ft <- flextable::bold(ft,i=full_rows,bold=TRUE,part="body")
    ft <- flextable::width(ft,j=seq_along(widths),width=widths)
    # Compatible with flextable releases that do not accept repeat_headers.
    flextable::set_table_properties(ft,layout="fixed",align="center",opts_word=list(split=FALSE))
  }
  add_ft <- function(doc,ft) flextable::body_add_flextable(doc,value=ft)
  doc <- new_doc()
  for(j in seq_along(comparators)) {
    if(j>1) doc <- officer::body_add_break(doc)
    doc <- add_text(doc,paste0(table_effect_label,". Non-CIE study exclusion: CIE treatment effects",if(j>1) " (continued)" else ""),12,TRUE)
    b <- comparators[j]; x <- filter(t1,comparator==b)
    doc <- add_text(doc,paste("CIE vs",b),11,TRUE)
    dd <- x %>% transmute(`Omitted study`=study_label,`WM SMD (95% CrI)`=WM,`IC SMD (95% CrI)`=IC,`CF SMD (95% CrI)`=CF)
    doc <- add_ft(doc,academic_table(dd,c(2.60,2.38,2.38,2.38),which(x$scenario=="Full")))
    doc <- add_text(doc,"[a] Credible-interval classification relative to zero changed from the full model.",9)
    doc <- add_text(doc,paste0("Note: r = ",r_target,". SMD, standardized mean difference; CrI, credible interval; WM, working memory; IC, inhibitory control; CF, cognitive flexibility."),9)
  }
  print(doc,target=file.path(output_dir,"Table_Sx_Effects.docx"))
  doc <- new_doc()
  doc <- add_text(doc,paste0(table_mcda_label,". Robustness of MCDA rankings across leave-one-study-out scenarios"),12,TRUE)
  doc <- add_text(doc,"Panel A. Summary across omitted-study scenarios",11,TRUE)
  doc <- add_ft(doc,academic_table(t2sum,c(1.50,1.00,1.45,1.15,1.45,1.05,1.10,1.10),font_size=9.0))
  doc <- add_text(doc,paste0("Ranges exclude the full model and non-passing scenarios. Valid omissions: ",length(valid_ids)-1,"/",length(scenario_ids)-1,". P(best) is the posterior probability of being the best intervention; rank is ordered by posterior mean rank (1 = best)."),9)
  for(j in seq_along(weights)) {
    # Separate page for each detailed weighting scheme to avoid split tables.
    doc <- officer::body_add_break(doc)
    w <- weights[j]; x <- filter(t2detail,`Weighting scheme`==unname(weight_names[w]))
    doc <- add_text(doc,paste0(table_mcda_label," (continued). Panel ",LETTERS[j+1],". ",weight_names[w]),12,TRUE)
    doc <- add_text(doc,weight_description(w),10)
    dd <- x %>% select(-Scenario,-`Weighting scheme`)
    doc <- add_ft(doc,academic_table(dd,c(2.45,2.35,1.20,.72,.72,.72,.72,.72),which(x$Scenario=="Full")))
    doc <- add_text(doc,"The five intervention columns are MCDA ranks, not utility scores. Utility intervals are 95% posterior credible intervals. Full model is shown in bold.",9)
  }
  print(doc,target=file.path(output_dir,"Table_Sy_MCDA.docx"))
}

# 6. Captions, validation record and provenance --------------------------------
n_omit <- length(scenario_ids)-1L
n_changes <- sum(e$ci_changed & e$scenario!="Full")
caption_text <- c(
  paste0(figure_label,". Leave-one-study-out sensitivity analysis excluding studies without a CIE arm."),
  paste0("Panels A-C show posterior mean standardized mean differences (SMDs) and 95% credible intervals (CrIs) for CIE versus CON in working memory, inhibitory control, and cognitive flexibility, respectively. The full model and each of ",n_omit," planned omitted-study scenarios are shown. Non-passing models are labelled and not interpreted. Panel D shows MCDA ranks under equal weighting of the three outcomes (1 = best; 5 = worst). The vertical dashed line indicates no difference (SMD = 0). All analyses use r = ",r_target,". Rankings are derived from posterior mean ranks, rather than ranks of mean utilities."),
  "",paste0(table_effect_label,". Posterior mean SMDs and 95% CrIs for all CIE comparisons, with the full model and each omitted-study scenario. [a] indicates a change in credible-interval classification relative to zero."),
  "",paste0(table_mcda_label,". Summary and scenario-level MCDA results under four weighting schemes. P(best) is the posterior probability of being the best intervention. Ranges exclude the full model and non-passing models."),
  "Abbreviations: WM, working memory; IC, inhibitory control; CF, cognitive flexibility; CIE, cognitively engaging exercise; CON, control; MCDA, multi-criteria decision analysis; LOSO, leave-one-study-out. Verify all intervention abbreviations against the manuscript.")
writeLines(caption_text,file.path(output_dir,"Figure_and_Table_Captions.txt"),useBytes=TRUE)
validation <- c(paste("Input directory:",input_dir),paste("Assumed correlation r:",r_target),paste("Scenarios including full model:",length(scenario_ids)),paste("LOSO scenarios:",n_omit),paste("Passing omissions:",length(valid_ids)-1),paste("Non-passing omissions:",length(failed_ids)),paste("All status records pass:",all(s$status=="pass")),paste("Effect rows:",nrow(e)),paste("MCDA rows:",nrow(m)),paste("Table 1 rows:",nrow(t1)),paste("Table 2 detail rows:",nrow(t2detail)),paste("CrI classification changes:",n_changes),"Ranks checked against posterior mean ranks; posterior best probabilities checked to sum to 1.","Publication stage: no models were refitted. Status was read from the analysis output, not independently recomputed.","MD5 of original input CSVs:",capture.output(print(tools::md5sum(file.path(input_dir,required)))),"",capture.output(sessionInfo()))
writeLines(validation,file.path(output_dir,"Publication_Validation.txt"))
message("\nFinished. Publication files saved to:\n",normalizePath(output_dir,winslash="/"))
print(t2sum,row.names=FALSE)

  }),error=function(err) {
    msg <- paste("Model results saved; publication export failed:",conditionMessage(err))
    writeLines(msg,file.path(model_output_dir,"Publication_ERROR.txt"))
    stop(msg,"\nRun NonCIE_LOSO_Publication.R separately after fixing the export problem.",call.=FALSE)
  })
}
