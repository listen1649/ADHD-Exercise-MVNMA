# =====================================================================
# Age-only Bayesian arm-based multivariate network meta-regression
# Adapted from MVNMA_20261130.Rmd: main model and “更严格meta回归”.
# Standalone: no need to run the original Rmd or MCDA.
# WM / IC / CF jointly fitted, outcome-specific common interaction.
# Save this script as UTF-8. Requires installed JAGS 4.x and R packages.
# =====================================================================

# 0. USER SETTINGS — 修改这里即可
file_path <- "META.txt"
out_dir <- "outputs/Age_metareg"
age_source <- "csv"      # "csv": separate age table; "meta": numeric cov_Age in META.txt
age_file <- "Age_covariate_review.csv"
age_col <- "cov_Age"
AGE_DATA_CONFIRMED <- TRUE  # 核实年龄数据后改 TRUE；禁止未经确认的年龄自动用于正式分析
out_names <- c("WM", "IC", "CF")
refTrtName <- "CON"
r_values <- c(0.5)        # sensitivity: c(0.3, 0.5, 0.7)
reference_age <- 9         # report predicted relative effects at 9 years
beta_prior_prec <- 1      # same prior as original, on standardized age scale
adapt <- 2000L
burnin <- 20000L
n.iter <- 60000L
thin <- 5L
chains <- 3L
master_seed <- 2025L
min_studies <- 10L
use_hedges_small_sample <- TRUE
use_hedges_sd_variance <- TRUE

pkgs <- c("rjags", "coda", "dplyr", "tibble", "posterior", "ggplot2", "openxlsx")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing_pkgs)) stop("Install R packages first: ", paste(missing_pkgs, collapse=", "))
suppressPackageStartupMessages({library(dplyr); library(tibble); library(ggplot2)})
stopifnot(length(out_names)==3L, !anyDuplicated(out_names), chains>=2L,
          all(r_values > -1/(length(out_names)-1) & r_values < 1),
          adapt>0, burnin>0, n.iter>=thin, thin>0, beta_prior_prec>0,
          is.finite(reference_age))
if (!isTRUE(AGE_DATA_CONFIRMED)) stop("请核对年龄数据（包括暂定值和缺失值），确认后将 AGE_DATA_CONFIRMED 改为 TRUE。")
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
base_dir <- out_dir
save_csv <- function(x, name) write.csv(x, file.path(out_dir, name), row.names=FALSE, na="", fileEncoding="UTF-8")
K <- length(out_names)
out_mean_cols <- paste0("mean_", out_names)
out_sd_cols <- paste0("sd_", out_names)
out_n_cols <- paste0("n_", out_names)
num_cols <- c(out_mean_cols, out_sd_cols, out_n_cols)

# 1. Read META.txt (same arm-level schema as original)
raw <- read.delim(file_path, check.names=FALSE, stringsAsFactors=FALSE,
                  na.strings=c("", "NA", "NR", "N/A"), fileEncoding="UTF-8-BOM")
names(raw) <- trimws(names(raw))
if (anyDuplicated(names(raw))) stop("Duplicate column names in META.txt")
missing_cols <- setdiff(c("study","treat",num_cols), names(raw))
if (length(missing_cols)) stop("Missing columns: ", paste(missing_cols, collapse=", "))
raw$study <- trimws(as.character(raw$study))
raw$treat <- toupper(trimws(as.character(raw$treat)))
if (anyNA(raw$study) || anyNA(raw$treat) || any(!nzchar(raw$study)) || any(!nzchar(raw$treat))) stop("Missing study/treat ID")
raw$.row_id <- seq_len(nrow(raw))
strict_num <- function(x, label) {
  s <- trimws(as.character(x))
  s <- gsub("[\u2212\u2013\u2014]", "-", s)
  s <- gsub("\u00A0", "", s, fixed=TRUE)
  s[s %in% c("", "NA", "NR", "N/A")] <- NA_character_
  z <- suppressWarnings(as.numeric(s))
  if (any(!is.na(s) & !is.finite(z))) stop(label, ": invalid number(s): ", paste(unique(s[!is.na(s)&!is.finite(z)]), collapse=" / "))
  z
}

# 2. Age is a STUDY-level continuous covariate; no range midpoint imputation.
if (age_source == "meta") {
  if (!age_col %in% names(raw)) stop("META.txt lacks ", age_col)
  age_raw <- raw[, c("study",age_col)]
} else if (age_source == "csv") {
  age_raw <- read.csv(age_file, check.names=FALSE, stringsAsFactors=FALSE,
                      na.strings=c("", "NA", "NR", "N/A"), fileEncoding="UTF-8-BOM")
  if (!all(c("study", age_col) %in% names(age_raw))) stop("Age file must contain study and ", age_col)
  age_raw$study <- trimws(as.character(age_raw$study))
  if (anyNA(age_raw$study) || anyDuplicated(age_raw$study)) stop("Age CSV must have one row per study")
  extra <- setdiff(age_raw$study, unique(raw$study))
  unmatched <- setdiff(unique(raw$study), age_raw$study)
  if (length(extra)) warning("Age table IDs absent in META.txt: ", paste(extra,collapse=", "))
  if (length(unmatched)) stop("META study IDs not matched to age file: ", paste(unmatched,collapse=", "), ". Add explicit NA rows if age unavailable; do not fuzzy-match.")
} else stop("age_source must be csv or meta")
age_raw$mean_age <- strict_num(age_raw[[age_col]], age_col)
if (any(age_raw$mean_age<=0 | age_raw$mean_age>120, na.rm=TRUE)) stop("Age out of valid range")
age_tab <- age_raw %>% group_by(study) %>% summarise(mean_age={
  v <- unique(na.omit(mean_age));
  if (length(v)>1L) stop("Different ages in the same study: ", first(study))
  if (length(v)) as.numeric(v[1]) else NA_real_
}, .groups="drop")
full_ids <- unique(raw$study)
age_audit <- tibble(study=full_ids) %>% left_join(age_tab,by="study") %>%
  mutate(Included=!is.na(mean_age), Reason=ifelse(Included,"Age available","Age missing; complete-case exclusion"))
save_csv(age_audit, "Age_study_audit.csv")
if (sum(age_audit$Included)<min_studies) stop("Fewer than ", min_studies," complete-case studies")
age_center <- mean(age_audit$mean_age, na.rm=TRUE)
age_scale <- sd(age_audit$mean_age, na.rm=TRUE)
if (!is.finite(age_scale) || age_scale<=0) stop("No variation in age")
# Z-score preserves original continuous-covariate prior. Report beta per YEAR too.
age_audit$age_z <- (age_audit$mean_age-age_center)/age_scale
save_csv(age_audit, "Age_study_audit.csv")
raw <- raw %>% filter(study %in% age_audit$study[age_audit$Included])
for (nm in num_cols) raw[[nm]] <- strict_num(raw[[nm]], nm)
# Do not use partial outcome records; missing mean+SD may have an arm N recorded.
for (k in seq_len(K)) {
  m <- raw[[out_mean_cols[k]]]; s <- raw[[out_sd_cols[k]]]; n <- raw[[out_n_cols[k]]]
  invalid <- (!is.na(s)&s<0) | (!is.na(m)&(is.na(s)|is.na(n)|n<=1)) | (is.na(m)&!is.na(s))
  if (any(invalid)) stop("Incomplete/invalid outcome arm: ",out_names[k],"; ",paste(raw$study[invalid],raw$treat[invalid],collapse="; "))
  raw[[out_n_cols[k]]][is.na(m)] <- NA_real_
}
trt_names <- c(refTrtName,sort(setdiff(unique(raw$treat),refTrtName)))
if (!refTrtName %in% raw$treat || length(trt_names)<2L) stop("Reference treatment missing or no active treatment")
Ntreat <- length(trt_names); refTrtIdx <- 1L
trtmap <- setNames(seq_along(trt_names),trt_names)

# 3. Original pooling / standardization / Hedges J functions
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


dup_audit <- raw %>% count(study,treat,name="n_rows") %>% filter(n_rows>1)
save_csv(dup_audit,"Duplicate_arms_audit.csv")
if (nrow(dup_audit)) warning("Duplicate study+treatment arms are pooled as in original; verify independent arms, not duplicate publications.")
raw <- collapse_dup_arms(raw,out_mean_cols,out_sd_cols,out_n_cols)
raw2 <- raw %>% group_by(study) %>% arrange(desc(treat==refTrtName),.arm_order,.by_group=TRUE) %>% mutate(.arm_in_study=row_number()) %>% ungroup()
if (any(table(raw2$study)<2L)) stop("Study with fewer than 2 distinct treatment arms")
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


save_csv(raw2 %>% select(study,treat,starts_with(".hedges_df_"),starts_with(".hedges_J_")),"Hedges_J_audit.csv")
safe_solve <- function(M) {
  if (any(!is.finite(M))) stop("Non-finite within-study covariance")
  if (min(eigen(M,symmetric=TRUE,only.values=TRUE)$values)<=0) stop("Non-positive-definite within-study covariance")
  solve(M)
}
studies_cov <- unique(raw2$study)
cov_x <- age_audit$age_z[match(studies_cov,age_audit$study)]
stopifnot(all(is.finite(cov_x)))

# 4. Outcome-specific support and rank audit, without treating arms as independent studies.
# Rows of X are within-study contrasts; rank diagnoses direct-likelihood identification.
support_list <- list(); direct_list <- list()
for (k in seq_len(K)) {
  X <- matrix(numeric(0),nrow=0,ncol=Ntreat)
  records <- list(); pairs <- list()
  for (st in studies_cov) {
    sub <- raw2[raw2$study==st,,drop=FALSE]
    valid <- is.finite(sub[[out_mean_cols[k]]]) & is.finite(sub[[out_sd_cols[k]]]) & is.finite(sub[[out_n_cols[k]]]) & sub[[out_n_cols[k]]]>1
    ts <- sub$treat[valid]
    if (length(ts)<2L) next
    age <- age_audit$mean_age[match(st,age_audit$study)]
    z <- (age-age_center)/age_scale
    active <- refTrtName %in% ts && any(ts!=refTrtName)
    records[[length(records)+1L]] <- data.frame(study=st,mean_age=age,direct_ref_active=active)
    for (j in 2:length(ts)) {
      x <- as.numeric(trt_names[-1]==ts[j])-as.numeric(trt_names[-1]==ts[1])
      X <- rbind(X,c(x,z*((ts[j]!=refTrtName)-(ts[1]!=refTrtName))))
    }
    comb <- combn(sort(ts),2)
    pairs[[length(pairs)+1L]] <- data.frame(Outcome=out_names[k],study=st,Comparison=apply(comb,2,paste,collapse=" vs "),mean_age=age)
  }
  if (!length(records)) stop("No outcome contrasts for ",out_names[k])
  dd <- bind_rows(records); direct <- dd$mean_age[dd$direct_ref_active]
  support_list[[k]] <- data.frame(Outcome=out_names[k],N_studies=nrow(dd),N_direct_CON=length(direct),
      Mean_age=mean(dd$mean_age),SD_age=sd(dd$mean_age),Min_age=min(dd$mean_age),Max_age=max(dd$mean_age),
      N_age_ge12=sum(dd$mean_age>=12),Direct_age_min=if(length(direct))min(direct)else NA_real_,
      Direct_age_max=if(length(direct))max(direct)else NA_real_,Design_rank=qr(X)$rank,Design_columns=ncol(X),
      Interpretation=if(qr(X)$rank<ncol(X))"Rank deficient: do not interpret as data-identified" else if(nrow(dd)<10)"Sparse: exploratory" else "Exploratory; verify overlap")
  direct_list[[k]] <- bind_rows(pairs)
}
support <- bind_rows(support_list); direct_ages <- bind_rows(direct_list)
save_csv(support,"Age_outcome_support.csv"); save_csv(direct_ages,"Age_by_direct_comparison.csv")
print(support)
if (any(support$Design_rank<support$Design_columns)) stop("Age model rank deficient for at least one outcome; see Age_outcome_support.csv. Do not fit a prior-driven age coefficient.")
if (any(support$N_studies<10)) warning("Some outcomes have fewer than 10 studies; interpret cautiously.")
if (any(reference_age<support$Min_age | reference_age>support$Max_age)) warning("Reference age is outside observed range for an outcome.")

# 5. Original JAGS model (only added deterministic Sigma/tau2 nodes)
jags_model_metareg <- "
model{

  for (k in 1:K){
    zero[k] <- 0
  }

  # ----------------------------------------------------------
  # Basic treatment effects anchored at reference treatment
  # ----------------------------------------------------------
  for (t in 1:Ntreat){
    for (k in 1:K){
      d_raw[t,k] ~ dnorm(0, 1.0E-4)
      d[t,k] <- d_raw[t,k] - d_raw[refTrt,k]
    }
  }

  # ----------------------------------------------------------
  # Covariate × active treatment interaction
  # beta[k] = change in active treatment effect per 1 unit increase in cov_x
  # ----------------------------------------------------------
  for (k in 1:K){
    beta[k] ~ dnorm(0, beta_prior_prec)
  }

  # ----------------------------------------------------------
  # Study-specific baselines
  # ----------------------------------------------------------
  for (i in 1:Nstudy){
    for (k in 1:K){
      mu[i,k] ~ dnorm(0, 1.0E-4)
    }
  }

  # ----------------------------------------------------------
  # Between-study covariance across outcomes
  # ----------------------------------------------------------
  for (k in 1:K){
    for (j in 1:K){
      R[k,j] <- equals(k,j) * 0.1
    }
  }

  Prec ~ dwish(R, K+1)
  Sigma[1:K,1:K] <- inverse(Prec[1:K,1:K])
  for (k in 1:K) { tau2[k] <- Sigma[k,k] }

  # ----------------------------------------------------------
  # Arm-based multivariate NMA likelihood
  # ----------------------------------------------------------
  for (i in 1:Nstudy){

    # baseline arm
    for (k in 1:K){
      delta[i,1,k] <- 0
      w[i,1,k] <- 0
      sw[i,1,k] <- 0
    }

    # active indicator for baseline arm
    active_base[i] <- 1 - equals(treat[i,1], refTrt)

    # baseline-arm treatment effect
    # IMPORTANT: define it once outside the a-loop
    for (k in 1:K){
      trt_eff_base[i,k] <-
        d[treat[i,1],k] + beta[k] * cov_x[i] * active_base[i]
    }

    # non-baseline arms
    for (a in 2:na[i]){

      scale_multi[i,a] <- 2 * (a - 1) / a

      # multivariate random effects across outcomes
      u_raw[i,a,1:K] ~ dmnorm(zero[1:K], Prec)

      # active indicator for current arm
      active_arm[i,a] <- 1 - equals(treat[i,a], refTrt)

      for (k in 1:K){

        # current-arm treatment effect
        trt_eff_arm[i,a,k] <-
          d[treat[i,a],k] + beta[k] * cov_x[i] * active_arm[i,a]

        # within-study relative effect
        basic[i,a,k] <- trt_eff_arm[i,a,k] - trt_eff_base[i,k]

        # multi-arm correction
        sw[i,a,k] <- sum(w[i,1:(a-1),k]) / (a-1)

        u[i,a,k] <- u_raw[i,a,k] / sqrt(scale_multi[i,a])

        delta[i,a,k] <- basic[i,a,k] + sw[i,a,k] + u[i,a,k]

        w[i,a,k] <- delta[i,a,k] - basic[i,a,k]
      }
    }

    # observation model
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
build_jags_data_metareg <- function(raw2_sub, cov_x, r_now) {
  
  studies_sub <- unique(raw2_sub$study)
  Nstudy_sub <- length(studies_sub)
  
  arms_by_study_sub <- raw2_sub %>%
    group_by(study) %>%
    summarise(narm = n(), .groups = "drop")
  
  maxA_sub <- max(arms_by_study_sub$narm)
  
  y_sub <- array(NA_real_, dim = c(Nstudy_sub, maxA_sub, K))
  treat_mat_sub <- matrix(NA_integer_, nrow = Nstudy_sub, ncol = maxA_sub)
  na_sub <- integer(Nstudy_sub)
  
  WPrec_sub <- array(0, dim = c(Nstudy_sub, maxA_sub, K, K))
  prec_tight_sub <- array(1e6, dim = c(Nstudy_sub, maxA_sub, K))
  
  for (i in seq_along(studies_sub)) {
    
    st <- studies_sub[i]
    df <- raw2_sub %>% filter(study == st)
    na_sub[i] <- nrow(df)
    
    for (a in 1:na_sub[i]) {
      
      treat_mat_sub[i, a] <- trtmap[[df$treat[a]]]
      
      m_vec <- as.numeric(df[a, out_mean_cols])
      sd_vec <- as.numeric(df[a, out_sd_cols])
      n_vec <- as.numeric(df[a, out_n_cols])
      
      y_sub[i, a, ] <- m_vec
      
      var_vec <- rep(1e6, K)
      obs_idx <- which(is.finite(m_vec) & is.finite(sd_vec) & is.finite(n_vec) & n_vec > 1)
      
      if (length(obs_idx) > 0) {
        var_vec[obs_idx] <- pmax((sd_vec[obs_idx]^2) / n_vec[obs_idx], 1e-10)
      }
      var_vec <- add_hedges_sampling_variance(var_vec, df, a)
      
      WVar <- diag(var_vec)
      
      if (length(obs_idx) >= 2) {
        for (p in 1:(length(obs_idx) - 1)) {
          for (q in (p + 1):length(obs_idx)) {
            k1 <- obs_idx[p]
            k2 <- obs_idx[q]
            cov12 <- r_now * sqrt(var_vec[k1] * var_vec[k2])
            WVar[k1, k2] <- cov12
            WVar[k2, k1] <- cov12
          }
        }
      }
      
      WPrec_sub[i, a, , ] <- safe_solve(WVar)
    }
  }
  
  list(
    Nstudy = Nstudy_sub,
    na = na_sub,
    Ntreat = Ntreat,
    K = K,
    treat = treat_mat_sub,
    y = y_sub,
    refTrt = refTrtIdx,
    WPrec = WPrec_sub,
    prec_tight = prec_tight_sub,
    cov_x = cov_x,
    beta_prior_prec = beta_prior_prec
  )
}


# Matched null: same likelihood, treatment effects and priors; beta fixed to zero.
stopifnot(grepl("beta[k] ~ dnorm(0, beta_prior_prec)",jags_model_metareg,fixed=TRUE))
jags_model_null <- sub("beta[k] ~ dnorm(0, beta_prior_prec)","beta[k] <- 0",jags_model_metareg,fixed=TRUE)
writeLines(jags_model_metareg,file.path(out_dir,"JAGS_age_model.txt"))
writeLines(jags_model_null,file.path(out_dir,"JAGS_matched_null_model.txt"))

# 6. Reproducible MCMC and diagnostics (preserve chains).
seed_log <- list()
fit_model <- function(dat, with_age, r_now, r_index) {
  label <- if(with_age) "Age" else "Matched_null"
  seeds <- as.integer(master_seed + r_index*10000 + if(with_age) 1000 else 2000)
  ini <- lapply(seq_len(chains),function(ch) {
    set.seed(seeds+ch)
    x <- list(d_raw=matrix(rnorm(Ntreat*K,0,0.1),Ntreat,K),mu=matrix(0,dat$Nstudy,K),Prec=diag(K),
              .RNG.name="base::Mersenne-Twister",.RNG.seed=seeds+500+ch)
    if(with_age) x$beta <- rnorm(K,0,0.05)
    x
  })
  seed_log[[length(seed_log)+1L]] <<- data.frame(r=r_now,Model=label,Chain=seq_len(chains),R_seed=seeds+seq_len(chains),JAGS_seed=seeds+500+seq_len(chains))
  if (!with_age) dat$beta_prior_prec <- NULL
  con <- textConnection(if(with_age) jags_model_metareg else jags_model_null)
  on.exit(close(con),add=TRUE)
  jm <- rjags::jags.model(con,data=dat,inits=ini,n.chains=chains,n.adapt=0)
  adapted <- rjags::adapt(jm,n.iter=adapt,end.adaptation=TRUE)
  if(!adapted) warning(label,": JAGS adaptation incomplete; increase adapt before final analysis")
  update(jm,n.iter=burnin)
  draws <- rjags::coda.samples(jm,variable.names=c("d","tau2","Prec",if(with_age)"beta"),n.iter=n.iter,thin=thin)
  tag <- paste0(label,"_r",gsub("\\.","_",as.character(r_now)))
  saveRDS(draws,file.path(out_dir,paste0("MCMC_",tag,".rds")))
  # Reference d is constant zero: exclude it from convergence checks.
  keep <- !grepl(paste0("^d\\[",refTrtIdx,","),colnames(as.matrix(draws)))
  reduced <- coda::mcmc.list(lapply(draws,function(ch)coda::mcmc(as.matrix(ch)[,keep,drop=FALSE])))
  dg <- posterior::summarise_draws(posterior::as_draws_array(reduced),
            Rhat=posterior::rhat,ESS_bulk=posterior::ess_bulk,ESS_tail=posterior::ess_tail) %>%
    mutate(r=r_now,Model=label,Adaptation_complete=adapted,
           Pass=is.finite(Rhat)&Rhat<1.01&is.finite(ESS_bulk)&ESS_bulk>=400&is.finite(ESS_tail)&ESS_tail>=400&adapted)
  save_csv(dg,paste0("Diagnostics_",tag,".csv"))
  if(any(!dg$Pass)) warning(label," has convergence / ESS warnings; inspect diagnostics and rerun before reporting")
  pdf(file.path(out_dir,paste0("Trace_",tag,".pdf")),width=9,height=7)
  trace_cols <- grep("^(tau2|beta)\\[",colnames(as.matrix(draws)),value=TRUE)
  tryCatch(coda::traceplot(draws[,trace_cols,drop=FALSE]),finally=dev.off())
  list(draws=draws,diag=dg,adapted=adapted)
}
ss <- function(x) {
  if(any(!is.finite(x))) stop("Non-finite posterior draws")
  c(mean=mean(x),median=median(x),lower=unname(quantile(x,.025)),upper=unname(quantile(x,.975)),
    lower99=unname(quantile(x,.005)),upper99=unname(quantile(x,.995)))
}
pack <- function(x,prefix) setNames(as.list(x),paste0(prefix,names(x)))
all_beta <- list(); all_tau <- list(); all_diag <- list(); all_effects <- list()
for (ri in seq_along(r_values)) {
  r_now <- r_values[ri]
  dat <- build_jags_data_metareg(raw2,cov_x,r_now)
  # Important: both fits use IDENTICAL complete-case arms and observed outcomes.
  fit0 <- fit_model(dat,FALSE,r_now,ri)
  fit1 <- fit_model(dat,TRUE,r_now,ri)
  m0 <- as.matrix(fit0$draws); m1 <- as.matrix(fit1$draws)
  all_diag[[ri]] <- bind_rows(fit0$diag,fit1$diag)
  for(k in seq_len(K)) {
    b <- m1[,paste0("beta[",k,"]")]; byear <- b/age_scale
    t0 <- m0[,paste0("tau2[",k,"]")]; t1 <- m1[,paste0("tau2[",k,"]")]
    if(any(t0<=0)|any(t1<=0))stop("Non-positive posterior tau2")
    # Primary result: ratio of posterior means (same definition as original code).
    # Secondary: independent product-posterior comparison; not a within-model R2 posterior.
    set.seed(master_seed+ri*10000+k)
    n_pair <- min(length(t0),length(t1))
    ratio_draw <- 100*(1-sample(t1,n_pair,replace=FALSE)/sample(t0,n_pair,replace=FALSE))
    red <- 100*(1-mean(t1)/mean(t0))
    out <- out_names[k]
    ok <- all(all_diag[[ri]]$Pass)
    all_beta[[length(all_beta)+1L]] <- as.data.frame(c(list(r=r_now,Outcome=out,N_studies_joint=dat$Nstudy,
      N_studies_outcome=support$N_studies[k],N_direct_CON=support$N_direct_CON[k],Age_center=age_center,Age_scale_SD=age_scale),
      pack(ss(b),"Beta_per_SD_"),pack(ss(byear),"Beta_per_year_"),
      list(Pr_beta_gt0=mean(b>0),Pr_beta_lt0=mean(b<0),Diagnostics_pass=ok)))
    all_tau[[length(all_tau)+1L]] <- as.data.frame(c(list(r=r_now,Outcome=out,N_studies_joint=dat$Nstudy,N_studies_outcome=support$N_studies[k]),
      pack(ss(t0),"Tau2_null_"),pack(ss(t1),"Tau2_age_"),list(Tau2_reduction_percent=red,
      Reduction_independent_median=median(ratio_draw),Reduction_independent_lower=unname(quantile(ratio_draw,.025)),
      Reduction_independent_upper=unname(quantile(ratio_draw,.975)),Pr_tau2_age_lt_null=mean(ratio_draw>0),Diagnostics_pass=ok)))
    for(t in seq_len(Ntreat)[-refTrtIdx]) {
      nm <- paste0("d[",t,",",k,"]")
      est_age <- m1[,nm]+b*(reference_age-age_center)/age_scale
      all_effects[[length(all_effects)+1L]] <- as.data.frame(c(list(r=r_now,Outcome=out,Treatment=trt_names[t],Reference=refTrtName,Age_years=reference_age),
        pack(ss(m0[,nm]),"Unadjusted_"),pack(ss(est_age),"Age_adjusted_"),list(Diagnostics_pass=ok)))
    }
  }
  save_csv(bind_rows(all_beta),"Age_beta_results.csv")
  save_csv(bind_rows(all_tau),"Age_tau2_results.csv")
  save_csv(bind_rows(all_diag),"Age_MCMC_diagnostics.csv")
  save_csv(bind_rows(all_effects),"Age_treatment_effects.csv")
  save_csv(bind_rows(seed_log),"Age_seed_manifest.csv")
}

# 7. Tables and figures.
beta_results <- bind_rows(all_beta); tau2_results <- bind_rows(all_tau); effects <- bind_rows(all_effects); diagnostics <- bind_rows(all_diag)
summary_table <- beta_results %>% select(r,Outcome,N_studies_outcome,N_direct_CON,Beta_per_year_mean,Beta_per_year_lower,Beta_per_year_upper,Pr_beta_gt0,Diagnostics_pass) %>%
  left_join(tau2_results %>% select(r,Outcome,Tau2_null_mean,Tau2_age_mean,Tau2_reduction_percent,Reduction_independent_lower,Reduction_independent_upper),by=c("r","Outcome"))
save_csv(summary_table,"Age_main_results.csv")
notes <- data.frame(Item=c("Model","Covariate","Beta","R2-like heterogeneity reduction","Uncertainty","Negative values","Missingness","Caution","Reproducibility"),
Description=c("Original arm-based Bayesian MV-NMA; common age-by-active interaction within each outcome, distinct beta across outcomes; random effects with inverse-Wishart covariance induced by original prior.",
"Study mean age z-standardized across included studies; no age SD or range used as moderator.","Per-year beta = standardized beta / study-level age SD. Active-active age interaction cancels. Treatment predictions at chosen reference age.",
"100*(1 - posterior mean tau2_age / posterior mean tau2_null); matched complete-case models; descriptive, not variance explained in individual outcomes.",
"Independent product-posterior comparison of two separate model draws; interval and probability are descriptive, not a formally identified common-model posterior of R2.",
"Retain negative reduction; it indicates larger estimated residual heterogeneity after adjustment, not negative causal explanation.",
"Studies with missing mean age excluded from both models; no range midpoint substitution.",
"Exploratory study-level association; ecological bias, sparse age distribution and multiplicity. Check convergence, clinical transitivity, and prior sensitivity. Not a small-study effects analysis.",
"Matches original preprocessing and model apart from explicit age coding, data guards, and deterministic tau2 monitoring; original shared-SD cross-arm covariance remains approximate."))
wb <- openxlsx::createWorkbook()
tables <- list(Main=summary_table,Beta=beta_results,Tau2=tau2_results,Effects=effects,Study_audit=age_audit,Outcome_support=support,Direct_comparisons=direct_ages,Diagnostics=diagnostics,Notes=notes)
for(nm in names(tables)) {
  openxlsx::addWorksheet(wb,nm);openxlsx::writeDataTable(wb,nm,tables[[nm]])
  openxlsx::freezePane(wb,nm,firstRow=TRUE);openxlsx::setColWidths(wb,nm,cols=seq_len(ncol(tables[[nm]])),widths=20)
}
openxlsx::saveWorkbook(wb,file.path(out_dir,"Age_MVNMA_metareg_results.xlsx"),overwrite=TRUE)
p_beta <- ggplot(beta_results,aes(x=Beta_per_year_mean,y=Outcome)) + geom_vline(xintercept=0,linetype=2) +
  geom_segment(aes(x=Beta_per_year_lower,xend=Beta_per_year_upper,yend=Outcome),linewidth=.7) + geom_point(size=2.5) +
  facet_wrap(~r) + labs(x="Change in SMD per 1-year increase in study mean age (95% CrI)",y=NULL) + theme_bw()
p_tau <- ggplot(tau2_results,aes(x=Outcome,y=Tau2_reduction_percent)) + geom_hline(yintercept=0,linetype=2) +
  geom_col(width=.55,fill="#477DA6")+facet_wrap(~r)+labs(x=NULL,y="Change in between-study variance (%)",title="Age-associated tau² reduction (matched models)")+theme_bw()
p_age <- ggplot(direct_ages,aes(x=mean_age,y=Comparison)) + geom_point(position=position_jitter(height=.12,width=0,seed=master_seed),alpha=.7)+facet_wrap(~Outcome,scales="free_y") +
  labs(x="Study mean age (years)",y=NULL)+theme_bw()
for(ext in c("pdf","png")) {
  ggsave(file.path(out_dir,paste0("Age_beta_forest.",ext)),p_beta,width=9,height=4,dpi=300)
  ggsave(file.path(out_dir,paste0("Age_tau2_reduction.",ext)),p_tau,width=8,height=4,dpi=300)
  ggsave(file.path(out_dir,paste0("Age_direct_comparison_distribution.",ext)),p_age,width=12,height=6,dpi=300)
}
writeLines(capture.output(sessionInfo()),file.path(out_dir,"sessionInfo.txt"))
print(summary_table)
cat("\nOutput directory: ",out_dir,"\n")
if(any(!diagnostics$Pass)) warning("Results saved but NOT ready for interpretation: convergence/ESS warning(s).")
