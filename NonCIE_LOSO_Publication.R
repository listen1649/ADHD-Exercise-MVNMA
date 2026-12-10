# ============================================================================
# Non-CIE leave-one-study-out: publication figures and supplementary tables
# Reads existing MV-NMA / MCDA results; does NOT refit any model.
# Run with RStudio Source. Save this file as UTF-8.
# ============================================================================

# 1. User settings ------------------------------------------------------------
# Set this to the folder containing 02_NonCIE_LOSO_Effect.csv, 04_NonCIE_LOSO_MCDA.csv
# and 05_status.csv. Blank: look beside this script / in working directory,
# then select the newest complete run under the original analysis folder.
input_dir <- ""
original_output_root <- "outputs/NonCIE_LOSO_Output"
r_target <- 0.5
figure_label <- "Supplementary Figure Sx"
table_effect_label <- "Supplementary Table Sx"
table_mcda_label <- "Supplementary Table Sy"
figure_font <- "sans"              # portable sans-serif; use Arial if desired
word_font <- "Times New Roman"
dpi <- 600
install_missing_packages <- TRUE
write_word_tables <- TRUE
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
