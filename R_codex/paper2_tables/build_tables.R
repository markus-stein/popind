# Table formatting only: reads saved outputs; no fitting, sampling or sourcing.
# Rscript --vanilla build_tables.R <paper2_final_results.rds> <completed_methods.rds> <new-output-directory>
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=3L)stop("Supply the final Paper 2 RDS, corrected-method RDS, and a new output directory")
inputs<-normalizePath(args[1:2],winslash="/",mustWork=TRUE)
out<-normalizePath(args[3],winslash="/",mustWork=FALSE)
if(dir.exists(out))stop("Choose a new directory; previous tables are never overwritten")
hashes<-tools::md5sum(inputs)
saved<-readRDS(inputs[1])
if(isTRUE(saved$public_summary_version==1L)) {
  # Public fast verification uses a record-free projection, never raw observations.
  public<-saved;extension<-public$extension;saved<-public$paper2
  stopifnot(unname(extension$hashes[3])==unname(public$reference_hashes[1]))
} else {
  extension<-readRDS(inputs[2])
  stopifnot(unname(extension$hashes[3])==unname(hashes[1]))
}
timing<-saved$base$timing
totals<-c(111L,223L,446L,891L)
same_total<-function(v,total)if(is.na(total))is.na(v) else !is.na(v)&v==total
fetch<-function(setting,N1,total,method) {
  updated<-method=="wMCEM" || (method=="Wakeb" && setting=="separate")
  if(updated) {
    key<-paste(setting,N1,total,method,sep="_")
    record<-extension$runs[[key]]
    if(is.null(record))stop("Missing corrected/extended result: ",key)
    r<-record$summary
    source<-"completed_methods.rds:runs"
    source_key<-key
  }else{
    original_method<-if(method=="True MLE") {
      if(setting=="joint" && N1==31L)"Direct_MLE" else "True_likelihood"
    }else method
    d<-saved$comparisons[[setting]]
    r<-d[d$N1==N1 & same_total(d$N_Z1,total) & d$method==original_method,,drop=FALSE]
    source<-paste0("paper2_final_results.rds:comparisons$",setting)
    source_key<-paste(setting,N1,total,original_method,sep="_")
  }
  stopifnot(nrow(r)==1L)
  low<-if("CI_low"%in%names(r))r$CI_low else r$OR_CI_low
  high<-if("CI_high"%in%names(r))r$CI_high else r$OR_CI_high
  elapsed<-r$elapsed_seconds
  timing_source<-paste0(source,":elapsed_seconds")
  if(!length(elapsed) || !is.finite(elapsed)) {
    tm<-if(method=="True MLE" && setting=="separate")"Exact finite sum" else
      if(method=="True MLE" && setting=="age_only")"Factorised finite sum" else
      if(method=="True MLE")"Direct_MLE" else method
    t<-timing[timing$setting==setting & timing$N1==N1 & same_total(timing$N_Z1,total)&timing$method==tm,,drop=FALSE]
    if(nrow(t)!=1L)stop("Missing or ambiguous recorded time: ",source_key)
    elapsed<-t$elapsed_seconds;timing_source<-paste0("paper2_final_results.rds:base$timing:",tm)
  }
  symbol<-if(method=="eMLEb")"G" else if(method=="wMCEM" ||
    (setting=="separate" && (method=="Wakeb" || (method=="True MLE" && N1==31L))))"R" else "D"
  scope<-switch(symbol,
    G="Recorded per-scenario elapsed time includes table construction/sampling and fitting/inference; excludes shared data import and subsequent output writing",
    R=if(method=="wMCEM")"Corrected wMCEM and Louis inference on existing tables; excludes original bank generation and Wakeb initialisation fits" else
      if(method=="Wakeb")"Outer-sum preparation, conditional-expression checks, maximisation and Hessian; compatible joint margins already saved; margin generation excluded" else
        "Recorded per-scenario fitting/stability/inference time; compatible-margin enumeration and likelihood-cache preparation occurred before timer",
    D="Recorded deterministic per-scenario fitting/evaluation time; no sampled-table generation; shared input preparation excluded")
  # Prefer the preserved per-scenario elapsed timer over the narrower optim-only
  # runtime_seconds field. Retain the latter in provenance, without substitution.
  optim_only<-if("runtime_seconds"%in%names(r))r$runtime_seconds else NA_real_
  seed<-if("seed"%in%names(r))r$seed else NA_real_
  stopifnot(all(is.finite(c(r$OR,low,high,elapsed))),r$OR>0,low<=r$OR,high>=r$OR,elapsed>=0)
  data.frame(setting=setting,N1=N1,N_Z1=total,method=method,
    OR=r$OR,CI_low=low,CI_high=high,elapsed_seconds=elapsed,time_symbol=symbol,
    seed=seed,source=source,source_key=source_key,timing_source=timing_source,
    timing_scope=scope,optimisation_only_seconds=optim_only,
    eMLEb_MC_variance_correction=if(method=="eMLEb")TRUE else NA,
    source_file=inputs[if(updated)2 else 1],stringsAsFactors=FALSE)
}
assemble<-function(setting,case_totals) {
  methods<-switch(setting,joint=c("True MLE","eMLEb","Wakeb","wMCEM","wMLENX"),
    separate=c("True MLE","eMLEb","Wakeb","wMCEM"),age_only=c("True MLE","eMLEb","wMCEM"))
  rows<-list()
  for(N1 in case_totals)for(total in if(setting=="age_only")NA_integer_ else totals)
    for(method in methods)rows[[length(rows)+1L]]<-fetch(setting,N1,total,method)
  do.call(rbind,rows)
}
tables<-list(joint_89=assemble("joint",89L),joint_31=assemble("joint",31L),
  separate=assemble("separate",c(89L,31L)),age_only=assemble("age_only",c(89L,31L)))
labels<-c(joint_89="tab:appendix_joint_margins_89",joint_31="tab:appendix_joint_margins_31",
  separate="tab:appendix_separate_margins",age_only="tab:appendix_age_margin_only")
filenames<-c(joint_89="paper2_appendix_joint_margins_89.tex",joint_31="paper2_appendix_joint_margins_31.tex",
  separate="paper2_appendix_separate_margins.tex",age_only="paper2_appendix_age_margin_only.tex")
captions<-c(
  joint_89="Odds ratios and 95\\% Wald confidence intervals for congenital ZIKV infection and microcephaly, adjusted for ordinal maternal age, with a supplied joint population covariate margin $\\boldsymbol N_{ZA}$ and assumed population case total $N_{1++}=89$.",
  joint_31="Odds ratios and 95\\% Wald confidence intervals for congenital ZIKV infection and microcephaly, adjusted for ordinal maternal age, with a supplied joint population covariate margin $\\boldsymbol N_{ZA}$ and $N_{1++}=n_{1++}=31$.",
  separate="Odds ratios and 95\\% Wald confidence intervals using separate population margins $(\\boldsymbol N_Z,\\boldsymbol N_A)$, with the joint covariate margin unknown, under both population case-total assumptions and the four assumed ZIKV-positive population totals.",
  age_only="Odds ratios and 95\\% Wald confidence intervals using only the maternal-age population margin $\\boldsymbol N_A$, under both population case-total assumptions. No population total of ZIKV-positive individuals is assumed.")
fmt<-function(v)sprintf("%.2f",v)
dir.create(out,recursive=TRUE)
checks<-list()
for(name in names(tables)) {
  d<-tables[[name]]
  note<-paste0("Time (s) is the recorded elapsed time, rounded to two decimal places: ",
    "\\textsuperscript{G}includes population-table construction or sampling and fitting; ",
    "\\textsuperscript{R}uses previously prepared population tables or joint margins and excludes their generation; ",
    "\\textsuperscript{D}is deterministic fitting/evaluation without sampled-table generation. ",
    "Times are individual recorded computations, not controlled benchmarks, and exclude shared data import. ",
    "The eMLEb intervals use the implemented Monte Carlo variance correction. Corrected wMCEM intervals use Louis' observed information without an additional Monte Carlo correction. ",
    "Finite IS-based estimates and intervals are retained numerical results; convergence alone does not establish Monte Carlo accuracy.")
  if(name=="separate")note<-paste0(note," For the True MLE with $N_{1++}=31$, margin enumeration and likelihood-cache preparation preceded the recorded timer.")
  if(name=="age_only")note<-paste0(note," A dash means the ZIKV-positive population total is unspecified. Age-only Wakeb is omitted because its outer-sum computation remains unfinished. For $N_{1++}=89$, eMLEb and wMCEM use the same 1,106 retained tables; wMCEM stopped at a lower same-bank likelihood.")
  rows<-vapply(seq_len(nrow(d)),function(i) {
    method<-if(d$method[i]=="True MLE")"True MLE" else paste0("\\texttt{",d$method[i],"}")
    paste0(paste(c(d$N1[i],if(is.na(d$N_Z1[i]))"--" else d$N_Z1[i],method,
      fmt(d$OR[i]),paste0(fmt(d$CI_low[i]),"--",fmt(d$CI_high[i])),
      paste0(fmt(d$elapsed_seconds[i]),"\\textsuperscript{",d$time_symbol[i],"}")),collapse=" & ")," \\\\")
  },character(1))
  tex<-c("\\begin{table*}[htbp]","\\centering","\\small",paste0("\\caption{",captions[name],"}"),
    paste0("\\label{",labels[name],"}"),"\\resizebox{\\textwidth}{!}{%","\\begin{tabular}{rrlrrr}","\\hline",
    "$N_{1++}$ & $N_{+1+}$ & Method & OR & 95\\% CI & Time (s) \\\\","\\hline",rows,
    "\\hline","\\end{tabular}}","\\par\\smallskip",paste0("\\begin{minipage}{\\textwidth}\\footnotesize ",note,"\\end{minipage}"),"\\end{table*}")
  stopifnot(all(lengths(strsplit(rows,"&",fixed=TRUE))==6L),!any(grepl("ESS|IPF",tex)))
  braces<-strsplit(gsub("[^{}]","",paste(tex,collapse="")),"")[[1]]
  balance<-cumsum(ifelse(braces=="{",1L,-1L));stopifnot(all(balance>=0),tail(balance,1)==0)
  writeLines(tex,file.path(out,filenames[name]))
  checks[[name]]<-data.frame(table=name,label=unname(labels[name]),rows=nrow(d),
    expected_rows=c(joint_89=20L,joint_31=20L,separate=32L,age_only=6L)[name],
    corrected_wMCEM_rows=sum(d$method=="wMCEM"),IPF_rows=0L,source_values_preserved=TRUE,
    six_columns=TRUE,balanced_braces=TRUE)
}
data<-do.call(rbind,tables);check<-do.call(rbind,checks)
stopifnot(all(check$rows==check$expected_rows),nrow(data)==78L,sum(data$method=="wMCEM")==18L,
  all(data$source[data$method=="wMCEM"]=="completed_methods.rds:runs"),
  identical(tools::md5sum(inputs),hashes))
write.csv(data,file.path(out,"table_data_and_provenance.csv"),row.names=FALSE,na="")
write.csv(check,file.path(out,"table_checks.csv"),row.names=FALSE)
write.csv(data.frame(file=inputs,md5=unname(hashes),unchanged=TRUE),file.path(out,"input_preservation.csv"),row.names=FALSE)
print(check,row.names=FALSE)
cat("Four LaTeX tables generated from saved outputs only. No analyses run.\n")
