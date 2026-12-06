paper1.output.methods <- function(family) {
  if(family=="2x2x2") return(paper1.2x2x2.methods())
  c("cc","eMLE_b","eMLE_m","Wake_b","wMCEM","wMLE_Nx",
    "MCrake_wMLE","svy_X","svy_YX")
}

paper1.output.count <- function(Nx,N1,nyx) {
  if(!requireNamespace("gmp",quietly=TRUE)) stop("Package 'gmp' is required")
  R <- N1-sum(nyx[,2]); caps <- Nx-rowSums(nyx); J <- length(Nx)
  if(R<0 || any(caps<0) || R>sum(caps)) stop("Incompatible saved sample")
  shifts <- 0; signs <- 1
  for(cap in caps[caps<R]) {
    next.shifts <- shifts+cap+1
    keep <- next.shifts<=R
    signs <- c(signs,-signs[keep]); shifts <- c(shifts,next.shifts[keep])
  }
  sum(signs*gmp::chooseZ(R-shifts+J-1,J-1))
}

paper1.output.path <- function(output.dir,name) {
  dir.create(output.dir,recursive=TRUE,showWarnings=FALSE)
  path <- file.path(output.dir,name)
  if(file.exists(path)) stop("Refusing to overwrite existing output: ",path)
  path
}

paper1.output.latex <- function(tab,methods,coefficient) {
  escape <- function(x) gsub("_","\\_",x,fixed=TRUE)
  fmt <- function(x,d=4) ifelse(is.finite(x),formatC(x,format="f",digits=d),"--")
  joint <- "target_rho" %in% names(tab)
  leading <- if(joint) c("Setting","$\\rho$","$n_{1+}$","$\\beta_N$") else
    c("$n_{1+}$","$\\beta_0$","$\\beta_N$")
  nc <- length(leading)+length(methods)
  lines <- c("\\begin{table*}[!h]","\\centering",
    paste0("\\caption{Final-production results for ",escape(coefficient),
      "; bias, direct empirical MSE and Wald coverage relative to $\\beta_N$.}"),
    "\\scalebox{0.60}{%",paste0("\\begin{tabular}{",paste(rep("c",nc),collapse=""),"}"),
    "\\hline",paste0(paste(c(leading,escape(methods)),collapse=" & ")," \\\\"))
  fields <- c(mean_estimate="Average of estimated coefficients",
    signed_bias_betaN="Signed bias relative to $\\beta_N$",
    mean_estimated_SE="Average of estimated standard errors",
    wald_coverage_betaN_percent="Coverage probability $\\times 100$",
    empirical_SD="Standard deviation of estimated coefficients",
    RMSE_betaN="RMSE",
    MSE_betaN_times_100="Direct empirical MSE $\\times 100$",
    mean_time_seconds="Mean final-production computational time (seconds)",
    finite_estimates="Finite estimates / finite confidence intervals")
  for(field in names(fields)) {
    lines <- c(lines,paste0("\\multicolumn{",nc,"}{l}{\\textit{",fields[[field]],"}} \\\\"))
    for(tag in unique(tab$scenario)) {
      a <- tab[tab$scenario==tag,]; a <- a[match(methods,a$method),]
      lead <- if(joint) c(a$beta_setting[1],fmt(a$target_rho[1],2),a$sample_cases[1],fmt(a$betaN[1])) else
        c(a$sample_cases[1],fmt(a$generating_beta0[1],1),fmt(a$betaN[1]))
      values <- if(field=="finite_estimates") paste0(a$finite_estimates,"/",a$finite_confidence_intervals) else
        fmt(a[[field]],if(field %in% c("MSE_betaN_times_100","wald_coverage_betaN_percent")) 2 else 4)
      lines <- c(lines,paste0(paste(c(lead,values),collapse=" & ")," \\\\"))
    }
  }
  for(tag in unique(tab$scenario)) {
    a <- tab[tab$scenario==tag,][1,]
    lines <- c(lines,paste0("\\multicolumn{",nc,"}{l}{",escape(tag),
      ": population cases ",a$population_cases,"; admissible tables ",a$admissible_tables_median,
      " [",a$admissible_tables_minimum,", ",a$admissible_tables_maximum,
      "]; $s=",a$importance_sampling_s,"$} \\\\"))
  }
  c(lines,"\\hline","\\end{tabular}}","\\end{table*}")
}

paper1.output.tables <- function(data,output.dir=NULL) {
  summary <- data$summary; tables <- list()
  for(family in unique(summary$family)) for(coefficient in if(family=="2x2x2") c("betaX","betaZ") else "betaX") {
    a <- summary[summary$family==family & summary$coefficient==coefficient,]
    methods <- paper1.output.methods(family)
    a <- a[order(a$beta_setting,a$sample_cases,match(a$method,methods)),]
    tab <- data.frame(scenario=a$scenario,sample_controls=a$sample_controls,
      sample_cases=a$sample_cases,generating_beta0=a$beta0,betaN=a$betaN,method=a$method,
      mean_estimate=a$mean_estimate,signed_bias_betaN=a$signed_bias,
      mean_estimated_SE=a$mean_SE,median_estimated_SE=a$median_SE,
      wald_coverage_betaN_percent=100*a$Wald_coverage,empirical_SD=a$empirical_SD,
      MSE_betaN=a$MSE,MSE_betaN_times_100=100*a$MSE,RMSE_betaN=a$RMSE,
      mean_time_seconds=a$mean_time,median_time_seconds=a$median_time,
      intended_replications=a$intended_replications,finite_estimates=a$finite_estimates,
      finite_SE=a$finite_SE,finite_confidence_intervals=a$finite_intervals,
      coverage_denominator=a$coverage_denominator,population_cases=a$population_cases,
      admissible_tables_median=a$admissible_tables_median,
      admissible_tables_minimum=a$admissible_tables_minimum,
      admissible_tables_maximum=a$admissible_tables_maximum,
      importance_sampling_s=a$importance_sampling_s,source_result=a$source_result,stringsAsFactors=FALSE)
    if(family=="2x2x2") {
      tab$generating_beta0 <- NULL
      tab <- cbind(tab["scenario"],data.frame(beta_setting=sub("_rho.*","",a$scenario),
        target_rho=a$target_rho,realized_binary_correlation=a$realized_binary_correlation),
        tab[c("sample_controls","sample_cases")],data.frame(generating_betaX=a$generating_betaX,
        generating_betaZ=a$generating_betaZ,coefficient=coefficient),
        tab[setdiff(names(tab),c("scenario","sample_controls","sample_cases"))])
    }
    stem <- paste0("tablePopFix_",family,if(family=="2x2x2") paste0("_",coefficient) else "","_final_betaN")
    tables[[stem]] <- tab
    if(!is.null(output.dir)) {
      suffix <- if(any(startsWith(data$missing,paste0(family,"::")))) "_partial" else ""
      write.csv(tab,paper1.output.path(output.dir,paste0(stem,suffix,".csv")),row.names=FALSE,na="")
      tex <- paper1.output.latex(tab,methods,coefficient)
      label <- switch(family,`2x4_uniform`="tablesim242",`2x4_nonuniform`="tablesim242NUNIF",
        `2x10_uniform`="tablesim243",`2x10_nonuniform`="tablesim243NUNIF",
        `2x2x2`=paste0("tab:2x2x2-",coefficient))
      tex <- append(tex,paste0("\\label{",label,"}"),after=3)
      writeLines(tex,
        paper1.output.path(output.dir,paste0(stem,suffix,".tex")))
      if(family=="2x2x2") for(setting in c("b1","b2")) {
        split.tex <- paper1.output.latex(tab[tab$beta_setting==setting,],methods,coefficient)
        split.tex <- append(split.tex,paste0("\\label{",label,"-",setting,"}"),after=3)
        writeLines(split.tex,paper1.output.path(output.dir,paste0(stem,"_",setting,suffix,".tex")))
      }
    }
  }
  if(!is.null(output.dir)) write.csv(summary,paper1.output.path(output.dir,
    if(length(data$missing)) "paper1_summary_betaN_partial.csv" else "paper1_summary_betaN.csv"),row.names=FALSE,na="")
  tables
}


