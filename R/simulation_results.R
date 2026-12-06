paper1.simulation.outputs <- function(production.dir,output.dir) {
  if(dir.exists(output.dir)) stop("Choose a new output directory")
  directories <- c(`2x4_uniform`="production",`2x4_nonuniform`="production_2x4_nonuniform",
    `2x10_uniform`="production_2x10_uniform",`2x10_nonuniform`="production_2x10_nonuniform",
    `2x2x2`="production_2x2x2")
  summaries <- boxes <- failures <- list()
  for(family in names(directories)) {
    paths <- list.files(file.path(production.dir,directories[family]),"_results[.]rds$",full.names=TRUE)
    expected <- if(family=="2x2x2") 16L else 4L
    if(length(paths)!=expected) stop("Expected ",expected," completed scenario files for ",family)
    for(path in paths) {
      z <- readRDS(path)
      if(!isTRUE(z$completed) || z$completed_replications!=1000L) stop("Incomplete scenario: ",path)
      p <- z$population; nx <- rowSums(p$Nyx); ny <- colSums(p$Nyx)
      x <- z$settings$x
      if(family=="2x2x2") x <- p$xz
      reference <- glm.fit(cbind(1,x),cbind(p$Nyx[,2],p$Nyx[,1]),family=binomial())$coefficients
      tag <- if(is.null(z$settings$scenario_tag)) z$settings$tag else z$settings$scenario_tag
      counts <- vapply(z$samples,function(n) as.character(paper1.output.count(nx,ny[2],n)),character(1))
      # Exact integers are retained as strings; summary order uses their lengths.
      ordered <- counts[order(nchar(counts),counts)]
      indices <- c(floor((length(ordered)+1)/2),ceiling((length(ordered)+1)/2))
      middle <- as.character((gmp::as.bigq(ordered[indices[1]])+gmp::as.bigq(ordered[indices[2]]))/2)
      for(j in seq_along(reference)) for(method in paper1.output.methods(family)) {
        a <- z$results[z$results$beta_index==j-1L & z$results$method==method,,drop=FALSE]
        if(nrow(a)!=1000L || anyDuplicated(a$replication)) stop("Incomplete method records: ",path," / ",method)
        ok <- is.finite(a$estimate); ok.se <- is.finite(a$SE); valid <- ok & ok.se
        err <- a$estimate[ok]-reference[j]
        infeasible <- grepl("Infeasible IS calibration",a$error_message,fixed=TRUE)
        row <- data.frame(family=family,scenario=tag,beta_setting=sub("_n(25|50|100)$","",tag),
          sample_controls=z$settings$sample_size[1],sample_cases=z$settings$sample_size[2],
          coefficient=c("intercept","betaX","betaZ")[j],beta_index=j-1L,reference="betaN",
          betaN=reference[j],beta0=z$settings$beta[j],
          generating_betaX=z$settings$beta[2],generating_betaZ=if(family=="2x2x2") z$settings$beta[3] else NA_real_,
          target_rho=if(family=="2x2x2") p$target_rho else NA_real_,
          realized_binary_correlation=if(family=="2x2x2") p$realized_binary_correlation else NA_real_,
          method=method,mean_estimate=if(any(ok)) mean(a$estimate[ok]) else NA_real_,
          signed_bias=if(any(ok)) mean(err) else NA_real_,empirical_SD=if(sum(ok)>1) sd(a$estimate[ok]) else NA_real_,
          MSE=if(any(ok)) mean(err^2) else NA_real_,RMSE=if(any(ok)) sqrt(mean(err^2)) else NA_real_,
          mean_SE=if(any(ok.se)) mean(a$SE[ok.se]) else NA_real_,median_SE=if(any(ok.se)) median(a$SE[ok.se]) else NA_real_,
          Wald_coverage=if(any(valid)) mean(abs(a$estimate[valid]-reference[j])<=qnorm(.975)*a$SE[valid]) else NA_real_,
          intended_replications=1000L,finite_estimates=sum(ok),finite_SE=sum(is.finite(a$SE)),
          finite_intervals=sum(valid),coverage_denominator=sum(valid),mean_time=mean(a$elapsed_time,na.rm=TRUE),median_time=median(a$elapsed_time,na.rm=TRUE),
          population_cases=ny[2],admissible_tables_median=middle,admissible_tables_minimum=ordered[1],
          admissible_tables_maximum=tail(ordered,1),importance_sampling_s=z$settings$s,source_result=basename(path),
          numerical_failures=sum(!ok & !infeasible),infeasible_calibrations=sum(infeasible))
        summaries[[length(summaries)+1L]] <- row
        if(j>1L) boxes[[length(boxes)+1L]] <- data.frame(family=family,scenario=tag,
          coefficient=row$coefficient,method=method,replication=a$replication,estimate=a$estimate,betaN=reference[j])
        failures[[length(failures)+1L]] <- cbind(family=family,scenario=tag,a)
      }
    }
  }
  summary <- do.call(rbind,summaries)
  box <- do.call(rbind,boxes)
  dir.create(output.dir,recursive=TRUE)
  dir.create(file.path(output.dir,"tables"));dir.create(file.path(output.dir,"plots"))
  tables <- paper1.output.tables(list(summary=summary,missing=character()),file.path(output.dir,"tables"))
  write.csv(summary,file.path(output.dir,"simulation_summary_betaN.csv"),row.names=FALSE,na="")
  write.csv(box,file.path(output.dir,"boxplot_source_estimates.csv"),row.names=FALSE,na="")
  write.csv(do.call(rbind,failures),file.path(output.dir,"method_replication_records.csv"),row.names=FALSE,na="")
  paper1.simulation.figures(box,file.path(output.dir,"plots"))
  invisible(list(summary=summary,tables=tables))
}

# Plot only saved numerical estimates. No generating-parameter reference line.
paper1.simulation.figures <- function(box,output.dir) {
  required <- c("family","scenario","method","estimate","betaN")
  if(!all(required %in% names(box))) stop("Saved boxplot data lack required columns")
  if(!"coefficient" %in% names(box)) {
    if(any(box$family=="2x2x2")) stop("Two-covariate boxplot data must identify the coefficient")
    # The transferred one-covariate CSV stores only its single slope.
    box$coefficient <- "betaX"
  }
  dir.create(output.dir,recursive=TRUE,showWarnings=FALSE)
  for(family in unique(box$family)) for(tag in unique(box$scenario[box$family==family]))
    for(coefficient in unique(box$coefficient[box$family==family])) {
      a <- box[box$family==family & box$scenario==tag & box$coefficient==coefficient,,drop=FALSE]
      methods <- paper1.output.methods(family)
      values <- lapply(methods,function(m) a$estimate[a$method==m & is.finite(a$estimate)])
      name <- if(family=="2x2x2") paste0(tag,"_",coefficient,"_historical_extension_full.pdf") else
        paste0("supp_boxplot_",family,"_",tag,".pdf")
      path <- file.path(output.dir,name)
      if(file.exists(path)) stop("Refusing to overwrite figure: ",path)
      pdf(path,width=8,height=6)
      tryCatch({
        par(mar=c(8,4,1,1),cex.axis=.9)
        boxplot(values,names=methods,las=2,outline=FALSE,ylab=coefficient,main="")
        abline(h=unique(a$betaN),col="#0072B2",lwd=2,lty=2)
      },finally=dev.off())
    }
  joint <- box[box$family=="2x2x2",,drop=FALSE]
  if(nrow(joint)) for(setting in c("b1","b2")) for(coefficient in c("betaX","betaZ")) {
    a <- joint[startsWith(joint$scenario,paste0(setting,"_")) & joint$coefficient==coefficient,,drop=FALSE]
    if(!nrow(a)) next
    tags <- unique(a$scenario)
    tags <- tags[order(match(sub(".*_(rho[^_]+)_.*","\\1",tags),c("rho0","rho05","rho075","rho09")),
                       as.integer(sub(".*_n","",tags)))]
    path <- file.path(output.dir,paste0("boxplots_2x2x2_",setting,"_",coefficient,".pdf"))
    if(file.exists(path)) stop("Refusing to overwrite figure: ",path)
    pdf(path,width=14,height=15)
    tryCatch({
      par(mfrow=c(4,2),mar=c(8,4,2,1),cex.axis=.8)
      for(i in seq_along(tags)) {
        b <- a[a$scenario==tags[i],,drop=FALSE]
        methods <- paper1.output.methods("2x2x2")
        values <- lapply(methods,function(m) b$estimate[b$method==m & is.finite(b$estimate)])
        boxplot(values,names=methods,las=2,outline=FALSE,ylab=coefficient,main="")
        abline(h=unique(b$betaN),col="#0072B2",lwd=2,lty=2)
        mtext(paste0("(",letters[i],") ",tags[i]),side=3,adj=0,cex=.8)
      }
    },finally=dev.off())
  }
  invisible(output.dir)
}

# Optional rebuild from the transferred, already completed numerical summaries.
# These are never inputs to paper1.run.full(). The 2x2x2 numeric summaries were
# not included in the supplied asset archive; its existing PDFs/TeX are retained.
paper1.reference.outputs <- function(input.dir,output.dir) {
  if(dir.exists(output.dir)) stop("Choose a new output directory")
  s <- file.path(input.dir,"tables","simulation_summary_betaN.csv")
  b <- file.path(input.dir,"plots","boxplot_source_estimates.csv.gz")
  if(!all(file.exists(c(s,b)))) stop("Missing saved summary or boxplot source CSV")
  dir.create(output.dir,recursive=TRUE)
  summary <- read.csv(s,stringsAsFactors=FALSE)
  tables <- paper1.output.tables(list(summary=summary,missing=character()),file.path(output.dir,"tables"))
  paper1.simulation.figures(read.csv(b,stringsAsFactors=FALSE),file.path(output.dir,"plots"))
  invisible(tables)
}

