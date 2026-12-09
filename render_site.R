# Render from the project root. No paper analysis script is sourced here.
args <- commandArgs(trailingOnly=TRUE)
if(!length(args)) args <- c("inputs/reference_4x2_10x2/tables",
  "reference/paper1_current_20261119/application",
  "reference/paper2_appendix_20261120/tables")
if(!length(args) %in% c(3L,4L)) stop("Run Rscript render_site.R [simulation_input LBW_input Zika_input [selection]]")
selected <- if(length(args)==4L) switch(args[4],paper1=1:2,lbw=2L,simulations=1L,zika=3L,
  stop("Select paper1, lbw, simulations or zika")) else 1:3
inputs <- args[1:3]
# Paper 2 public rendering needs no individual-record fitted bundle.
public_paper2 <- file.path("reference","paper2_appendix_20261120","tables","paper2_public_summary.rds")
if(3L %in% selected && file.exists(public_paper2)) inputs[3] <- dirname(public_paper2)
inputs[selected] <- normalizePath(inputs[selected],winslash="/",mustWork=TRUE)
root <- normalizePath(".",winslash="/")
if(!file.exists("index.html")) stop("Run from the popind project root.")
if(!nzchar(Sys.getenv("RSTUDIO_PANDOC"))){
  bundled <- file.path(Sys.getenv("ProgramFiles"),"RStudio/resources/app/bin/quarto/bin/tools")
  if(file.exists(file.path(bundled,"pandoc.exe"))) Sys.setenv(RSTUDIO_PANDOC=bundled)
}
if(!rmarkdown::pandoc_available()) stop("Pandoc unavailable. Set RSTUDIO_PANDOC to its directory.")
package_source <- Sys.getenv("POPIND_SOURCE",file.path(root,"R","popind"))
if(nzchar(package_source)) pkgload::load_all(package_source,quiet=TRUE,export_all=FALSE)
if(!requireNamespace("popind",quietly=TRUE)) stop("Install popind or set POPIND_SOURCE.")
cat("Pandoc",as.character(rmarkdown::pandoc_version()),"\n")
pages <- c("simulation-LBW/simulations.Rmd","simulation-LBW/low-birth-weight.Rmd","microcephaly-ZIKV/zika.Rmd")
files <- c("simulation_summary_betaN.csv","LBW_public_summary.rds",
  if(file.exists(public_paper2)) "paper2_public_summary.rds" else "paper2_final_results.rds")
if(!all(file.exists(file.path(inputs[selected],files[selected])))) stop("A selected saved tutorial input is missing.")
# The homepage is the single source for the shared academic footer.
landing <- paste(readLines("index.html",warn=FALSE,encoding="UTF-8"),collapse="\n")
footer <- regmatches(landing,regexpr("(?s)<footer\\b.*?</footer>",landing,perl=TRUE))
if(length(footer)!=1L || !nzchar(footer)) stop("Homepage academic footer is missing.")
footer <- gsub('href="(?![a-z]+:|#|/)', 'href="../',footer,perl=TRUE)
# Rebase the local badge as well as footer links for the tutorial directories.
footer <- gsub('src="(?![a-z]+:|#|/)', 'src="../',footer,perl=TRUE)
for(i in selected){
  source <- pages[i]
  paper1 <- i!=3L
  nav <- tempfile(fileext=".html")
  foot <- tempfile(fileext=".html")
  head <- tempfile(fileext=".html")
  writeLines(footer,foot,useBytes=TRUE)
  writeLines(c('<link rel="icon" type="image/svg+xml" href="../favicon.svg">',
    '<meta name="description" content="popind tutorials: statistical methods combining case-control samples with population margins, with reproducible R code and numerical results.">',
    '<meta name="author" content="Markus Stein; Vanessa Bielefeldt Leotti">',
    '<meta name="theme-color" content="#126356">'),head,useBytes=TRUE)
  writeLines(c(
    '<nav class="site-nav" aria-label="Main navigation">',
    '<a class="site-name" href="../index.html">popind</a>',
    '<a href="../index.html">Home</a>',
    '<a href="../simulation-LBW/index.html">Simulations &amp; LBW</a>',
    '<a href="../microcephaly-ZIKV/index.html">Microcephaly &amp; ZIKV</a>',
    '</nav>',
    '<div class="paper-links" aria-label="Tutorial resources">',
    if(paper1) c('<a href="simulations.R">Simulation studies (.R)</a>',
                 '<a href="low-birth-weight.R">Low birth weight application (.R)</a>') else
                 '<a href="zika.html">Zika and microcephaly tutorial</a>',
    sprintf('<a href="%s">R Markdown source (.Rmd)</a>',basename(source)),
    sprintf('<a href="../%s">R analysis script (.R)</a>',if(paper1) "methods_paper.R" else "application_paper.R"),
    sprintf('<a href="https://github.com/markus-stein/popind/blob/main/%s/README.md">Data acquisition and reproducibility</a>',if(paper1) "simulation-LBW" else "microcephaly-ZIKV"),
    '<a href="https://github.com/markus-stein/popind/blob/main/README.md#reproducibility">Computational verification limitations</a>',
    '</div>'),nav)
  format <- rmarkdown::html_document(toc=TRUE,code_folding="none",
    css=file.path(root,"site.css"),includes=rmarkdown::includes(before_body=nav,after_body=foot,in_header=head))
  parameters <- list(input_dir=inputs[i])
  if(i==3L) {
    if(nzchar(Sys.getenv("PAPER2_EXTENSION_DIR"))) parameters$extension_dir <- normalizePath(Sys.getenv("PAPER2_EXTENSION_DIR"),winslash="/",mustWork=TRUE)
    if(nzchar(Sys.getenv("PAPER2_PROVENANCE_DIR"))) parameters$provenance_dir <- normalizePath(Sys.getenv("PAPER2_PROVENANCE_DIR"),winslash="/",mustWork=TRUE)
  }
  tryCatch(rmarkdown::render(source,output_format=format,params=parameters,
                    envir=new.env(parent=globalenv()),quiet=TRUE),finally=unlink(c(nav,foot,head)))
  cat("Rendered",source,"\n")
}
