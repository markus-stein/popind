paper1.acquire.sinasc <- function(root, archive=NULL, download=TRUE) {
  url <- "https://s3.sa-east-1.amazonaws.com/ckan.saude.gov.br/SINASC/csv/SINASC_2024_csv.zip"
  expected <- "45d668372271af50fdb7bdd556be241b"
  verify <- function(path) {
    actual <- unname(tools::md5sum(path))
    if(is.na(actual) || actual!=expected)
      stop("SINASC 2024 MD5 mismatch: expected ",expected,"; obtained ",actual,
           ". File: ",path,". No reconstruction or replacement performed. See DATA_SOURCES.md.")
    if(!"SINASC_2024.csv" %in% unzip(path,list=TRUE)$Name)
      stop("Verified archive lacks SINASC_2024.csv: ",path)
    cat("SINASC 2024 verified:",path,"\nMD5:",actual,"\n")
    normalizePath(path,winslash="/",mustWork=TRUE)
  }
  if(is.null(archive) || !nzchar(archive)) archive <- Sys.getenv("SINASC_2024_ZIP","")
  if(nzchar(archive)) {
    if(!file.exists(archive)) stop("Specified SINASC archive does not exist: ",archive)
    return(verify(archive))
  }
  candidates <- file.path(root,c("inputs/raw/SINASC_2024_csv.zip","SINASC_2024_csv.zip"))
  found <- candidates[file.exists(candidates)]
  if(length(found)) return(verify(found[1]))
  if(!isTRUE(download)) stop("SINASC 2024 not found. Supply --sinasc2024=ZIP, set SINASC_2024_ZIP, or allow the official download.")
  path <- candidates[1]
  if(!dir.exists(dirname(path))) dir.create(dirname(path),recursive=TRUE)
  partial <- paste0(path,".part")
  if(file.exists(partial)) stop("An incomplete download exists: ",partial,
                               ". Inspect it before retrying; it will not be overwritten.")
  old <- options(timeout=max(3600,getOption("timeout",60)))
  on.exit(options(old),add=TRUE)
  manual <- paste0("\nOfficial download URL: ",url,
    "\nManual acquisition: open https://dadosabertos.saude.gov.br/dataset/sistema-de-informacao-sobre-nascidos-vivos-sinasc",
    "; select Nascidos Vivos - 2024 (8 May 2026), download the CSV ZIP unchanged,",
    " and save it as ",path,". Alternatively supply --sinasc2024=ZIP or SINASC_2024_ZIP.",
    " See DATA_SOURCES.md. Do not disable HTTPS verification.")
  cat("Downloading the original Ministry of Health SINASC 2024 archive:\n",url,"\n")
  status <- tryCatch(stage1_download(url,partial),
    error=function(e) {
      if(file.exists(partial) && file.info(partial)$size==0) unlink(partial)
      stop("Official SINASC download failed: ",conditionMessage(e),manual)
    })
  if(!identical(as.integer(status),0L)) stop("SINASC download failed; inspect ",partial,manual)
  verify(partial)
  if(!file.rename(partial,path)) stop("Verified download could not be renamed: ",partial)
  normalizePath(path,winslash="/",mustWork=TRUE)
}

read_population <- function() {
  zip_file <- Sys.getenv("SINASC_2024_ZIP", "")
  if(!nzchar(zip_file) || !file.exists(zip_file)) stop("Set SINASC_2024_ZIP to the existing official 2024 ZIP")
  zip_md5 <- unname(tools::md5sum(zip_file))
  # Pin the existing May 2026 release; do not silently substitute a new population.
  if (zip_md5 != "45d668372271af50fdb7bdd556be241b")
    stop("SINASC 2024 ZIP differs from the inspected release")
  read_csv <- function(...) {
    con <- unz(zip_file, "SINASC_2024.csv")
    on.exit(try(close(con), silent = TRUE))
    read.csv(con, sep = ";", check.names = FALSE, ...)
  }
  needed <- c("CODMUNRES", "PESO", "SEMAGESTAC", "GESTACAO", "GRAVIDEZ",
              "ESCMAE", "ESCMAE2010", "ESCMAEAGR1", "SERIESCMAE", "IDADEMAE",
              "QTDFILVIVO", "QTDFILMORT", "QTDGESTANT", "QTDPARTNOR",
              "QTDPARTCES", "PARIDADE", "RACACORMAE")
  header <- names(read_csv(nrows = 1, colClasses = "character"))
  stopifnot(all(needed %in% header))
  classes <- ifelse(header %in% needed, "character", "NULL")
  dn <- read_csv(colClasses = classes, na.strings = "", strip.white = TRUE)
  dn <- dn[!is.na(dn$CODMUNRES) & substr(dn$CODMUNRES, 1, 2) == "43", ]
  dn
}

as_number <- function(x) suppressWarnings(as.numeric(x))

valid_count <- function(x) {
  z <- as_number(x)
  !is.na(z) & z >= 0 & z <= 98 & z == floor(z)
}

with_unknown <- function(x, levels) {
  x <- as.character(x)
  x[is.na(x)] <- "Unknown/missing"
  factor(x, levels = c(levels, "Unknown/missing"))
}

make_categories <- function(d) {
  education <- as_number(d$ESCMAE2010)
  d$educ_3 <- with_unknown(ifelse(education %in% 0:2, "Primary or less",
    ifelse(education == 3, "Secondary", ifelse(education %in% 4:5, "Higher", NA))),
    c("Secondary", "Primary or less", "Higher"))
  d$educ_4 <- with_unknown(ifelse(education %in% 0:1, "None/primary I",
    ifelse(education == 2, "Primary II", ifelse(education == 3, "Secondary",
    ifelse(education %in% 4:5, "Higher", NA)))),
    c("Secondary", "None/primary I", "Primary II", "Higher"))
  age <- as_number(d$IDADEMAE)
  age[is.na(age) | age < 0 | age >= 99 | age != floor(age)] <- NA
  d$age_cat <- with_unknown(cut(age, c(-Inf, 19, 34, Inf),
    labels = c("<20", "20-34", "35+")), c("20-34", "<20", "35+"))
  previous_live <- as_number(d$QTDFILVIVO)
  previous_live[!valid_count(d$QTDFILVIVO)] <- NA
  d$parity_cat <- with_unknown(cut(previous_live, c(-Inf, 0, 2, Inf),
    labels = c("0", "1-2", "3+")), c("0", "1-2", "3+"))
  race <- as_number(d$RACACORMAE)
  d$race_cat <- with_unknown(factor(ifelse(race %in% 1:5, race, NA),
    levels = 1:5, labels = c("White", "Black", "Asian/Amarela", "Parda", "Indigenous")),
    c("White", "Black", "Asian/Amarela", "Parda", "Indigenous"))
  d
}

paper1.application.samples <- function(raw_zip, outcomes="LBW") {
  old <- Sys.getenv("SINASC_2024_ZIP",unset=NA_character_)
  on.exit(if(is.na(old)) Sys.unsetenv("SINASC_2024_ZIP") else Sys.setenv(SINASC_2024_ZIP=old),add=TRUE)
  Sys.setenv(SINASC_2024_ZIP=normalizePath(raw_zip,winslash="/",mustWork=TRUE))
dn <- read_population()
weight <- as_number(dn$PESO)
gest <- as_number(dn$SEMAGESTAC)
# Positive recorded gram weights; 0 and 9999 are invalid/unknown, not cases.
valid_weight <- !is.na(weight) & weight > 0 & weight < 9999 & weight == floor(weight)
valid_gest <- !is.na(gest) & gest > 0 & gest < 99 & gest == floor(gest)
singleton <- !is.na(dn$GRAVIDEZ) & dn$GRAVIDEZ == "1"
populations <- list(LBW = dn[singleton & valid_weight, ],
                    TLBW = dn[singleton & valid_weight & valid_gest & gest >= 37, ])
if(!length(outcomes) || anyDuplicated(outcomes) || any(!outcomes %in% names(populations)))
  stop("Unknown or duplicate application outcome")
populations <- populations[outcomes]
# One prespecified draw per population. No seed search, redraw, or estimator call.
seeds <- c(LBW = 20260916L, TLBW = 20260917L)
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
model_formula <- Y ~ educ_3 + age_cat + parity_cat
variables <- c("educ_3", "age_cat", "parity_cat")
application <- list()
for (p in names(populations)) {
  d <- make_categories(populations[[p]])
  complete <- rowSums(sapply(d[, variables, drop = FALSE],
                             function(x) x == "Unknown/missing")) == 0
  d <- droplevels(d[complete, ])
  d$Y <- as.integer(as_number(d$PESO) < 2500)
  d <- d[, c("Y", variables)]
  model_contrasts <- lapply(d[, variables, drop = FALSE],
                            function(v) contr.treatment(levels(v), base = 1))
  stopifnot(nrow(d) == if (p == "LBW") 108733L else 96111L,
            sum(d$Y) == if (p == "LBW") 9187L else 3329L)
  # The census fit supplies only the validation target, never estimation inputs.
  population_fit <- glm(model_formula, data = d, family = binomial(),
    contrasts = model_contrasts, na.action = na.fail, control = glm.control(maxit = 50))
  beta_N <- coef(population_fit)
  Ny <- as.numeric(table(factor(d$Y, levels = 0:1)))
  names(Ny) <- c("noncases", "cases")
  covariate_margin <- table(d[, variables, drop = FALSE])
  Nx <- as.numeric(covariate_margin)
  profile_grid <- expand.grid(lapply(d[, variables, drop = FALSE], levels),
                              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  for (v in variables) profile_grid[[v]] <- factor(profile_grid[[v]], levels = levels(d[[v]]))
  x <- model.matrix(~ educ_3 + age_cat + parity_cat, data = profile_grid,
                    contrasts.arg = model_contrasts)[, -1, drop = FALSE]
  # Sample indices follow the pinned CSV's original record order.
  set.seed(seeds[[p]])
  case_pool <- which(d$Y == 1)
  control_pool <- which(d$Y == 0)
  take <- c(case_pool[sample.int(length(case_pool), 250L, replace = FALSE)],
            control_pool[sample.int(length(control_pool), 250L, replace = FALSE)])
  sample_data <- d[take, , drop = FALSE]
  nyx <- cbind(
    noncases = as.numeric(table(sample_data[sample_data$Y == 0, variables, drop = FALSE])),
    cases = as.numeric(table(sample_data[sample_data$Y == 1, variables, drop = FALSE])))
  # Only observed sample rows, Ny, Nx, and the profile design are estimation inputs.
  observed <- list(sample_data = sample_data, nyx = nyx, Ny = Ny, Nx = Nx,
                   x = x, profile_grid = profile_grid)
  stopifnot(length(unique(take)) == 500L,
    identical(as.numeric(colSums(nyx)), c(250, 250)),
    is.numeric(Ny), is.numeric(Nx), is.numeric(nyx), is.numeric(x),
    length(Ny) == 2L, length(Nx) == 27L,
    identical(dim(nyx), c(27L, 2L)), identical(dim(x), c(27L, 6L)),
    all(rowSums(nyx) <= Nx), sum(Nx) == sum(Ny),
    all(Nx[Nx == 0] == 0), all(nyx[Nx == 0, ] == 0),
    qr(cbind(1, x))$rank == 7L,
    identical(colnames(x), names(beta_N)[-1]))
  sample_fit <- glm(model_formula, data = sample_data, family = binomial(),
    contrasts = model_contrasts, na.action = na.fail, control = glm.control(maxit = 50))
  b <- coef(sample_fit)
  se <- sqrt(diag(vcov(sample_fit)))
  estimates <- data.frame(term = names(b), beta_CC = as.numeric(b), SE_CC = as.numeric(se),
    OR_CC = exp(b), OR_low = exp(b - qnorm(.975)*se),
    OR_high = exp(b + qnorm(.975)*se), beta_N = as.numeric(beta_N), row.names = NULL)
  active <- Nx > 0
  stopifnot(sum(active) == 25L, qr(cbind(1, x[active, , drop = FALSE]))$rank == 7L)
  application[[p]] <- list(seed = seeds[[p]], RNG = RNGkind(), observed = observed,
    active = active, beta_N = beta_N, estimates = estimates)
}
  application
}

