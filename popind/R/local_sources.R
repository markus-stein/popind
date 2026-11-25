# Local source-file reading only. No study-population restrictions.
# CSV reading follows paper1.R (3548-3553) and paper2.R (182-188).
# DBC reading follows paper2.R (230-231).

read.sinasc <- function(file,member=NULL,sep=";",na.strings="",
                        fileEncoding="",source.url=NULL) {
  if(length(file)!=1L || is.na(file) || !file.exists(file) || dir.exists(file))
    stop("Supply one existing local source file.")
  file <- normalizePath(file,winslash="/",mustWork=TRUE)
  type <- tolower(tools::file_ext(file))
  if(!type %in% c("csv","zip")) stop("SINASC reader supports local CSV or CSV ZIP files.")
  info <- file.info(file)
  md5 <- unname(tools::md5sum(file))
  if(type=="zip") {
    contents <- utils::unzip(file,list=TRUE)
    if(is.null(member)) {
      candidates <- contents$Name[grepl("\\.csv$",contents$Name,ignore.case=TRUE)]
      if(length(candidates)!=1L) stop("Specify member when the ZIP does not contain exactly one CSV.")
      member <- candidates
    }
    if(length(member)!=1L || is.na(member) || sum(contents$Name==member)!=1L ||
       !grepl("\\.csv$",member,ignore.case=TRUE))
      stop("Specify one CSV member present exactly once in the ZIP.")
    con <- unz(file,member,encoding=if(nzchar(fileEncoding)) fileEncoding else getOption("encoding"))
    d <- utils::read.csv(con,sep=sep,quote="\"",comment.char="",
      colClasses="character",na.strings=na.strings,stringsAsFactors=FALSE,
      check.names=FALSE,fileEncoding=fileEncoding)
  } else {
    if(!is.null(member)) stop("member applies only to ZIP files.")
    d <- utils::read.csv(file,sep=sep,quote="\"",comment.char="",
      colClasses="character",na.strings=na.strings,stringsAsFactors=FALSE,
      check.names=FALSE,fileEncoding=fileEncoding)
  }
  attr(d,"provenance") <- list(system="SINASC",file=file,format=type,
    member=member,md5=md5,size=unname(info$size),modified=info$mtime,
    read.time=Sys.time(),source.url=source.url,reader="utils::read.csv",
    sep=sep,na.strings=na.strings,fileEncoding=fileEncoding,
    rows=nrow(d),fields=names(d))
  d
}

read.sim <- function(file,sep=";",na.strings="",fileEncoding="",source.url=NULL) {
  if(length(file)!=1L || is.na(file) || !file.exists(file) || dir.exists(file))
    stop("Supply one existing local source file.")
  file <- normalizePath(file,winslash="/",mustWork=TRUE)
  type <- tolower(tools::file_ext(file))
  if(!type %in% c("csv","dbf","dbc")) stop("SIM reader supports local CSV, DBF or DBC files.")
  info <- file.info(file)
  md5 <- unname(tools::md5sum(file))
  if(type=="csv") {
    d <- utils::read.csv(file,sep=sep,quote="\"",comment.char="",
      colClasses="character",na.strings=na.strings,stringsAsFactors=FALSE,
      check.names=FALSE,fileEncoding=fileEncoding)
    reader <- "utils::read.csv"
  } else {
    if(nzchar(fileEncoding)) stop("fileEncoding is supported only for CSV files; DBF/DBC encoding is not converted.")
    if(type=="dbc") {
      if(!requireNamespace("read.dbc",quietly=TRUE)) stop("The read.dbc package is required for DBC files.")
      d <- read.dbc::read.dbc(file,as.is=TRUE)
      reader <- "read.dbc::read.dbc"
    } else {
      if(!requireNamespace("foreign",quietly=TRUE)) stop("The foreign package is required for DBF files.")
      d <- foreign::read.dbf(file,as.is=TRUE)
      reader <- "foreign::read.dbf"
    }
    for(nm in names(d)) {
      if(is.character(d[[nm]])) d[[nm]][d[[nm]] %in% na.strings] <- NA_character_
    }
  }
  attr(d,"provenance") <- list(system="SIM",file=file,format=type,
    md5=md5,size=unname(info$size),modified=info$mtime,read.time=Sys.time(),
    source.url=source.url,reader=reader,as.is=if(type=="csv") NULL else TRUE,
    sep=if(type=="csv") sep else NULL,na.strings=na.strings,
    fileEncoding=fileEncoding,rows=nrow(d),fields=names(d))
  d
}
