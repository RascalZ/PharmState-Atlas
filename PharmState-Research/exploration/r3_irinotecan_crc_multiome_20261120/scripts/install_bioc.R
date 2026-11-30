stopifnot(nzchar(Sys.setlocale("LC_CTYPE",".UTF-8")))
dir.create("runtime/r_lib",recursive=TRUE,showWarnings=FALSE)
dir.create("runtime/downloaded_packages",recursive=TRUE,showWarnings=FALSE)
lib <- normalizePath("runtime/r_lib",winslash="/")
.libPaths(c(lib,.libPaths()))
Sys.setenv(PATH=paste("C:/rtools44/usr/bin","C:/rtools44/x86_64-w64-mingw32.static.posix/bin",
                      Sys.getenv("PATH"),sep=.Platform$path.sep))
options(timeout=180,repos=c(CRAN="https://cloud.r-project.org"))
mode <- commandArgs(TRUE)
if (length(mode) && mode[1]=="archive") {
  archived <- "runtime/downloaded_packages/TFMPvalue_0.0.9.tar.gz"
  if(!file.exists(archived))
    download.file("https://cran.r-project.org/src/contrib/Archive/TFMPvalue/TFMPvalue_0.0.9.tar.gz",
                  archived,mode="wb")
  quit(save="no",status=0)
}
if (!requireNamespace("TFMPvalue",quietly=TRUE))
  stop("Run 'install_bioc.R archive', then 'build_windows.ps1 -Stage TFMPvalue'")
needed <- c("motifmatchr","chromVAR")
missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if (length(missing)) {
  stopifnot(as.character(BiocManager::version())=="3.19")
  BiocManager::install(missing,lib=lib,ask=FALSE,update=FALSE,Ncpus=2,
                       dependencies=NA,destdir="runtime/downloaded_packages")
}
pkgs <- c(needed,"TFBSTools","TFMPvalue","GenomicRanges","Biostrings","rtracklayer","Matrix",
          "SummarizedExperiment","BiocParallel","UCell","data.table")
versions <- vapply(pkgs,function(p) {
  if (requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else NA_character_
},character(1))
cat("RNA_ATAC_PACKAGE_VERSIONS\n")
print(versions)
for (name in needed) if (!requireNamespace(name,quietly=TRUE)) quit(save="no",status=2)
stopifnot(versions["motifmatchr"]=="1.26.0",versions["chromVAR"]=="1.26.0",
          versions["TFBSTools"]=="1.42.0",versions["TFMPvalue"]=="0.0.9")
jsonlite::write_json(list(R=as.character(getRversion()),Bioc=as.character(BiocManager::version()),
    packages=as.list(versions),private_library=lib), "checks/R_atac_runtime.json",
    pretty=TRUE,auto_unbox=TRUE,na="null")
