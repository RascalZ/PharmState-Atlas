# Direct package/author scoring on every native nucleus of the six reserved controls.
suppressPackageStartupMessages({
  library(Matrix)
  library(UCell)
  library(BiocParallel)
  library(Seurat)
  library(jsonlite)
})
data.table::setDTthreads(1)
dir.create("logs", showWarnings = FALSE)
author <- "../../eligibility/signature_scoring_review_20261105/sources"
hash <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
stopifnot(as.character(packageVersion("UCell")) == "2.8.0",
          read.dcf(file.path(author, "beyondcell_DESCRIPTION"))[1, "Version"] == "2.2.2",
          hash(file.path(author, "beyondcell_R_objects.R")) == "d53ca2d38a7517e418c3ced1bc4cf65c5fe13669da4d6a29c788798d08882b9f",
          hash(file.path(author, "beyondcell_Score.R")) == "12699f488626d8025902a5333c880831ca820e429231d65d5efc12258e9fda84")
source(file.path(author, "beyondcell_R_objects.R"))
source(file.path(author, "beyondcell_Score.R"))
manifest <- fromJSON("protocol.json")
stopifnot(file.exists("checks/score_complete.json"))
selection <- fromJSON("selection_freeze.json")
stopifnot(hash("inputs/selected_six.json") == selection$selected_json_sha256)
lists <- fromJSON("inputs/selected_six.json", simplifyVector = FALSE)
ids <- vapply(lists, function(s) s$id, character(1))
stopifnot(identical(unname(ids), manifest$sets))
names(lists) <- ids
gl <- lapply(lists, function(s) list(up = unlist(s$up, use.names=FALSE), down = unlist(s$down, use.names=FALSE)))
gs <- geneset(genelist=gl, n.genes=250, mode=c("up","down"), info=data.frame(), inverse.score=FALSE)
stopifnot(identical(gl, gs@genelist))
units <- read.csv("inputs/units.csv", stringsAsFactors=FALSE, check.names=FALSE)
read_span <- function(path, start, n, kind, size) {
  con <- file(path, "rb")
  on.exit(close(con))
  seek(con, as.double(start) * size, "start")
  readBin(con, kind, n=n, size=size, endian="little")
}
author_score <- function(norm, log_path) {
  con <- file(log_path, "at")
  sink(con, type="message")
  on.exit({sink(type="message"); close(con)})
  suppressWarnings(suppressMessages(bcScore(norm, gs, expr.thres=.1)))
}
run_unit <- function(u) {
  dest <- file.path("official", u$unit_id)
  dir.create(dest, recursive=TRUE, showWarnings=FALSE)
  done <- file.path(dest, "receipt.json")
  if (file.exists(done)) {
    k <- fromJSON(done)
    stopifnot(k$selection_sha256 == hash("inputs/selected_six.json"),
              k$script_sha256 == hash("scripts/official.R"),
              identical(unname(vapply(file.path(dest, k$files$name), hash, character(1))), k$files$sha256))
    return(invisible(NULL))
  }
  raw_dir <- u$raw_rel
  gene_path <- file.path(raw_dir, "genes.txt")
  cell_path <- file.path(raw_dir, "cells.txt")
  stopifnot(hash(gene_path) == u$native_gene_sha256, hash(cell_path) == u$native_cell_sha256)
  genes <- readLines(gene_path, encoding="UTF-8")
  cells <- readLines(cell_path, encoding="UTF-8")
  n <- length(cells)
  stopifnot(length(genes) == u$n_features, n == u$n_registered, !anyDuplicated(genes), !anyDuplicated(cells))
  depth <- read.csv(gzfile(file.path("inputs/native_depth", paste0(u$unit_id, ".csv.gz"))), check.names=FALSE)
  stopifnot(identical(cells, depth$cell_id))
  ptr <- read_span(file.path(raw_dir, "p.bin"), 0, n+1L, integer(), 4)
  arm_list <- list()
  for (id in ids) for (arm in c("up","down")) {
    template <- gl[[id]][[arm]]
    mapped <- intersect(template, genes)
    hits <- genes[tolower(genes) %in% tolower(template)]
    stopifnot(length(template)==250, length(mapped)==if (arm=="up") 246 else 244,
              setequal(mapped, hits), length(hits)==length(mapped))
    arm_list[[paste(id,arm,sep="__")]] <- mapped
  }
  arm_names <- names(arm_list)
  active <- genes[genes %in% unique(unlist(arm_list, use.names=FALSE))]
  local_index <- lapply(gl, function(sig) which(tolower(active) %in% tolower(unlist(sig, use.names=FALSE))))
  stopifnot(all(lengths(local_index)==490))
  uc <- matrix(NA_real_, n, length(arm_list), dimnames=list(cells,arm_names))
  bc <- matrix(NA_real_, n, length(ids), dimnames=list(cells,ids))
  detect <- matrix(NA_integer_, n, length(ids), dimnames=list(cells,ids))
  blocks <- split(seq_len(n), ceiling(seq_len(n) * ceiling(n/512) / n))
  for (j in seq_along(blocks)) {
    at <- blocks[[j]]
    first <- ptr[min(at)]
    count <- ptr[max(at)+1L] - first
    X <- new("dgCMatrix", p=as.integer(ptr[min(at):(max(at)+1L)]-first),
      i=read_span(file.path(raw_dir,"i.bin"),first,count,integer(),4),
      x=read_span(file.path(raw_dir,"x.bin"),first,count,double(),8),
      Dim=as.integer(c(length(genes),length(at))), Dimnames=list(genes,cells[at]))
    total <- Matrix::colSums(X)
    stopifnot(all(total == depth$n_counts[at]), all(total > 0))
    official <- UCell::ScoreSignatures_UCell(matrix=X, features=arm_list, maxRank=1500,
      ties.method="average", name="", ncores=1, BPPARAM=SerialParam(), chunk.size=48, force.gc=FALSE)
    stopifnot(identical(rownames(official),cells[at]), identical(colnames(official),arm_names))
    uc[at,] <- as.matrix(official)
    active_counts <- as.matrix(X[active,,drop=FALSE])
    detected <- vapply(local_index, function(ix) colSums(active_counts[ix,,drop=FALSE]>0), numeric(length(at)))
    detect[at,] <- detected
    scorable <- ids[colSums(detected>=50)>0]
    if (length(scorable)) {
      norm <- log1p(sweep(active_counts,2,total,"/")*10000)
      ref <- author_score(norm, file.path("logs",paste0(u$unit_id,"_beyondcell.log")))
      val <- ref@data
      stopifnot(setequal(rownames(val),scorable), identical(colnames(val),cells[at]))
      bc[at,scorable] <- t(val[scorable,cells[at],drop=FALSE])
      rm(ref,norm,val)
    }
    stopifnot(all(is.finite(bc[at,,drop=FALSE]) == (detected>=50)))
    rm(X,official,active_counts,detected)
    invisible(gc(verbose=FALSE))
  }
  stopifnot(all(is.finite(uc)), all(!is.na(detect)), all(is.finite(bc) == (detect>=50)))
  writeBin(as.double(uc),file.path(dest,"ucell_unrounded_arms.bin"),size=8,endian="little")
  # Exercise the actual R ASCII handoff used in the historical CRC workflow.
  con <- gzfile(file.path(dest,"ucell_arms_R.csv.gz"),"wt")
  tryCatch(write.csv(data.frame(cell_id=cells,uc,check.names=FALSE),con,row.names=FALSE,na="NA"),
           finally=close(con))
  writeBin(as.double(bc),file.path(dest,"beyondcell_author.bin"),size=8,endian="little")
  writeBin(as.integer(detect),file.path(dest,"detected_gene_count.bin"),size=2,endian="little")
  files <- c("ucell_unrounded_arms.bin","ucell_arms_R.csv.gz","beyondcell_author.bin","detected_gene_count.bin")
  audit <- list(unit_id=u$unit_id,n_native=n,n_sets=length(ids),arm_order=arm_names,
     n_eligible_by_set=as.integer(colSums(detect>=50)),names_by_set=ids,
     selection_sha256=hash("inputs/selected_six.json"),script_sha256=hash("scripts/official.R"),
     gene_sha256=hash(gene_path),cell_sha256=hash(cell_path),native_matrix_features=length(genes),
     beyondcell_input_rows=length(active),UMI_sum=sum(depth$n_counts),n_blocks=length(blocks),
     sources=list(R=as.character(getRversion()),UCell=as.character(packageVersion("UCell")),
       Matrix=as.character(packageVersion("Matrix")),Seurat=as.character(packageVersion("Seurat")),
       beyondcell_version="2.2.2",beyondcell_commit=manifest$author_commit),
     files=data.frame(name=files,sha256=unname(vapply(file.path(dest,files),hash,character(1)))))
  write_json(audit,paste0(done,".writing"),auto_unbox=TRUE,pretty=TRUE,digits=NA)
  stopifnot(file.rename(paste0(done,".writing"),done))
  cat("OFFICIAL_NATIVE",u$unit_id,n,"nuclei x",length(ids),"controls\n")
  flush.console()
}
for (i in seq_len(nrow(units))) {
  tryCatch(run_unit(units[i,]),error=function(e) {
    cat(as.character(Sys.time()),units$unit_id[i],conditionMessage(e),"\n",
        file="logs/official_errors.log",append=TRUE)
    stop(e)
  })
}
