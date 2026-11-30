stopifnot(nzchar(Sys.setlocale("LC_CTYPE",".UTF-8")))
.libPaths(c(normalizePath("runtime/r_lib",winslash="/"),.libPaths()))
suppressPackageStartupMessages({
  library(chromVAR)
  library(Matrix)
  library(Biostrings)
  library(SummarizedExperiment)
  library(jsonlite)
})
BiocParallel::register(BiocParallel::SerialParam())
options(digits=17)

args <- commandArgs(TRUE)
stage <- args[1L]
motif_id <- "MA0024.3"
consensus <- "inputs/consensus"
scan_path <- file.path(consensus,"motif_atlas.csv.gz")

emit_csv <- function(x,path) {
  dest <- paste0(path,".writing")
  con <- if(endsWith(path,".gz")) gzfile(dest,"wt") else file(dest,"wt")
  write.csv(x,con,row.names=FALSE,na="")
  close(con)
  stopifnot(file.copy(dest,path,overwrite=TRUE))
  unlink(dest)
}

sparse_counts <- function(folder,q,peaks) {
  read_int <- function(name,n) {
    p <- file.path(folder,paste0(name,".bin"))
    stopifnot(file.info(p)$size==4*as.double(n))
    readBin(p,integer(),n=n,size=4L,endian="little")
  }
  shape <- scan(file.path(folder,"shape.txt"),integer(),quiet=TRUE)
  stopifnot(length(shape)==3,shape[1]==nrow(peaks),shape[2]==nrow(q))
  x <- new("dgCMatrix",Dim=shape[1:2],i=read_int("i",shape[3]),p=read_int("p",shape[2]+1L),
           x=as.numeric(read_int("x",shape[3])),Dimnames=list(as.character(peaks$peak_id),q$cell_id))
  stopifnot(all(x@x>0),all(Matrix::colSums(x)==q$peak_assignments))
  x
}

scan_atlas <- function() {
  seq <- readDNAStringSet(file.path(consensus,"peaks.fa"))
  p <- read.csv(file.path(consensus,"peak_sequence_QC.csv"),na.strings="")
  b <- unlist(read_json(file.path(consensus,"sequence_base_frequencies.json")))[c("A","C","G","T")]
  raw <- fromJSON("inputs/public/MA0024.3_JASPAR.json")
  pfm <- as.matrix(read.csv("inputs/MA0024.3_PFM.csv",row.names=1,check.names=FALSE))
  stopifnot(identical(names(seq),as.character(p$peak_id)),all(width(seq)==p$end-p$start0),
            identical(rownames(pfm),c("A","C","G","T")),raw$matrix_id==motif_id,raw$name=="E2F1",
            raw$species$tax_id==9606,all(t(vapply(raw$pfm[rownames(pfm)],identity,numeric(ncol(pfm))))==pfm),
            abs(sum(b)-1)<1e-12)
  # Independent read of widely spaced atlas rows, including the converted BED start.
  pos <- unique(c(1L,which(p$chrom!=c("",head(p$chrom,-1L))),nrow(p)))
  rg <- GenomicRanges::GRanges(p$chrom[pos],IRanges::IRanges(p$start0[pos]+1L,p$end[pos]))
  two <- rtracklayer::TwoBitFile("inputs/public/hg38.2bit")
  ref <- rtracklayer::import(two,which=rg)
  stopifnot(identical(unname(as.character(ref)),unname(as.character(seq[pos]))))
  emit_csv(p[pos,c("peak_id","chrom","start0","end")],"checks/reference_peaks_independent.csv")

  pf <- TFBSTools::PFMatrixList(TFBSTools::PFMatrix(ID=motif_id,name="E2F1",
      matrixClass="Fork head/winged helix factors",bg=b,profileMatrix=pfm))
  hits <- motifmatchr::matchMotifs(pf,seq,bg=b,p.cutoff=5e-5,out="matches")
  mm <- motifmatchr::motifMatches(hits)
  stopifnot(nrow(mm)==nrow(p),ncol(mm)==1,any(mm[,1]))
  p$motif_hit <- as.logical(mm[,1])
  p$motif_id <- motif_id
  p$p_cutoff <- 5e-5
  emit_csv(p,scan_path)
  write_json(list(status="PASS",motif_id=motif_id,PFM_species="Homo sapiens",n_peaks=nrow(p),
            n_hits=sum(p$motif_hit),n_all_ambiguous=sum(!is.finite(p$GC)),
            n_peaks_any_ambiguous=sum(p$ambiguous>0L),background_bases=as.list(b),
            positions_reference_audited=length(pos),p_cutoff=5e-5,strands="both",
            versions=list(motifmatchr=as.character(packageVersion("motifmatchr")),
                          TFBSTools=as.character(packageVersion("TFBSTools")))),
            "checks/motif_scan.json",pretty=TRUE,auto_unbox=TRUE,digits=NA)
  cat("MOTIF_SCAN",nrow(p),"peaks,",sum(p$motif_hit),"hits",length(pos),"reference rows verified\n")
}

independent_z <- function(x,hit,bg,z) {
  # Rebuild the null directly from peak rows, counting repeated sampled indices.
  total <- Matrix::colSums(x)
  p <- Matrix::rowSums(x)/sum(total)
  stopifnot(abs(sum(p)-1)<1e-12)
  good <- which(is.finite(z))
  stopifnot(length(good)>0L)
  pick <- unique(good[round(seq(1L,length(good),length.out=min(32L,length(good))))])
  observed <- Matrix::colSums(x[hit,pick,drop=FALSE])
  expected <- sum(p[hit])*total[pick]
  null <- vapply(seq_len(ncol(bg)),function(k) {
    i <- bg[hit,k]
    e <- sum(p[i])*total[pick]
    (Matrix::colSums(x[i,pick,drop=FALSE])-e)/e
  },numeric(length(pick)))
  z_again <- ((observed-expected)/expected-rowMeans(null))/apply(null,1,sd)
  error <- abs(z_again-z[pick])
  stopifnot(all(expected>=1),all(is.finite(z_again)),max(error)<1e-8)
  emit_csv(data.frame(cell_id=colnames(x)[pick],observed_motif_assignments=observed,
                   expected=expected,null_mean=rowMeans(null),null_sd=apply(null,1,sd),
                   chromVAR_Z=z[pick],independent_Z=z_again,absolute_error=error),
           "checks/P001_motif_Z_independent.csv")
  list(n=length(pick),max_absolute_error=max(error))
}

score_donor <- function(donor) {
  stopifnot(donor %in% sprintf("P%03d",1:9))
  if(donor!="P001") {
    path <- "inputs/atac/P001/motif_receipt.json"
    stopifnot(file.exists(path),identical(read_json(path)$status,"PASS"),
              file.exists("checks/P001_motif_Z_independent.csv"),
              identical(read_json("checks/P001_independent_fragment_audit.json")$status,"PASS"))
  }
  folder <- file.path("inputs/atac",donor)
  receipt <- file.path(folder,"count_receipt.json")
  status_path <- file.path(folder,"motif_receipt.json")
  result <- list(donor=donor,status="HOLD",motif_id=motif_id,
                 reason="fragment count or sequence qualification unavailable")
  finish <- function(report) {
    write_json(report,status_path,pretty=TRUE,auto_unbox=TRUE,na="null",digits=NA)
    cat("CHROMVAR",donor,report$status,if(is.null(report$n_finite_Z)) report$reason else report$n_finite_Z,"\n")
  }
  if(!file.exists(receipt) || !identical(read_json(receipt)$status,"PASS") || !file.exists(scan_path)){
    finish(result)
    return(invisible(NULL))
  }
  p <- read.csv(gzfile(scan_path),na.strings="",check.names=FALSE)
  q <- read.csv(gzfile(file.path(folder,"blind_QC.csv.gz")),na.strings="",check.names=FALSE)
  keep <- which(tolower(q$ATAC_qc)=="true")
  if(!length(keep)){
    result$reason <- "no nucleus passed the frozen fragment depth and FRiP thresholds"
    finish(result)
    return(invisible(NULL))
  }
  x <- sparse_counts(folder,q,p)[,keep,drop=FALSE]
  row <- is.finite(p$GC) & Matrix::rowSums(x)>0
  x <- x[row,,drop=FALSE]
  peak <- p[row,,drop=FALSE]
  hit <- which(peak$motif_hit)
  result$n_qc <- length(keep)
  result$n_accessible_peaks <- sum(row)
  result$n_motif_peaks <- length(hit)
  if(!length(hit) || sum(row)<2L || length(keep)<2L) {
    result$reason <- "insufficient QC nuclei or GC-defined accessible motif peaks for chromVAR"
    finish(result)
    return(invisible(NULL))
  }
  seed <- 2089800L+as.integer(substring(donor,2))
  set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  bg <- getBackgroundPeaks(x,bias=peak$GC,niterations=100L)
  expected <- as.numeric(computeExpectations(x))
  stopifnot(identical(dim(bg),as.integer(c(nrow(x),100))),all(bg>=1L&bg<=nrow(x)),
            length(expected)==nrow(x),all(expected>0),abs(sum(expected)-1)<1e-10)
  dev <- computeDeviations(x,setNames(list(hit),motif_id),background_peaks=bg,expectation=expected)
  z <- as.numeric(deviationScores(dev))
  delta <- as.numeric(deviations(dev))
  stopifnot(length(z)==length(keep),identical(colnames(x),q$cell_id[keep]))

  count_motif <- Matrix::colSums(x[hit,,drop=FALSE])
  obs_total <- Matrix::colSums(x)
  exp_motif <- sum(expected[hit])*obs_total
  q$motif_id <- motif_id
  q$chromVAR_Z <- q$corrected_deviation <- q$motif_assignments <- q$chromVAR_count_depth <- NA_real_
  q$expected_motif_assignments <- NA_real_
  q$motif_z_reason <- q$ATAC_qc_reason
  q$chromVAR_Z[keep] <- ifelse(is.finite(z),z,NA_real_)
  q$corrected_deviation[keep] <- ifelse(is.finite(delta),delta,NA_real_)
  q$motif_assignments[keep] <- count_motif
  q$chromVAR_count_depth[keep] <- obs_total
  q$expected_motif_assignments[keep] <- exp_motif
  q$motif_z_reason[keep] <- ifelse(is.finite(z),"PASS",
                                ifelse(exp_motif<1,"expected_motif_assignments_lt1","background_SD_or_Z_nonfinite"))
  emit_csv(q,file.path(folder,"chromVAR_nuclei.csv.gz"))

  use <- bg[hit,,drop=FALSE]
  log_access <- log10(Matrix::rowSums(x))
  mean_abs_delta <- function(v) mean(abs(matrix(v[use],nrow=nrow(use))-v[hit]))
  fin <- function(v) if(length(v) && any(is.finite(v))) as.numeric(quantile(v[is.finite(v)],c(.05,.5,.95))) else rep(NA_real_,3)
  by_chrom <- tapply(Matrix::rowSums(x[hit,,drop=FALSE]),peak$chrom[hit],sum)
  dominant_peak <- Matrix::rowSums(x[hit,,drop=FALSE])
  i <- which.max(dominant_peak)
  result <- c(result,list(n_finite_Z=sum(is.finite(z)),n_Z_missing_expected_lt1=sum(exp_motif<1),
             n_Z_missing_other=sum(!is.finite(z)&exp_motif>=1),seed=seed,background_repeats=ncol(bg),
             mean_background_GC_absdiff=mean_abs_delta(peak$GC),
             mean_background_log10_access_absdiff=mean_abs_delta(log_access),
             GC_motif_mean=mean(peak$GC[hit]),GC_background_mean=mean(peak$GC[use]),
             log10_access_motif_mean=mean(log_access[hit]),log10_access_background_mean=mean(log_access[use]),
             peak_set_background_overlap=mean(use %in% hit),fraction_motif_self_matches=mean(use==hit),
             Z_q05_median_q95=fin(z),motif_count_q05_median_q95=fin(count_motif),
             depth_q05_median_q95=fin(obs_total),chromosome_motif_assignment_fraction=as.list(by_chrom/sum(by_chrom)),
             top_motif_peak_id=peak$peak_id[hit[i]],top_motif_peak_fraction=max(dominant_peak)/sum(dominant_peak)))
  peak$chromVAR_expectation <- expected
  peak$peak_assignments <- Matrix::rowSums(x)
  emit_csv(peak,file.path(folder,"chromVAR_peaks.csv.gz"))
  saveRDS(list(peak_id=peak$peak_id,background_index=bg,expected=expected,seed=seed,
             motif_id=motif_id,unit="one per published fragment per overlapping consensus peak"),
          file.path(folder,"chromVAR_background.rds"),compress=TRUE)
  if(sum(is.finite(z))>0L) {
    result$status <- "PASS"
    result$reason <- ""
    if(donor=="P001") result$independent_z <- independent_z(x,hit,bg,z)
  } else {
    result$reason <- "no finite official chromVAR Z after the fixed background and expectation checks"
  }
  finish(result)
}

if(identical(stage,"scan")) {
  scan_atlas()
} else if(identical(stage,"score")) {
  score_donor(args[2])
} else stop("use scan or score P001..P009")
