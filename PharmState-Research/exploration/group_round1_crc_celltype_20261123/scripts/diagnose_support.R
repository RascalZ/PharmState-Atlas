# Replay archived 164-gene support without reading outcome values or fitting effects.
argv <- commandArgs(trailingOnly=TRUE)
stopifnot(length(argv)==1L)
out <- argv[1]
stopifnot(basename(out)=="group_round1_crc_celltype_20261123",
          dir.exists(file.path(out,"tables")),file.exists("scripts/type_support.R"))
Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
options(warn=1)
source("scripts/type_support.R")

read_table <- function(path) read.csv(path, check.names=FALSE, na.strings="")
read_gzip <- function(path) {
  handle <- gzfile(path,open="rt")
  on.exit(close(handle))
  read.csv(handle,check.names=FALSE,na.strings="")
}
emit <- function(object, relative) write.csv(object, file.path(out,relative), row.names=FALSE, na="")
show_depth <- function(d) if (length(d)) range(d) else c(NA_real_,NA_real_)
same_number <- function(a,b) {
  stopifnot(length(a)==length(b))
  all(is.na(a)==is.na(b)) && all(abs(a[!is.na(a)]-b[!is.na(b)]) < 1e-9)
}
one <- function(d) {
  stopifnot(nrow(d)==1L)
  d
}

archive <- study_tables()
u <- archive$units
original <- archive$old[archive$old$version==main_version,,drop=FALSE]
labels <- read_gzip("support/nucleus_labels.csv.gz")
den <- read_table("tables/denominators.csv")
told <- read_table("tables/type_eligibility.csv")
positions <- read_table("tables/donor_positions.csv")
effect_archive <- read_table("tables/type_effects.csv")
told$archive_csv_line <- seq_len(nrow(told))+1L
stopifnot(nrow(u)==18L,nrow(original)==36L,nrow(den)==36L,nrow(told)==90L,
          nrow(labels)==83152L,!anyDuplicated(labels$cell_id))

counts <- type_counts <- label_counts <- list()
for (i in seq_len(nrow(u))) {
  unit <- u[i,]
  key <- unit$unit_id
  entity <- u[i,c("unit_id","donor","tissue","gsm","library"),drop=FALSE]
  row.names(entity) <- NULL
  ledger <- labels[labels$unit_id==key,,drop=FALSE]
  cell_key <- paste(unit$gsm,unit$library,ledger$native_barcode,sep="::")
  stopifnot(identical(ledger$cell_id,cell_key),all(grepl("^[ACGT]{16}-1$",ledger$native_barcode)),
            !anyDuplicated(ledger$native_barcode),identical(ledger$row_index,seq_len(nrow(ledger))),
            all(ledger$donor==unit$donor),all(ledger$tissue==unit$tissue),
            all(ledger$gsm==unit$gsm),all(ledger$library==unit$library),
            all(ledger$author_match_status=="no_public_keyed_author_labels"))
  method_labels <- paste0(sig,"__",c("ucell_signed","bcs"),"__label")
  names(method_labels) <- c("ucell_signed","bcs")
  case <- read_case(unit$case_path,c("cell_id","D","n_counts",unname(method_labels)))
  stopifnot(identical(case$cell_id,cell_key),all(is.finite(case$D)))
  b <- read_gzip(paste0("support/original_B/",key,".csv.gz"))
  b <- b[b$version==main_version,,drop=FALSE]
  for (m in names(method_labels)) {
    z <- b[b$method==m,,drop=FALSE]
    raw_group <- case[[method_labels[[m]]]]
    key_row <- z$row_index
    low <- z$G==0L
    high <- z$G==1L
    orig <- one(original[original$unit_id==key & original$method==m,,drop=FALSE])
    archived_n <- one(den[den$unit_id==key & den$method==m,,drop=FALSE])
    archived_position <- one(positions[positions$unit_id==key & positions$method==m,,drop=FALSE])
    nb <- c(sum(high),sum(low))
    raw_counts <- c(sum(raw_group=="pred_S",na.rm=TRUE),sum(raw_group=="pred_R",na.rm=TRUE))
    stopifnot(!anyDuplicated(key_row),all(low|high),
              identical(z$cell_id,ledger$cell_id[key_row]),same_number(z$D,case$D[key_row]),
              all(z$RNA_UMI==case$n_counts[key_row]),
              all(raw_group[key_row]==ifelse(z$G==1L,"pred_S","pred_R")),
              all(raw_counts==c(orig$actual_original_S,orig$actual_original_R)),
              all(nb==c(orig$actual_support_S,orig$actual_support_R)),
              nrow(ledger)==archived_n$n_native)
    observed <- ledger[key_row,,drop=FALSE]
    accepted <- observed$lineage!="unknown"
    known <- c(sum(high & accepted),sum(low & accepted))
    stopifnot(all(known==c(archived_n$B_reference_labelled_S,archived_n$B_reference_labelled_R)))
    hspan <- show_depth(z$D[high])
    lspan <- show_depth(z$D[low])
    upper <- floor(min(nb)/100)
    counts[[length(counts)+1L]] <- cbind(entity,data.frame(
      method=m,n_cellranger_filtered_GEX=nrow(ledger),n_finite_score=archived_n$n_finite,
      n_unscored=archived_n$unscored,n_tied_score_boundary=archived_n$boundary_tie,
      n_matched_author_label=0L,n_unmatched_author_label=nrow(ledger),
      n_explicit_author_unclassified=NA_integer_,n_author_final_QC_pass=NA_integer_,
      n_reference_assigned_all=sum(ledger$lineage!="unknown"),n_reference_unknown_all=sum(ledger$lineage=="unknown"),
      group_high=raw_counts[1],group_low=raw_counts[2],B_high=nb[1],B_low=nb[2],
      B_D_shared_low=orig$depth_low,B_D_shared_high=orig$depth_high,
      B_high_observed_D_min=hspan[1],B_high_observed_D_max=hspan[2],
      B_low_observed_D_min=lspan[1],B_low_observed_D_max=lspan[2],
      B_reference_assigned_high=known[1],B_reference_assigned_low=known[2],
      B_reference_unknown_high=nb[1]-known[1],B_reference_unknown_low=nb[2]-known[2],
      max_disjoint_types_at_100_per_arm=upper,
      current_qualified_types=archived_position$n_types,
      current_within_type_status=archived_position$status_position,
      current_composition_hold_reason=archived_position$composition_hold_reason,
      archived_unit_source=paste0("support/original_B/",key,".csv.gz")
    ))
    if (nrow(z)) {
      label_arm <- data.frame(arm=ifelse(high,"high","low"),lineage=observed$lineage,
                              label_status=observed$transfer_status,n=1L)
      arm_counts <- aggregate(n~arm+lineage+label_status,label_arm,sum)
      label_counts[[length(label_counts)+1L]] <- cbind(entity,method=m,arm_counts)
    }
    types <- told[told$unit_id==key & told$method==m,,drop=FALSE]
    for (j in seq_len(nrow(types))) {
      previous <- types[j,]
      type <- previous$lineage
      if (!previous$reference_lineage_valid) {
        type_counts[[length(type_counts)+1L]] <- previous
        next
      }
      take <- z[observed$lineage==type,,drop=FALSE]
      gate <- depth_gate(take)$facts
      for (field in setdiff(names(gate),c("hold_reason","design_reason"))) {
        stopifnot(same_number(as.numeric(gate[[field]]),as.numeric(previous[[field]])))
        previous[[field]] <- gate[[field]]
      }
      old_reason <- if (is.na(previous$hold_reason)) "" else previous$hold_reason
      stopifnot(identical(old_reason,gate$hold_reason))
      previous$hold_reason <- gate$hold_reason
      type_counts[[length(type_counts)+1L]] <- previous
    }
  }
}

all_conditions <- do.call(rbind,counts)
all_types <- do.call(rbind,type_counts)
assigned <- all_types[all_types$reference_lineage_valid,,drop=FALSE]
assigned$first_block <- ifelse(
  pmin(assigned$S_before_depth,assigned$R_before_depth)<100L,"before_type_depth_tail_lt100",
  ifelse(pmin(assigned$S_after_depth,assigned$R_after_depth)<100L,"after_type_depth_tail_lt100",
         ifelse(assigned$status_pre_outcome=="depth_eligible","depth_support_pass","other_depth_gate"))
)
stopifnot(nrow(all_conditions)==36L,nrow(all_types)==90L,nrow(assigned)==54L,
          sum(assigned$first_block=="before_type_depth_tail_lt100")==51L,
          sum(assigned$first_block=="after_type_depth_tail_lt100")==1L,
          sum(assigned$first_block=="depth_support_pass")==2L)

pkey <- "GSE294559_P006_normal"
p006 <- one(u[u$unit_id==pkey,,drop=FALSE])
p_frozen <- read_gzip("support/final_models/GSE294559_P006_normal.csv.gz")
pass <- effect_archive[effect_archive$unit_id==pkey & effect_archive$lineage=="absorptive",]
stopifnot(nrow(pass)==2L,all(pass$status_within=="estimated"),all(p_frozen$lineage=="absorptive"))
shared <- length(intersect(p_frozen$cell_id[p_frozen$method=="ucell_signed"],
                           p_frozen$cell_id[p_frozen$method=="bcs"]))
p006_rows <- lapply(c("ucell_signed","bcs"),function(m) {
  q <- one(pass[pass$method==m,])
  o <- one(positions[positions$unit_id==pkey & positions$method==m,])
  f <- p_frozen[p_frozen$method==m,]
  stopifnot(sum(f$G==1)==q$final_S,sum(f$G==0)==q$final_R)
  data.frame(donor=p006$donor,tissue=p006$tissue,gsm=p006$gsm,library=p006$library,
             method=m,lineage=q$lineage,B_high=o$original_B_S,B_low=o$original_B_R,
             type_high_before_depth=q$S_before_depth,type_low_before_depth=q$R_before_depth,
             type_final_high=q$final_S,type_final_low=q$final_R,depth_low=q$depth_low,depth_high=q$depth_high,
             original_delta_archive=o$original_B_164_M1,type_delta_archive=q$within_type_delta,
             n_shared_between_methods=shared,composition_status="HOLD_only_one_supported_type")
})
stopifnot(shared==466L)
emit(all_conditions,"tables/donor_tail_capacity.csv")
emit(do.call(rbind,label_counts),"tables/B_support_label_status.csv")
emit(all_types,"tables/all_planned_type_positions.csv")
emit(assigned,"tables/normal_ref_depth_replay.csv")
emit(do.call(rbind,p006_rows),"tables/P006_frozen_replay.csv")
cat("36 conditions, 90 planned type rows, 54 numerical gates replayed, P006 two methods verified.\n")
