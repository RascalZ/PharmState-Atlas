# Independent reconstruction of all nine shared-tail M2 fits from original RNA and fragment-axis tables.
opt<-options(digits=17)
readg<-function(p){c<-gzfile(p,"rt");on.exit(close(c));read.csv(c,check.names=FALSE,na.strings="")}
rna_col<-"cycle_program__common_raw4_remove_all11"
r<-read.csv("../r3_cycle_overlap_and_controls_20261120/inputs/unit_roster.csv",na.strings="")
r<-r[r$dataset_id=="GSE294559",]
e<-read.csv("tables/ATAC_effects.csv",na.strings="")
saved<-readg("support/depth_supported_cells.csv.gz");saved<-saved[saved$model=="M2",]
out<-list()
for (i in seq_len(nrow(r))){
 u<-r[i,];p<-sub(".*::","",u$donor_id)
 original<-readg(file.path("../r3_cycle_overlap_and_controls_20261120",u$input_file))
 axis<-file.path("../r3_irinotecan_crc_multiome_20261120/inputs/atac",p)
 blind<-readg(file.path(axis,"blind_QC.csv.gz"));z<-readg(file.path(axis,"chromVAR_nuclei.csv.gz"))
 j<-match(original$cell_id,blind$cell_id);k<-match(original$cell_id,z$cell_id)
 stopifnot(!anyNA(j),!anyNA(k),!anyDuplicated(j),!anyDuplicated(k),identical(blind$barcode[j],z$barcode[k]))
 U<-original[["sig-20898__ucell_signed__label"]];B<-original[["sig-20898__bcs__label"]]
 G<-as.integer(U=="pred_S"&B=="pred_S");sel<-G==1|(U=="pred_R"&B=="pred_R")
 F<-log1p(blind$usable_fragments[j]);L<-log1p(original$n_counts)
 Y<-original[[rna_col]];Z<-z$chromVAR_Z[k]
 ok<-sel&tolower(blind$ATAC_qc[j])=="true"&is.finite(Y)&is.finite(Z)&is.finite(F)&is.finite(L)
 bound<-function(x){a<-quantile(x[ok&G==1],c(.05,.95));b<-quantile(x[ok&G==0],c(.05,.95));c(max(a[1],b[1]),min(a[2],b[2]))}
 a<-bound(L);b<-bound(F)
 use<-ok&L>=a[1]&L<=a[2]&F>=b[1]&F<=b[2]
 ids<-saved[saved$unit_id==u$unit_id,];stopifnot(setequal(original$cell_id[use&G==1],ids$cell_id[ids$arm=="S"]),
        setequal(original$cell_id[use&G==0],ids$cell_id[ids$arm=="R"]))
 df<-data.frame(Y,Z,G,L,F)[use,,drop=FALSE];rr<-e[e$unit_id==u$unit_id,]
 if(nrow(rr)!=1 || rr$status!="eligible_support")stop("Unexpected archived support status")
 cy<-unname(coef(lm(Y~G+splines::ns(L,3)+splines::ns(F,3),data=df))["G"])
 ac<-unname(coef(lm(Z~G+splines::ns(L,3)+splines::ns(F,3),data=df))["G"])
 stopifnot(abs(cy-rr$effect164)<1e-12,abs(ac-rr$effect_ATAC_Z)<1e-12)
 out[[i]]<-data.frame(unit_id=u$unit_id,S=sum(df$G),R=sum(1-df$G),same_native_ids=TRUE,
      RNA_independent=cy,ATAC_independent=ac,RNA_abs_error=abs(cy-rr$effect164),ATAC_abs_error=abs(ac-rr$effect_ATAC_Z))
}
write.csv(do.call(rbind,out),"checks/independent_nine_M2.csv",row.names=FALSE,na="")
cat("INDEPENDENT_M2",length(out),"joint native supports\n")
