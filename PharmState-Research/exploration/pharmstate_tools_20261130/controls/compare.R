args <- commandArgs(TRUE)
tmp <- args[1]
unit <- args[2]
study <- args[3]
options(digits=17)
source("../../cross_cancer_state_refinement_20261110/support_lib.R")
cells <- read.csv(gzfile(file.path("../case/cells", paste0(unit,".csv.gz"))), check.names=FALSE)
meta <- read.csv(file.path(tmp,"meta.csv"), stringsAsFactors=FALSE)
prefix <- file.path("../../r3_irinotecan_matched_signature_controls_20261123/scores/controls",unit)
n <- nrow(cells)
# The archived code uses 0=outside, 1=joint low, 2=joint high.
frame <- function(group, score) {
    data.frame(D=cells$D,cycle_program__common_raw4_remove_all11=cells$cycle164,
        set__joint__label=c("outside","pred_R","pred_S")[group+1L],set__joint__score=score)
}
spec <- list(unit_id=unit,donor_id=unit,dataset_id=study,cohort="all",
    version="common_raw4_remove_all11",signature_id="set",method="joint",program="repair",base_model="M2")
estimate <- function(df, y) {
    df$repair__common_raw4_remove_all11 <- y
    z <- preflight(df,spec)
    eff <- NA_real_
    if(z$summary$status=="eligible_support") {
        ix <- z$support
        X <- design(df[ix,,drop=FALSE],spec,z$bases)$X
        eff <- lm.fit(X,y[ix])$coefficients[["G"]]
        stopifnot(is.finite(eff))
    }
    list(effect=eff,reason=z$summary$reason)
}
main <- function(){
    scores <- file(file.path(prefix,"ucell.bin"),"rb")
    groups <- file(file.path(prefix,"joint.bin"),"rb")
    outcomes <- file(file.path(tmp,"response.bin"),"rb")
    on.exit({close(scores);close(groups);close(outcomes)})
    real <- frame(cells$joint,cells$score)
    seen <- new.env()
    result <- vector("list",nrow(meta))
    for(j in seq_len(nrow(meta))){
        g <- readBin(groups,integer(),size=1,signed=FALSE,n=n)
        s <- readBin(scores,numeric(),size=8,endian="little",n=n)
        y <- readBin(outcomes,numeric(),size=8,endian="little",n=n)
        stopifnot(length(y)==n,length(g)==n,length(s)==n,all(is.finite(y)))
        a <- b <- list(effect=NA_real_,reason="unqualified grouping or readout coverage")
        if(meta$eligible[j]){
            token <- paste0("genes_",meta$genes[j])
            if(!exists(token,envir=seen,inherits=FALSE)) assign(token,estimate(real,y),envir=seen)
            a <- get(token,envir=seen,inherits=FALSE)
            b <- estimate(frame(g,s),y)
        }
        result[[j]] <- data.frame(set_id=meta$set_id[j],overlap_n=meta$overlap_n[j],
            readout_n=meta$readout_n[j],real=a$effect,control=b$effect,
            real_reason=a$reason,control_reason=b$reason)
    }
    write.csv(do.call(rbind,result),file.path(tmp,"effects.csv"),row.names=FALSE,na="")
}
main()

