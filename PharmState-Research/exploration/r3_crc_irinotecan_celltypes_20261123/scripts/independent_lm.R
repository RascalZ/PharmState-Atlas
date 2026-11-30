# The audit does not import the production gate or design functions.
s <- jsonlite::fromJSON("checks/independent_donor_raw_receipt.json")
if(s$status=="NO_TYPE_ESTIMATE") quit(save="no",status=0)
z <- read.csv(gzfile("checks/independent_donor_raw_counts.csv.gz"),check.names=FALSE,na.strings="")
p <- read.csv("tables/type_effects.csv",check.names=FALSE,na.strings="")
p <- p[p$unit_id==s$unit_id & p$status_within=="estimated",,drop=FALSE]
w <- read.csv("tables/type_weights.csv",check.names=FALSE,na.strings="")
w <- w[w$unit_id==s$unit_id,,drop=FALSE]
out <- list()
for(i in seq_len(nrow(p))) {
  row <- p[i,]
  a <- z[z$lineage==row$lineage & z$method==row$method,,drop=FALSE]
  fit <- lm(Y164 ~ G+splines::ns(D,df=3),data=a)
  S <- mean(predict(fit,data.frame(G=1,D=a$D)))
  R <- mean(predict(fit,data.frame(G=0,D=a$D)))
  diff <- S-R
  b <- w[w$method==row$method & w$lineage==row$lineage,,drop=FALSE]
  own <- b$p_S*S-b$p_R*R
  common <- b$common_weight*diff
  stopifnot(abs(diff-row$within_type_delta)<1e-12,abs(diff-coef(fit)[["G"]])<1e-12,
            nrow(b)==1L,abs(own-b$own_component)<1e-12,abs(common-b$common_component)<1e-12,
            sum(a$G==1)==b$S_type,sum(a$G==0)==b$R_type)
  out[[i]] <- data.frame(unit_id=row$unit_id,donor=row$donor,tissue=row$tissue,method=row$method,
    lineage=row$lineage,S=sum(a$G==1),R=sum(a$G==0),mean_S=S,mean_R=R,contrast=diff,
    coefficient_G=coef(fit)[["G"]],common_weight=b$common_weight,own_component=own,
    common_component=common,error=diff-row$within_type_delta)
}
o <- do.call(rbind,out)
write.csv(o,"checks/independent_donor_lm.csv",row.names=FALSE,na="")
cat("INDEPENDENT_LM",s$unit_id,nrow(o),max(abs(o$error)),"\n")
