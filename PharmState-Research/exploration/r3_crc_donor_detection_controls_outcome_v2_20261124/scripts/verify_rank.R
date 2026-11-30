# Rank check from independently estimated unit effects, without importing Python group means.
options(digits=17)
loadcsv <- function(name) read.csv(file.path("tables",paste0(name,".csv")),stringsAsFactors=FALSE,check.names=FALSE)
ind <- read.csv("checks/independent_unit_models.csv",stringsAsFactors=FALSE)
banks <- loadcsv("bank_summary"); donors <- loadcsv("donor_summary"); leave <- loadcsv("leave_one_donor")
raw <- ind[ind$bank=="REAL",c("unit_id","independent_coefficient")]
names(raw)[2]<-"real"
covered <- function(tab,n,take=NULL) {
  if(!is.null(take))tab<-tab[tab$set_id %in% take,,drop=FALSE]
  if(!nrow(tab))return(data.frame(id=character(),ctrl=numeric(),real=numeric()))
  values<-lapply(split(tab,tab$set_id),function(a) {
    if(nrow(a)!=n || length(unique(a$unit_id))!=n)return(NULL)
    data.frame(id=a$set_id[1],ctrl=mean(a$independent_coefficient),real=mean(a$real))
  })
  do.call(rbind,values)
}
one <- function(x,expected,level,who,rule,bank) {
  stopifnot(nrow(expected)==1)
  m<-nrow(x); k<-sum(x$ctrl>=x$real)
  qs<-as.numeric(quantile(x$ctrl,c(0,.025,.25,.5,.75,.975,1),type=7))
  refs<-unlist(expected[c("control_min","control_p025","control_q25","control_median","control_q75","control_p975","control_max")])
  stopifnot(m==expected$rank_m,k==expected$rank_k,max(abs(refs-qs))<1e-11,abs((k+1)/(m+1)-expected$smoothed_upper)<1e-14,
            abs(min(x$real)-expected$real_min)<1e-11,abs(max(x$real)-expected$real_max)<1e-11)
  data.frame(bank=bank,level=level,donor=who,denominator_rule=rule,independent_k=k,independent_m=m,
             independent_control_p025=qs[2],independent_control_median=qs[4],independent_control_p975=qs[6],
             max_abs_distribution_error=max(abs(refs-qs)))
}
out<-list()
for(bank in c("A","B")) {
  joined<-merge(ind[ind$bank==bank,],raw,by="unit_id")
  z<-joined[is.finite(joined$independent_coefficient)&is.finite(joined$real),]
  all9<-covered(z,9)
  out[[length(out)+1L]]<-one(all9,banks[banks$bank==bank,],"full_nine","","full_nine",bank)
  for(unit in raw$unit_id) {
    donor<-paste0("GSE294559::",sub(".*_","",unit))
    s<-z[z$unit_id==unit,]
    d<-data.frame(ctrl=s$independent_coefficient,real=s$real)
    out[[length(out)+1L]]<-one(d,donors[donors$bank==bank & donors$donor_id==donor,],"single_donor",donor,"eligible_unit",bank)
    for(rule in c("fixed_full_nine","all_covering_eight")) {
      included<-if(rule=="fixed_full_nine")all9$id else NULL
      left<-covered(z[z$unit_id!=unit,],8,included)
      expected<-leave[leave$bank==bank & leave$omitted_donor==donor & leave$denominator_rule==rule,]
      out[[length(out)+1L]]<-one(left,expected,"leave_one_out",donor,rule,bank)
    }
  }
}
z<-do.call(rbind,out)
stopifnot(nrow(z)==56L)
write.csv(z,"checks/independent_ranks.csv",row.names=FALSE,na="")
cat("R verified 2 complete-nine rankings, 18 single-donor rankings and 36 leave-one rankings.\n")
