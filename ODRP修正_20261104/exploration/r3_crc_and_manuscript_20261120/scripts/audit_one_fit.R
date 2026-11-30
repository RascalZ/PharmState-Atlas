args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==7)
d <- read.csv(gzfile(args[1]),check.names=FALSE,na.strings="")
Y <- d[[paste0("cycle_program__",args[4])]]
D <- log1p(d$n_counts)
lab <- d[[paste(args[2],args[3],"label",sep="__")]]
score <- d[[paste(args[2],args[3],"score",sep="__")]]
complete <- is.finite(Y) & is.finite(D) & is.finite(score)
S <- complete & lab=="pred_S"
R <- complete & lab=="pred_R"
lo <- max(quantile(D[S],.05,type=7),quantile(D[R],.05,type=7))
hi <- min(quantile(D[S],.95,type=7),quantile(D[R],.95,type=7))
select <- (S|R) & D>=lo & D<=hi
z <- data.frame(Y=Y[select],D=D[select],G=as.numeric(S[select]))
stopifnot(sum(z$G==1)==as.numeric(args[5]),sum(z$G==0)==as.numeric(args[6]))
model <- lm(Y~G+splines::ns(D,df=3),data=z,na.action=na.fail)
coef <- unname(coef(model)["G"])
stopifnot(is.finite(coef),abs(coef-as.numeric(args[7]))<1e-12)
cat("INDEPENDENT_OLS",format(coef,digits=17),"S",sum(z$G==1),"R",sum(z$G==0),"\n")
