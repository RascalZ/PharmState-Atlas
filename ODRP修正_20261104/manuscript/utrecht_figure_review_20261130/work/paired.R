# Academic Figure Skill asset confirmation: native R adaptation of
# assets/figures/PairedBoxScatter/plot_PairedBoxScatter1.R (commit 1df9940).
# Use the paired box, donor connectors and individual points. The tissues are
# paired specimens. No random jitter, new test or significance annotation.
suppressPackageStartupMessages(library(ggplot2))
library(grid)
source_file <- commandArgs(trailingOnly = TRUE)[1]
d <- read.csv(source_file, stringsAsFactors = FALSE)
d <- d[d$cycle_genes == 164, ]
stopifnot(nrow(d) == 18, length(unique(d$donor)) == 9)
d$method <- factor(d$method, levels = c("ucell_signed", "bcs"), labels = c("UCell", "Beyondcell"))
long <- rbind(
    data.frame(donor=d$donor, method=d$method, tissue="Adjacent normal", value=d$delta_normal),
    data.frame(donor=d$donor, method=d$method, tissue="Tumor", value=d$delta_tumor)
)
long$tissue <- factor(long$tissue, levels=c("Adjacent normal","Tumor"))
ink <- "#152d3d"
grey <- "#50636e"
blue <- "#2166AC"
purple <- "#762A83"
wine <- "#B2182B"
tissue_color <- c("Adjacent normal"=blue, "Tumor"=wine)
tissue_fill <- c("Adjacent normal"="#e8f1f8", "Tumor"="#f8e9ec")
skin <- theme_classic(base_size=8, base_family="Arial") +
    theme(axis.line=element_line(linewidth=.20,colour=grey),
          axis.ticks=element_line(linewidth=.18,colour=grey),axis.ticks.length=unit(1,"mm"),
          axis.text=element_text(size=7,colour=grey),axis.title=element_text(size=7.6,colour=ink),
          legend.position="none",plot.margin=margin(1,4,1,1,"mm"))

paired_plot <- function(m) {
    sub <- long[long$method == m, ]
    # Small deterministic donor offsets keep order and links identical in both methods.
    sub$x_plot <- as.numeric(sub$tissue) + (as.integer(factor(sub$donor))-5)*.014
    ggplot(sub, aes(y=value)) +
        geom_hline(yintercept=0,linewidth=.23,lty=2,colour=grey) +
        geom_boxplot(aes(x=as.numeric(tissue),group=tissue,fill=tissue),width=.27,
            outlier.shape=NA,colour="#475964",linewidth=.28) +
        geom_line(aes(x=x_plot,group=donor),colour="#A0A0A0",alpha=.78,linewidth=.34) +
        geom_point(aes(x=x_plot,colour=tissue,shape=tissue),size=1.66,alpha=.97) +
        scale_colour_manual(values=tissue_color) + scale_fill_manual(values=tissue_fill) +
        scale_shape_manual(values=c("Adjacent normal"=18,"Tumor"=16)) +
        scale_x_continuous(breaks=c(1,2),labels=levels(sub$tissue),limits=c(.62,2.38)) +
        scale_y_continuous(breaks=c(0,.05,.10,.15), labels=c("0","0.05","0.10","0.15")) +
        coord_cartesian(ylim=c(-.012,.18), expand=FALSE) +
        labs(x=NULL,y="Cell-cycle expression difference") + skin
}
d$donor_x <- as.numeric(factor(d$donor))
d$x_plot <- d$donor_x + ifelse(d$method=="UCell", -.12, .12)
difference_plot <- ggplot(d,aes(y=delta_tumor_minus_normal)) +
    geom_hline(yintercept=0,linewidth=.28,colour=grey,linetype=2) +
    geom_line(aes(x=x_plot,group=donor),colour="#a4b4be",linewidth=.36) +
    geom_point(aes(x=x_plot,colour=method,shape=method),size=1.94,stroke=.65) +
    scale_colour_manual(values=c(UCell=blue,Beyondcell=purple)) +
    scale_shape_manual(values=c(UCell=16,Beyondcell=0)) +
    scale_x_continuous(breaks=1:9,labels=sort(unique(d$donor)),limits=c(.5,9.5)) +
    scale_y_continuous(breaks=c(-.15,-.10,-.05,0,.05,.10)) +
    coord_cartesian(ylim=c(-.18,.12),expand=FALSE) +
    labs(x=NULL,y="Tumor minus adjacent normal") + skin

w <- 183
h <- 176
label <- function(x,y,s,size=8,col=ink,bold=FALSE,just="left") {
    grid.text(s,x=unit(x,"mm"),y=unit(h-y,"mm"),just=c(just,"center"),
        gp=gpar(fontfamily="Arial",fontsize=size,col=col,fontface=if(bold) "bold" else "plain"))
}
line_mm <- function(x1,x2,y) {
    grid.lines(unit(c(x1,x2),"mm"),unit(c(h-y,h-y),"mm"),gp=gpar(col="#c6d1d6",lwd=.55))
}
place <- function(p,x,y,width,height) {
    print(p,newpage=FALSE,vp=viewport(x=unit(x,"mm"),y=unit(h-y,"mm"),
                                      width=unit(width,"mm"),height=unit(height,"mm"),just=c("left","top")))
}
draw <- function() {
    grid.newpage()
    label(4,5,"Proposed supplementary figure",8.3,blue,TRUE)
    label(4,12.6,"High irinotecan signature scores mark higher cell-cycle gene expression",12.8,ink,TRUE)
    label(4,19.5,"Colorectal organoids from nine donors, each with one tumor-derived line and one line from adjacent normal tissue",8,grey)

    label(4,31,"A",10.8,blue,TRUE)
    label(9.5,31,"UCell",9.2,ink,TRUE)
    label(94,31,"B",10.8,blue,TRUE)
    label(99.5,31,"Beyondcell",9.2,ink,TRUE)
    label(4,37,"Within each line: high-score minus low-score nuclei",7.8,grey)
    label(94,37,"Each line segment connects two organoids from one donor.",7.4,grey)
    place(paired_plot("UCell"),4,41,84,48)
    place(paired_plot("Beyondcell"),94,41,84,48)
    label(4,94,"Both methods: higher cell-cycle expression in high-scoring nuclei for 9/9 adjacent-normal lines and 8/9 tumor lines.",7.9,ink,TRUE)

    label(4,107,"C",10.8,blue,TRUE)
    label(9.5,107,"Paired differences by donor",9.2,ink,TRUE)
    label(4,113.5,"Within-line contrast in the tumor-derived organoid minus the contrast in its paired adjacent-normal organoid",7.5,grey)
    place(difference_plot,4,119,118,44)
    for (i in 1:2) {
        method <- levels(d$method)[i]
        yy <- 130+(i-1)*14
        col <- c(blue,purple)[i]
        grid.points(x=unit(130,"mm"),y=unit(h-yy,"mm"),pch=c(16,0)[i],size=unit(1.8,"mm"),gp=gpar(col=col))
        label(133,yy,method,8,ink,TRUE)
        v <- mean(d$delta_tumor_minus_normal[d$method==method])
        label(133,yy+5,paste("Donor mean",formatC(v,format="f",digits=3)),7.6,grey)
    }
    label(4,169,"Expression is the depth-adjusted mean log1p(CP10k) across 164 cell-cycle genes. Each donor contributes equally to the mean.",7.3,grey)
}
cairo_pdf("Irinotecan_paired.pdf",width=w/25.4,height=h/25.4,family="Arial",bg="white")
draw()
invisible(dev.off())
png("Irinotecan_paired.png",width=w/25.4,height=h/25.4,units="in",res=300,type="cairo",bg="white")
draw()
invisible(dev.off())

