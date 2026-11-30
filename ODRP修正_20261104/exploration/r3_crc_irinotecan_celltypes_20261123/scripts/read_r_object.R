# Read only the author-exported cell metadata and inspect the PDO reference before freezing selection.
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))
a <- commandArgs(TRUE)
stopifnot(length(a)==2)
mode <- a[1]
ref <- a[2]
refloc <- file.path("inputs/reference",ref)
r <- new.env(parent=emptyenv())
nm <- load(gzfile(refloc),envir=r)
obj <- nm[vapply(nm,function(v)inherits(r[[v]],"Seurat"),logical(1))]
cat("REF_SERIALIZED",ref,"OBJECTS",paste(nm,collapse=","),"\n")
stopifnot(length(obj)==1)
s <- r[[obj[1]]]
m <- s@meta.data
stopifnot(identical(rownames(m),colnames(s)),!anyDuplicated(rownames(m)))
l <- names(s@assays)
cat("REF_OBJECT",obj,"size",nrow(m),"assays",paste(l,collapse=","),"metadata",paste(colnames(m),collapse=","),"\n")
if(mode=="inspect"){
  for(k in colnames(m)) {
    val <- unique(m[[k]])
    if(length(val)<=45)cat(k," ",paste(val,collapse=" | "),"\n")
  }
  cols <- Filter(function(x)is.atomic(m[[x]]),names(m))
  dir.create("inputs/reference/extracted",showWarnings=FALSE)
  path <- file.path("inputs/reference/extracted",paste0(ref,"_metadata.csv.gz"))
  h <- gzfile(path,"wt")
  write.csv(data.frame(ref_cell=rownames(m),m[,cols,drop=FALSE],check.names=FALSE),h,na="",row.names=FALSE)
  close(h)
} else if(mode=="panel") {
  # Gene and cell scope already written from the frozen reference protocol before extraction.
  p <- read.csv("inputs/reference/fixed_features.csv",stringsAsFactors=FALSE)
  cells <- read.csv("inputs/reference/qualified_control_cells.csv",stringsAsFactors=FALSE)$ref_cell
  stopifnot("RNA" %in% l,!anyDuplicated(cells),all(cells %in% rownames(m)))
  assay <- s[["RNA"]]
  layers <- Layers(assay)
  collection <- grep("^counts($|[_.])",layers,value=TRUE)
  cat("REF_RNA_LAYERS",paste(layers,collapse=","),"\n")
  stopifnot(length(collection)>0L)
  pieces <- list()
  common <- p$gene
  for(layer in collection) {
    x <- LayerData(assay,layer=layer)
    stopifnot(!anyDuplicated(rownames(x)),!anyDuplicated(colnames(x)))
    this <- intersect(cells,colnames(x))
    if(length(this)) {
      common <- intersect(common,rownames(x))
      pieces[[layer]] <- as(x[intersect(p$gene,rownames(x)),this,drop=FALSE],"dgCMatrix")
    }
  }
  stopifnot(length(pieces)>0L)
  v <- do.call(cbind,lapply(pieces,function(a)a[common,,drop=FALSE]))
  stopifnot(ncol(v)==length(cells),!anyDuplicated(colnames(v)),all(cells %in% colnames(v)))
  v <- as(v[,cells,drop=FALSE],"dgCMatrix")
  stopifnot(all(is.finite(v@x)),all(v@x>=0),all(v@x==floor(v@x)),identical(colnames(v),cells))
  file <- gzfile("inputs/reference/extracted/control_panel.csv.gz","wt")
  write.csv(data.frame(ref_cell=cells,t(as.matrix(v)),check.names=FALSE),file,row.names=FALSE,na="")
  close(file)
  cat("REF_PANEL",nrow(v),ncol(v),"\n")
} else stop("invalid mode")
