# Record the scientific and reference input runtimes.
suppressPackageStartupMessages(library(jsonlite))
packages <- c("Matrix","Seurat","SeuratObject","jsonlite","splines")
write_json(list(R=R.version.string,platform=R.version$platform,
                packages=as.list(setNames(sapply(packages,function(x)as.character(packageVersion(x))),packages))),
           "checks/R_runtime.json",auto_unbox=TRUE,pretty=TRUE)
