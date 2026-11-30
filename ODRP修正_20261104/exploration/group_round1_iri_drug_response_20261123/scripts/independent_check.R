# Independent readxl + base-R check against unmodified GEO and screen sources.
args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(readxl))
geo <- gzfile(args[1], open="rt", encoding="UTF-8")
line <- readLines(geo, n=150, warn=FALSE)
close(geo)
field <- function(prefix, token = NULL) {
  strings <- line[startsWith(line, paste0(prefix, "\t"))]
  if (!is.null(token)) strings <- strings[grepl(token, strings, fixed=TRUE)]
  stopifnot(length(strings) == 1L)
  gsub('"', "", strsplit(strings, "\t", fixed=TRUE)[[1]][-1], fixed=TRUE)
}
tumor <- field("!Sample_source_name_ch1") == "colon carcinoma organoids"
donor <- sub("individual: patient ", "P", field("!Sample_characteristics_ch1", "individual: patient"), fixed=TRUE)
tag <- field("!Sample_title")
line_key <- sub("^p([0-9]+)t([ab]?)$", "P\\1\\2", tag[tumor])
stopifnot(!anyDuplicated(line_key), sum(tumor)==22L)
manifest <- data.frame(organoid=line_key, donor=donor[tumor], gsm=field("!Sample_geo_accession")[tumor])
d <- suppressMessages(read_excel(args[2], sheet="Supplemental Table S2b", col_names=FALSE, col_types="text",.name_repair="minimal"))
rows <- which(d[[2]]=="1088")
source_keys <- data.frame(organoid=d[[1]][rows], source_row=rows, IC50=as.numeric(d[[5]][rows]), AUC=as.numeric(d[[7]][rows]))
hits <- merge(source_keys, manifest, by="organoid", all.x=TRUE)
stopifnot(all(complete.cases(hits)), nrow(hits)==length(rows), all(is.finite(hits$IC50)), all(is.finite(hits$AUC)))
write.csv(hits[order(hits$source_row),], args[3],row.names=FALSE)

