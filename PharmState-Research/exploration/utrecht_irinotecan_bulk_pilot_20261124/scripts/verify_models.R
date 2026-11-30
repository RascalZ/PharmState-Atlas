# Reconstruct the paired inputs independently, then refit the unpenalised models using R's QR solver.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
task <- normalizePath(args[1], winslash = "/")
exploration <- dirname(task)
read_csv <- function(path) read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
table_csv <- function(name) read_csv(file.path(task, "tables", name))
scope <- jsonlite::fromJSON(file.path(task, "audit", "scientific_scope.json"))
stopifnot(scope$decision == "APPROVED_UTRECHT_EXPLORATORY", nzchar(scope$decision_source))

# Line, donor and GSM are read from the source GEO header. Drug rows come directly from the author workbook.
matrix_path <- file.path(exploration, "group_round1_iri_drug_response_20261123", "sources",
                         "geo", "GSE64392_series_matrix.txt.gz")
stream <- gzfile(matrix_path, open = "rt", encoding = "UTF-8")
header <- readLines(stream, n = 150, warn = FALSE)
close(stream)
metadata <- function(field, qualifier = NULL) {
  text <- header[startsWith(header, paste0(field, "\t"))]
  if (!is.null(qualifier)) text <- text[grepl(qualifier, text, fixed = TRUE)]
  stopifnot(length(text) == 1L)
  gsub('"', "", strsplit(text, "\t", fixed = TRUE)[[1]][-1], fixed = TRUE)
}
tumor <- metadata("!Sample_source_name_ch1") == "colon carcinoma organoids"
titles <- metadata("!Sample_title")[tumor]
ids <- metadata("!Sample_characteristics_ch1", "individual: patient")[tumor]
identity <- data.frame(
  pdo = sub("^p([0-9]+)t([ab]?)$", "P\\1\\2", titles),
  donor = sub("individual: patient ", "P", ids, fixed = TRUE),
  gsm = metadata("!Sample_geo_accession")[tumor]
)
stopifnot(nrow(identity) == 22L, !anyDuplicated(identity$pdo), !anyDuplicated(identity$gsm))

read_author_drug <- function() {
  original <- file.path(exploration, "group_round3_utrecht_auc_20261123", "sources", "biostudies_S2.xlsx")
  disposable <- tempfile(fileext = ".xlsx")
  on.exit(unlink(disposable), add = TRUE)
  stopifnot(file.copy(original, disposable))
  cells <- suppressMessages(readxl::read_excel(disposable, sheet = "Supplemental Table S2b",
                    col_names = FALSE, col_types = "text", .name_repair = "minimal"))
  i <- which(cells[[2L]] == "1088")
  stopifnot(length(i) == 60L, all(cells[[3L]][i] == "Irinotecan"),
            all(as.numeric(cells[[4L]][i]) == 5))
  data.frame(pdo = cells[[1L]][i], s2b_row = i, auc = as.numeric(cells[[7L]][i]))
}
drug <- read_author_drug()
stopifnot(all(is.finite(drug$auc)), all(drug$pdo %in% identity$pdo))
line_y <- aggregate(auc ~ pdo, drug, median)
names(line_y)[2] <- "auc_median"
sc <- read_csv(file.path(task, "audit", "R_score_readback_19.csv"))
r <- merge(merge(line_y, identity, by = "pdo"), sc[, c("pdo", "gsm", "C_R", "S_R")], by = c("pdo", "gsm"))
stopifnot(nrow(r) == 19L, length(unique(r$donor)) == 18L, !anyDuplicated(r$pdo),
          setequal(r$pdo[r$donor == "P19"], c("P19a", "P19b")), all(complete.cases(r)))
names(r)[names(r) == "C_R"] <- "cycle_rank"
names(r)[names(r) == "S_R"] <- "signature_rank"

# Fitting with raw predictor units is prediction-equivalent to training-fold rescaling for full-rank WLS with an intercept.
refit <- function(z) {
  pred0 <- pred1 <- numeric(nrow(z))
  for (h in unique(z$donor)) {
    held <- z$donor == h
    train <- z[!held, ]
    train$weight <- 1 / as.numeric(table(train$donor)[train$donor])
    stopifnot(all(abs(tapply(train$weight, train$donor, sum) - 1) < 1e-12))
    m0 <- lm(auc_median ~ cycle_rank, data = train, weights = weight)
    m1 <- lm(auc_median ~ cycle_rank + signature_rank, data = train, weights = weight)
    stopifnot(m0$rank == 2L, m1$rank == 3L)
    pred0[held] <- predict(m0, newdata = z[held, ])
    pred1[held] <- predict(m1, newdata = z[held, ])
  }
  e0 <- tapply(abs(z$auc_median - pred0), z$donor, mean)
  e1 <- tapply(abs(z$auc_median - pred1), z$donor, mean)
  list(p0 = pred0, p1 = pred1, e0 = e0, e1 = e1, mae0 = mean(e0), mae1 = mean(e1), delta = mean(e0 - e1))
}
full <- refit(r)
donors <- sort(unique(r$donor))
deleted <- do.call(rbind, lapply(donors, function(h) {
  v <- refit(r[r$donor != h, ])
  data.frame(deleted_donor = h, mae0 = v$mae0, mae1 = v$mae1, delta = v$delta)
}))

# Open the Python result tables only after all independent estimates have been calculated.
pred <- table_csv("real_line_predictions_19.csv")
pred <- pred[match(r$pdo, pred$pdo), ]
ref <- table_csv("real_donor_errors_18.csv")
d <- table_csv("real_donor_deletions_18.csv")
d <- d[match(deleted$deleted_donor, d$deleted_donor), ]
summary <- jsonlite::fromJSON(file.path(task, "audit", "real_validation.json"))
stopifnot(nrow(pred) == 19L, nrow(ref) == 18L, nrow(d) == 18L, !anyDuplicated(ref$donor),
          identical(r$gsm, pred$gsm), identical(r$donor, pred$donor),
          identical(d$deleted_donor, deleted$deleted_donor), setequal(ref$donor, donors))
n_records <- table(drug$pdo)
same_rows <- vapply(seq_len(nrow(pred)), function(i) {
  identical(paste(drug$s2b_row[drug$pdo == pred$pdo[i]], collapse = "|"), pred$s2b_rows[i])
}, logical(1))
stopifnot(all(same_rows), all(pred$n_repeats == as.numeric(n_records[pred$pdo])))
max_abs <- function(...) max(abs(c(...)))
err_x <- max_abs(r$cycle_rank - pred$cycle_rank, r$signature_rank - pred$signature_rank)
err_y <- max_abs(r$auc_median - pred$auc_median)
a <- max_abs(full$p0 - pred$prediction_cycle, full$p1 - pred$prediction_cycle_signature)
b <- max_abs(full$e0[ref$donor] - ref$mae_cycle, full$e1[ref$donor] - ref$mae_cycle_signature,
             (full$e0[ref$donor] - full$e1[ref$donor]) - ref$delta)
cmax <- max_abs(deleted$delta - d$delta_after_revalidation)
c_mae <- max_abs(deleted$mae0 - d$mae_cycle, deleted$mae1 - d$mae_cycle_signature)
overall <- max_abs(full$mae0 - summary$mae_cycle, full$mae1 - summary$mae_cycle_signature, full$delta - summary$delta)
stopifnot(max(a, b, cmax, c_mae, overall, err_x, err_y) < 1e-10)
checked <- data.frame(
  reference = "Raw GEO identity and S2b; independent R array scores and raw-scale weighted lm QR",
  R = as.character(getRversion()), n_s2b_rows = nrow(drug), n_line_predictions = 2L * nrow(r),
  n_delete_donors = nrow(d), n_model_fits = 2L * length(donors)^2L,
  max_input_score_difference = err_x, max_line_median_difference = err_y,
  R_mae_cycle = full$mae0, R_mae_cycle_signature = full$mae1, R_delta = full$delta,
  max_prediction_difference = a, max_donor_mae_difference = b, max_overall_difference = overall,
  max_delete_mae_difference = c_mae, max_delete_delta_difference = cmax
)
write.csv(checked, file.path(task, "audit", "R_model_readback.csv"), row.names = FALSE)
cat("Independent raw-source R verification: 60 S2b rows, 19 lines, 18 donors, 648 fits; maximum absolute deviation",
    format(max(a, b, cmax, c_mae, overall, err_x, err_y), digits = 4), "\n")
