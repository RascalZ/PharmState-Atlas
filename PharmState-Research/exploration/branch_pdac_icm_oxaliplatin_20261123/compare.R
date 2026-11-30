# Use the archived R4 helpers with the frozen per-arm groups and program definitions.
source("../cross_cancer_independent_validation_20261110/support_lib.R")
method_source <- "../database_research_6h_20261120/scripts/colow.R"
helper_names <- c("read_data", "make_spec", "describe", "same_numbers")
helpers <- Filter(function(x) {
  is.call(x) && identical(x[[1]], quote(`<-`)) && is.symbol(x[[2]]) && as.character(x[[2]]) %in% helper_names
}, as.list(parse(method_source)))
stopifnot(length(helpers) == length(helper_names))
for (helper in helpers) eval(helper)

sign_id <- "sig-21426"
methods <- c("ucell_signed", "bcs")
endpoint_programs <- c("EMT_program", "hypoxia_program", "apoptosis_program")
ycols <- paste0(endpoint_programs, "__common_raw4")
cycle <- "cycle_program__common_raw4"
qnames <- c("EMT", "hypoxia", "apoptosis")
analysis_names <- c("DMSO_reference", "own_arm_q25", "DMSO_reference_common_range")
conditions <- c("DMSO", "ICM")
meta <- read_data("inputs/arm_index.csv")
baseline <- read_data("tables/dmso_reproduction.csv")
stopifnot(nrow(meta) == 8L, !anyDuplicated(meta$gsm), !anyDuplicated(meta[c("model", "condition")]))

read_arm <- function(u) {
  if (u$status != "PASS") return(NULL)
  d <- read_data(u$case_file)
  stopifnot(nrow(d) == u$n_cells, !anyDuplicated(d$cell_id), all(d$n_counts > 0),
            all(is.finite(d$D)), all(abs(d$D - log1p(d$n_counts)) < 1e-12))
  d[[ycols[3]]] <- d$apoptosis_program_158
  stopifnot(all(is.finite(as.matrix(d[c(ycols, cycle)]))))
  d
}

make_arm <- function(u, d, method) {
  c0 <- list(meta = u, d = d, method = method, ready = FALSE, diagnostics = NULL,
             index = integer(), reason = if (is.na(u$reason)) "" else u$reason)
  if (is.null(d)) return(c0)
  spec <- lapply(endpoint_programs, function(p) make_spec(u, method, p))
  tests <- lapply(spec, function(s) preflight(d, s))
  c0$diagnostics <- do.call(rbind, lapply(tests, function(x) {
    cbind(u[c("model", "condition", "gsm")], as.data.frame(x$summary))
  }))
  first <- tests[[1]]
  c0$spec <- first$summary
  c0$index <- first$support
  c0$labels <- d[[paste(sign_id, method, "label", sep = "__")]]
  c0$scores <- d[[paste(sign_id, method, "score", sep = "__")]]
  c0$reason <- paste(unique(c0$diagnostics$reason[nzchar(c0$diagnostics$reason)]), collapse = " | ")
  same <- all(vapply(tests, function(x) identical(first$support, x$support), logical(1)))
  if (!same) c0$reason <- joinreason(c0$reason, "three_program_support_mismatch")
  c0$ready <- all(c0$diagnostics$status == "eligible_support") && same
  if (c0$ready) {
    arr <- as.matrix(d[first$support, ycols, drop = FALSE])
    g <- c0$labels[first$support]
    z <- describe(list(), arr, g)$row
    c0$q <- as.numeric(unlist(z[c("q25_EMT", "q25_hypoxia", "q25_apoptosis")]))
  }
  c0
}

common_limits <- function(a, b) {
  if (!a$ready || !b$ready) return(rep(NA_real_, 4L))
  bounds <- function(x) {
    data <- x$d[x$index, ]
    s <- x$spec
    c(max(s$D_low, min(data$D)), min(s$D_high, max(data$D)),
      max(s$C_low, min(data[[cycle]])), min(s$C_high, max(data[[cycle]])))
  }
  window <- rbind(bounds(a), bounds(b))
  c(max(window[, 1]), min(window[, 2]), max(window[, 3]), min(window[, 4]))
}

restrict_arm <- function(x, bounds) {
  if (!x$ready) return(list(index = integer(), reason = x$reason, bounds = bounds))
  if (anyNA(bounds)) return(list(index = integer(), reason = "paired_arm_support_unavailable", bounds = bounds))
  if (bounds[1] >= bounds[2] || bounds[3] >= bounds[4]) {
    return(list(index = integer(), reason = "empty_common_depth_or_cycle_interval", bounds = bounds))
  }
  d <- x$d
  values <- d[[cycle]]
  ix <- x$index[d$D[x$index] >= bounds[1] & d$D[x$index] <= bounds[2] &
                  values[x$index] >= bounds[3] & values[x$index] <= bounds[4]]
  g <- x$labels[ix] == "pred_S"
  out <- list(index = ix, reason = "", bounds = bounds)
  if (min(sum(g), sum(!g)) < 100L) {
    out$reason <- "common_range_tail_lt100"
    return(out)
  }
  dv <- d$D[ix]
  cv <- values[ix]
  if (min(length(unique(dv)), length(unique(cv))) < 4L) {
    out$reason <- "common_range_covariate_unique_values_lt4"
    return(out)
  }
  cutq <- function(v) cut(v, breaks = unique(quantile(v, seq(0,1,.2), type = 7)),
                          include.lowest = TRUE, labels = FALSE)
  bin <- paste(cutq(dv), cutq(cv), sep = "_")
  tab <- table(factor(bin), factor(g, levels = c(FALSE, TRUE)))
  mixed <- colSums(tab[tab[,1] > 0 & tab[,2] > 0, , drop = FALSE])
  out$mixed_low <- mixed[[1]]
  out$mixed_high <- mixed[[2]]
  if (min(mixed) < 100L || min(mixed / c(sum(!g),sum(g))) < .5) {
    out$reason <- "common_range_joint_bin_overlap_insufficient"
    return(out)
  }
  Y <- d[ix, ycols, drop = FALSE]
  if (min(vapply(Y[g, , drop = FALSE], var, numeric(1)),
          vapply(Y[!g, , drop = FALSE], var, numeric(1))) <= 1e-12) {
    out$reason <- "common_range_outcome_degenerate"
    return(out)
  }
  mat <- tryCatch(design(d[ix, , drop = FALSE], x$spec)$X, error = function(e) e)
  if (inherits(mat, "error")) {
    out$reason <- paste0("common_range_spline_design_error: ", conditionMessage(mat))
    return(out)
  }
  out$design_rank <- qr(mat)$rank
  out$design_columns <- ncol(mat)
  out$scaled_kappa <- kappa(cbind(1, scale(mat[, -1, drop = FALSE])), exact = TRUE)
  G <- mat[, "G"]
  fit <- lm.fit(mat[, colnames(mat) != "G", drop = FALSE], G)
  out$group_residual_fraction <- sum(fit$residuals^2) / sum((G - mean(G))^2)
  if (out$design_rank < out$design_columns) out$reason <- "common_range_design_rank_deficient"
  if (!is.finite(out$scaled_kappa) || out$scaled_kappa > 1e8) {
    out$reason <- joinreason(out$reason, "common_range_scaled_design_ill_conditioned")
  }
  if (out$group_residual_fraction < .05) out$reason <- joinreason(out$reason, "common_range_near_group_separation")
  out
}

record_arm <- function(x, name, q, shared) {
  u <- x$meta
  common <- name == "DMSO_reference_common_range"
  take <- if (common) shared$index else x$index
  d <- x$d
  n <- if (is.null(d)) NA_integer_ else nrow(d)
  g <- x$labels[take]
  high <- g == "pred_S"
  low <- g == "pred_R"
  reason <- if (common) shared$reason else x$reason
  if (!length(q) && !nzchar(reason)) reason <- "DMSO_threshold_unavailable"
  if (!length(q)) q <- rep(NA_real_, 3L)
  count_known <- !is.null(d) && (!common || all(is.finite(shared$bounds)))
  stat <- list(model = u$model, donor_id = u$donor_id, condition = u$condition, gsm = u$gsm, method = x$method,
               analysis = name, status = "HOLD", reason = reason, case_source = u$case_file,
               n_author_cells = n, cycle312_median_all_author_cells = if (is.null(d)) NA_real_ else median(d[[cycle]]),
               n_finite_signature_scores = if (is.null(d)) NA_integer_ else sum(is.finite(x$scores)),
               cycle312_median_finite_signature_scores = if (any(is.finite(x$scores))) median(d[[cycle]][is.finite(x$scores)]) else NA_real_,
               R4_input_high_n = if (is.null(d)) NA_integer_ else sum(x$labels == "pred_S"),
               R4_input_low_n = if (is.null(d)) NA_integer_ else sum(x$labels == "pred_R"),
               R4_original_support_high_n = if (is.null(d)) NA_integer_ else sum(x$labels[x$index] == "pred_S"),
               R4_original_support_low_n = if (is.null(d)) NA_integer_ else sum(x$labels[x$index] == "pred_R"),
               candidate_high_n = if (count_known) sum(high) else NA_integer_,
               candidate_low_n = if (count_known) sum(low) else NA_integer_,
               high_n = NA_integer_, low_n = NA_integer_, high_events = NA_integer_, low_events = NA_integer_,
               high_pct = NA_real_, low_pct = NA_real_, high_minus_low_pp = NA_real_,
               high_event_status = "HOLD", low_event_status = "HOLD",
               q25_EMT = q[1], q25_hypoxia = q[2], q25_apoptosis = q[3],
               D_low = if (common) shared$bounds[1] else if (is.null(x$spec)) NA_real_ else x$spec$D_low,
               D_high = if (common) shared$bounds[2] else if (is.null(x$spec)) NA_real_ else x$spec$D_high,
               cycle312_low = if (common) shared$bounds[3] else if (is.null(x$spec)) NA_real_ else x$spec$C_low,
               cycle312_high = if (common) shared$bounds[4] else if (is.null(x$spec)) NA_real_ else x$spec$C_high)
  for (key in c("mixed_high", "mixed_low", "design_rank", "design_columns", "scaled_kappa", "group_residual_fraction")) {
    stat[[paste0("common_range_", key)]] <- if (common && !is.null(shared[[key]])) shared[[key]] else NA_real_
  }
  tie_fields <- paste0("ties_", rep(qnames, each = 2L), "_", c("high", "low"))
  for (key in tie_fields) stat[[key]] <- NA_integer_
  if (!nzchar(reason) && length(take) && all(is.finite(q))) {
    Y <- as.matrix(d[take, ycols, drop = FALSE])
    stopifnot(all(high | low), min(sum(high), sum(low)) >= 100L, all(is.finite(Y)))
    event <- rowSums(sweep(Y, 2, q, FUN = "<")) == 3L
    ties <- sweep(Y, 2, q, FUN = "==")
    stat$status <- "ESTIMABLE"
    stat$high_n <- sum(high)
    stat$low_n <- sum(low)
    stat$high_events <- sum(event & high)
    stat$low_events <- sum(event & low)
    stat$high_pct <- 100 * stat$high_events / stat$high_n
    stat$low_pct <- 100 * stat$low_events / stat$low_n
    stat$high_minus_low_pp <- stat$high_pct - stat$low_pct
    stat$high_event_status <- if (stat$high_events) "observed_positive_count" else "observed_zero"
    stat$low_event_status <- if (stat$low_events) "observed_positive_count" else "observed_zero"
    stat[tie_fields] <- as.list(as.vector(rbind(colSums(ties[high, , drop = FALSE]), colSums(ties[low, , drop = FALSE]))))
  }
  as.data.frame(stat)
}

trace <- function(x, dmso_q, restricted) {
  if (!x$ready) return(NULL)
  ix <- x$index
  d <- x$d[ix, ]
  Y <- as.matrix(d[ycols])
  joint <- function(q) if (length(q)) rowSums(sweep(Y, 2, q, FUN = "<")) == 3L else rep(NA, nrow(d))
  data.frame(model = x$meta$model, condition = x$meta$condition, gsm = x$meta$gsm,
             method = x$method, cell_id = d$cell_id, label = x$labels[ix],
             n_counts = d$n_counts, depth = d$D, cycle312 = d[[cycle]],
             EMT = Y[,1], hypoxia = Y[,2], apoptosis158 = Y[,3],
             event_dmso_reference = joint(dmso_q), event_own_arm_q25 = joint(x$q),
             in_common_range = ix %in% restricted$index)
}

rows <- pairs <- diag <- list()
for (model in unique(meta$model)) {
  libraries <- lapply(conditions, function(z) meta[meta$model == model & meta$condition == z, ])
  stopifnot(identical(vapply(libraries, nrow, integer(1)), c(1L, 1L)))
  cases <- lapply(libraries, read_arm)
  model_trace <- list()
  for (method in methods) {
    use <- Map(function(u, d) make_arm(u, d, method), libraries, cases)
    a <- use[[1]]
    b <- use[[2]]
    stopifnot(a$ready)
    diag <- c(diag, Filter(Negate(is.null), lapply(use, function(x) x$diagnostics)))
    bounds <- common_limits(a, b)
    shared <- lapply(use, restrict_arm, bounds = bounds)
    model_trace <- c(model_trace, Filter(Negate(is.null), Map(function(x,s) trace(x, a$q, s), use, shared)))
    for (name in analysis_names) {
      output <- Map(function(x,s) record_arm(x, name, if (name == "own_arm_q25") x$q else a$q, s), use, shared)
      ctl <- output[[1]]
      trt <- output[[2]]
      if (name != "DMSO_reference_common_range") {
        old <- baseline[baseline$gsm == ctl$gsm & baseline$method == method & baseline$version == "apoptosis_remove_GPX1_158", ]
        stopifnot(nrow(old) == 1L, ctl$status == "ESTIMABLE")
        same_numbers(c(ctl$high_events, ctl$high_n, ctl$low_events, ctl$low_n),
                     c(old$events_S, old$n_S, old$events_R, old$n_R))
        same_numbers(c(ctl$q25_EMT, ctl$q25_hypoxia, ctl$q25_apoptosis, ctl$high_minus_low_pp),
                     c(old$q25_EMT, old$q25_hypoxia, old$q25_apoptosis, old$difference_pp), 1e-12)
      }
      both <- ctl$status == "ESTIMABLE" && trt$status == "ESTIMABLE"
      overlap_pass <- all(vapply(shared, function(s) !nzchar(s$reason), logical(1)))
      status_reason <- paste(c(if (nzchar(ctl$reason)) paste("DMSO",ctl$reason),
                               if (nzchar(trt$reason)) paste("ICM",trt$reason)), collapse = " | ")
      common_reason <- paste(c(if (nzchar(shared[[1]]$reason)) paste("DMSO",shared[[1]]$reason),
                               if (nzchar(shared[[2]]$reason)) paste("ICM",shared[[2]]$reason)), collapse = " | ")
      rows <- c(rows, output)
      pairs[[length(pairs) + 1L]] <- data.frame(
        model = model, method = method, analysis = name, DMSO_gsm = ctl$gsm, ICM_gsm = trt$gsm,
        DMSO_high_minus_low_pp = ctl$high_minus_low_pp, ICM_high_minus_low_pp = trt$high_minus_low_pp,
        ICM_minus_DMSO_pp = if (both) trt$high_minus_low_pp - ctl$high_minus_low_pp else NA_real_,
        status = if (both) "BOTH_ARMS_ESTIMABLE" else "HOLD", reason = status_reason,
        cross_condition_status = if (both && overlap_pass) "COMMON_RANGE_SUPPORTED" else "HOLD",
        common_range_reason = common_reason,
        both_high_more = if (both) ctl$high_minus_low_pp > 0 && trt$high_minus_low_pp > 0 else NA,
        DMSO_high_retained = if (anyNA(bounds)) NA_integer_ else sum(a$labels[shared[[1]]$index] == "pred_S"),
        DMSO_low_retained = if (anyNA(bounds)) NA_integer_ else sum(a$labels[shared[[1]]$index] == "pred_R"),
        ICM_high_retained = if (anyNA(bounds)) NA_integer_ else sum(b$labels[shared[[2]]$index] == "pred_S"),
        ICM_low_retained = if (anyNA(bounds)) NA_integer_ else sum(b$labels[shared[[2]]$index] == "pred_R"),
        D_low = bounds[1], D_high = bounds[2], cycle312_low = bounds[3], cycle312_high = bounds[4]
      )
    }
  }
  dir.create("tables/cell_support", showWarnings = FALSE)
  write.csv(do.call(rbind, model_trace), file.path("tables/cell_support", paste0(model, ".csv")), row.names = FALSE, na = "")
  cat("COMPARED", model, "\n")
}
results <- do.call(rbind, rows)
contrasts <- do.call(rbind, pairs)
stopifnot(nrow(results) == 48L, nrow(contrasts) == 24L,
          !anyDuplicated(results[c("model", "condition", "analysis", "method")]),
          !anyDuplicated(contrasts[c("model", "analysis", "method")]))
write.csv(results, "tables/model_arm_events.csv", row.names = FALSE, na = "")
write.csv(contrasts, "tables/paired_model_contrasts.csv", row.names = FALSE, na = "")
write.csv(do.call(rbind, diag), "tables/R4_support_diagnostics.csv", row.names = FALSE, na = "")
