#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
results_root <- if (length(args) >= 1) args[[1]] else
  file.path("results", "chr1_rho0.4")
output_dir <- if (length(args) >= 2) args[[2]] else
  file.path(results_root, "theta_only_diagnostics")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

loci <- data.frame(
  pair_id = c(726L, 1042L, 1L),
  bin_i = c(8L, 12L, 1L),
  bin_j = c(62L, 20L, 2L),
  entry_type = c("Observed positive", "Dropout zero", "Structural zero"),
  stringsAsFactors = FALSE
)

methods <- data.frame(
  method = c("HiCBZIP-N(GS)", "HiCBZIP-N(M)"),
  directory = c("N_GS", "N_M"),
  stringsAsFactors = FALSE
)

chain_colors <- c("#1764AB", "#D55E00")

read_draws <- function(method_dir, pair_id) {
  if (method_dir == "N_GS") {
    path <- file.path(results_root, method_dir,
                      "candidate_draws_postwarmup.rds")
    variable <- sprintf("posterior_weighted_mean[%d,1]", pair_id)
  } else {
    path <- file.path(
      results_root, method_dir,
      sprintf("candidate_draws_pair%04d_postwarmup.rds", pair_id)
    )
    variable <- "posterior_weighted_mean[1]"
  }
  draws <- as.array(readRDS(path))
  index <- match(variable, dimnames(draws)[[3]])
  if (is.na(index)) stop("Missing variable ", variable, " in ", path)
  draws[, , index, drop = TRUE]
}

read_diagnostic <- function(method_dir, pair_id) {
  table <- read.csv(
    file.path(results_root, method_dir, "parameter_diagnostics.csv"),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  variable <- if (method_dir == "N_GS") {
    sprintf("posterior_weighted_mean[%d,1]", pair_id)
  } else {
    "posterior_weighted_mean[1]"
  }
  rows <- table[table$variable == variable, , drop = FALSE]
  if (method_dir == "N_M") rows <- rows[rows$pair_id == pair_id, , drop = FALSE]
  if (nrow(rows) != 1L) {
    stop("Expected one diagnostic row for ", method_dir,
         " pair ", pair_id, "; found ", nrow(rows), ".")
  }
  rows
}

records <- list()
statistics <- list()
index <- 1L
for (m in seq_len(nrow(methods))) {
  for (p in seq_len(nrow(loci))) {
    draws <- read_draws(methods$directory[m], loci$pair_id[p])
    diagnostic <- read_diagnostic(methods$directory[m], loci$pair_id[p])
    records[[index]] <- list(
      method = methods$method[m],
      method_dir = methods$directory[m],
      locus = loci[p, ],
      draws = draws,
      rhat = as.numeric(diagnostic$rhat),
      ess_bulk = as.numeric(diagnostic$ess_bulk),
      ess_tail = as.numeric(diagnostic$ess_tail)
    )
    statistics[[index]] <- data.frame(
      method = methods$method[m],
      entry_type = loci$entry_type[p],
      pair_id = loci$pair_id[p],
      bin_i = loci$bin_i[p],
      bin_j = loci$bin_j[p],
      cell = 1L,
      quantity = "posterior_weighted_mean",
      rhat = as.numeric(diagnostic$rhat),
      ess_bulk = as.numeric(diagnostic$ess_bulk),
      ess_tail = as.numeric(diagnostic$ess_tail),
      chains = ncol(draws),
      postwarmup_iterations_per_chain = nrow(draws),
      stringsAsFactors = FALSE
    )
    index <- index + 1L
  }
}

statistics <- do.call(rbind, statistics)
write.csv(statistics,
          file.path(output_dir, "theta_diagnostic_statistics.csv"),
          row.names = FALSE)

summary_table <- do.call(rbind, lapply(split(statistics, statistics$method),
  function(x) {
    data.frame(
      method = x$method[1],
      maximum_rhat = max(x$rhat),
      minimum_bulk_ess = min(x$ess_bulk),
      minimum_tail_ess = min(x$ess_tail),
      stringsAsFactors = FALSE
    )
  }
))
rownames(summary_table) <- NULL
write.csv(summary_table,
          file.path(output_dir, "theta_diagnostic_summary.csv"),
          row.names = FALSE)

panel_headers <- function(record) {
  locus <- record$locus
  list(
    method = record$method,
    locus = sprintf("%s | pair %d | bins (%d, %d)",
                    locus$entry_type, locus$pair_id,
                    locus$bin_i, locus$bin_j),
    statistics = sprintf("R-hat %.3f | bulk ESS %.0f | tail ESS %.0f",
                         record$rhat, record$ess_bulk, record$ess_tail)
  )
}

add_panel_headers <- function(record) {
  headers <- panel_headers(record)
  title(main = headers$method, line = 2.65, cex.main = 1.0)
  mtext(headers$locus, side = 3, line = 1.45, font = 2, cex = 0.78)
  mtext(headers$statistics, side = 3, line = 0.35, cex = 0.70,
        col = "#303030")
}

draw_trace <- function(record) {
  x <- record$draws
  limits <- range(x)
  padding <- max(diff(limits) * 0.07, max(abs(limits)) * 0.012, 1e-6)
  plot(seq_len(nrow(x)), x[, 1], type = "n",
       ylim = limits + c(-padding, padding),
       xlab = "Post-warmup iteration", ylab = expression(theta),
       las = 1, bty = "l", cex.axis = 0.78, cex.lab = 0.9)
  grid(col = "#E7E7E7", lwd = 0.7)
  for (chain in seq_len(ncol(x))) {
    lines(seq_len(nrow(x)), x[, chain], col = chain_colors[chain], lwd = 0.78)
  }
  add_panel_headers(record)
}

draw_density <- function(record) {
  x <- record$draws
  densities <- lapply(seq_len(ncol(x)), function(chain) density(x[, chain]))
  x_limits <- range(vapply(densities, function(z) range(z$x), numeric(2)))
  y_limits <- c(0, max(vapply(densities, function(z) max(z$y), numeric(1))))
  plot(densities[[1]], type = "n", main = "", xlim = x_limits,
       ylim = y_limits, xlab = expression(theta), ylab = "Density",
       las = 1, bty = "l", cex.axis = 0.78, cex.lab = 0.9)
  grid(col = "#E7E7E7", lwd = 0.7)
  for (chain in seq_along(densities)) {
    lines(densities[[chain]], col = chain_colors[chain], lwd = 1.35)
  }
  add_panel_headers(record)
}

draw_acf <- function(record) {
  x <- record$draws
  values <- lapply(seq_len(ncol(x)), function(chain) {
    as.numeric(acf(x[, chain], lag.max = 30, plot = FALSE)$acf)[-1]
  })
  lags <- seq_along(values[[1]])
  limits <- range(c(0, unlist(values)))
  plot(lags, values[[1]], type = "n", ylim = limits,
       xlab = "Lag", ylab = "Autocorrelation", las = 1, bty = "l",
       cex.axis = 0.78, cex.lab = 0.9)
  grid(col = "#E7E7E7", lwd = 0.7)
  abline(h = 0, col = "#777777", lwd = 0.7)
  for (chain in seq_along(values)) {
    lines(lags, values[[chain]], col = chain_colors[chain], lwd = 1.15)
    points(lags, values[[chain]], col = chain_colors[chain], pch = 16,
           cex = 0.38)
  }
  add_panel_headers(record)
}

draw_cumulative <- function(record) {
  x <- record$draws
  cumulative <- apply(x, 2, function(z) cumsum(z) / seq_along(z))
  limits <- range(cumulative)
  padding <- max(diff(limits) * 0.07, max(abs(limits)) * 0.012, 1e-6)
  plot(seq_len(nrow(cumulative)), cumulative[, 1], type = "n",
       ylim = limits + c(-padding, padding),
       xlab = "Post-warmup iteration", ylab = "Cumulative mean",
       las = 1, bty = "l", cex.axis = 0.78, cex.lab = 0.9)
  grid(col = "#E7E7E7", lwd = 0.7)
  for (chain in seq_len(ncol(cumulative))) {
    lines(seq_len(nrow(cumulative)), cumulative[, chain],
          col = chain_colors[chain], lwd = 1.2)
  }
  add_panel_headers(record)
}

render_plot <- function(plot_type = c("trace", "density", "acf", "cumulative"),
                        device = c("pdf", "png")) {
  plot_type <- match.arg(plot_type)
  device <- match.arg(device)
  stem <- paste0("theta_", if (plot_type == "cumulative")
                 "cumulative_mean" else plot_type, "_diagnostics")
  if (device == "pdf") {
    pdf(file.path(output_dir, paste0(stem, ".pdf")), width = 12.5,
        height = 8.2, useDingbats = FALSE)
  } else {
    png(file.path(output_dir, paste0(stem, ".png")), width = 3750,
        height = 2460, res = 300, bg = "white")
  }
  on.exit(dev.off(), add = TRUE)

  layout(matrix(seq_len(6), nrow = 2, ncol = 3, byrow = TRUE))
  par(oma = c(1.8, 1.0, 4.4, 0.8), mar = c(3.2, 3.5, 4.8, 1.0),
      mgp = c(2.0, 0.55, 0), tcl = -0.23, family = "sans")
  drawer <- switch(plot_type, trace = draw_trace, density = draw_density,
                   acf = draw_acf, cumulative = draw_cumulative)
  for (record in records) drawer(record)

  title_label <- switch(
    plot_type,
    trace = "Trace plots",
    density = "Posterior density plots",
    acf = "Autocorrelation plots",
    cumulative = "Cumulative-mean plots"
  )
  mtext(paste0(title_label,
               " for the posterior-weighted imputed value (theta)"),
        side = 3, outer = TRUE, line = 2.7, font = 2, cex = 1.23)
  mtext("Cell 1 | Blue: Chain 1 | Orange: Chain 2 | 500 post-warmup draws per chain",
        side = 3, outer = TRUE, line = 1.25, cex = 0.84)
}

for (plot_type in c("trace", "density", "acf", "cumulative")) {
  render_plot(plot_type, "pdf")
  render_plot(plot_type, "png")
}

cat("Wrote theta-only diagnostics to:\n", normalizePath(output_dir), "\n")
print(summary_table)
