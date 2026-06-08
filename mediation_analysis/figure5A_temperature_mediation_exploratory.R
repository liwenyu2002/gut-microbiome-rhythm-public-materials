#!/usr/bin/env Rscript

# Exploratory Figure 5A temperature mediation analysis.
#
# This script reproduces the temperature mediation calculation used for the
# manuscript figure layout report. It uses only base R so it can be run on a
# fresh R installation.

parse_args <- function(args) {
  defaults <- list(
    beta_scores = "analysis/figure_layout_execution/figure1_2_outputs/figure2A_beta_pcoa_3day_scores.csv",
    temperature_summary = "analysis/figure_layout_execution/missing_panel_outputs/figure3A_temperature_final_zt_summary.csv",
    outdir = "analysis/figure_layout_execution/missing_panel_outputs",
    n_boot = 500L,
    seed = 20260608L
  )
  out <- defaults
  if (length(args) == 0) {
    return(out)
  }
  i <- 1L
  while (i <= length(args)) {
    flag <- args[[i]]
    if (!startsWith(flag, "--")) {
      stop("Unexpected argument: ", flag, call. = FALSE)
    }
    key <- sub("^--", "", flag)
    key <- gsub("-", "_", key)
    if (!key %in% names(out)) {
      stop("Unknown option: ", flag, call. = FALSE)
    }
    if (i == length(args)) {
      stop("Missing value after ", flag, call. = FALSE)
    }
    value <- args[[i + 1L]]
    if (key %in% c("n_boot", "seed")) {
      value <- as.integer(value)
    }
    out[[key]] <- value
    i <- i + 2L
  }
  out
}

require_columns <- function(df, columns, label) {
  missing <- setdiff(columns, names(df))
  if (length(missing) > 0) {
    stop(label, " is missing required columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
}

design_matrix <- function(df, include_mediator = FALSE) {
  formula_text <- if (include_mediator) {
    "outcome ~ treatment + temperature + factor(day) + factor(zt)"
  } else {
    "outcome ~ treatment + factor(day) + factor(zt)"
  }
  model.matrix(as.formula(formula_text), data = df)
}

fit_ols_coef <- function(y, X) {
  as.numeric(qr.coef(qr(X), y))
}

mediation_one <- function(df, n_boot = 500L, seed = 20260608L) {
  mediator_df <- df
  mediator_df$outcome <- mediator_df$temperature
  x_m <- design_matrix(mediator_df, include_mediator = FALSE)
  x_y <- design_matrix(df, include_mediator = TRUE)
  x_total <- design_matrix(df, include_mediator = FALSE)

  coef_m <- fit_ols_coef(df$temperature, x_m)
  coef_y <- fit_ols_coef(df$outcome, x_y)
  coef_total <- fit_ols_coef(df$outcome, x_total)

  a <- coef_m[which(colnames(x_m) == "treatment")]
  b <- coef_y[which(colnames(x_y) == "temperature")]
  direct <- coef_y[which(colnames(x_y) == "treatment")]
  total <- coef_total[which(colnames(x_total) == "treatment")]
  indirect <- a * b

  set.seed(seed)
  boot_values <- numeric(0)
  n <- nrow(df)
  for (iter in seq_len(n_boot)) {
    idx <- sample.int(n, size = n, replace = TRUE)
    sample_df <- df[idx, , drop = FALSE]
    boot_value <- tryCatch({
      boot_mediator <- sample_df
      boot_mediator$outcome <- boot_mediator$temperature
      boot_x_m <- design_matrix(boot_mediator, include_mediator = FALSE)
      boot_x_y <- design_matrix(sample_df, include_mediator = TRUE)
      boot_a <- fit_ols_coef(sample_df$temperature, boot_x_m)[which(colnames(boot_x_m) == "treatment")]
      boot_b <- fit_ols_coef(sample_df$outcome, boot_x_y)[which(colnames(boot_x_y) == "temperature")]
      boot_a * boot_b
    }, error = function(e) NA_real_)
    if (is.finite(boot_value)) {
      boot_values <- c(boot_values, boot_value)
    }
  }

  if (length(boot_values) > 0) {
    ci <- as.numeric(quantile(boot_values, probs = c(0.025, 0.975), na.rm = TRUE))
    p_sign <- 2 * min(mean(boot_values <= 0), mean(boot_values >= 0))
    p_sign <- min(1, p_sign)
  } else {
    ci <- c(NA_real_, NA_real_)
    p_sign <- NA_real_
  }

  data.frame(
    n_samples = n,
    temperature_effect_a = a,
    composition_effect_b = b,
    indirect_effect = indirect,
    indirect_ci_low = ci[1],
    indirect_ci_high = ci[2],
    indirect_bootstrap_p_sign = p_sign,
    direct_effect = direct,
    total_effect = total,
    mediated_fraction = if (abs(total) > 1e-9) indirect / total else NA_real_,
    stringsAsFactors = FALSE
  )
}

normalize_temperature_day <- function(day) {
  day <- as.character(day)
  day <- sub("^Day", "", day)
  ifelse(grepl("d$", day), day, paste0(day, "d"))
}

build_analysis_table <- function(beta, temp) {
  beta$day <- as.character(beta$day)
  beta$group <- as.character(beta$group)
  beta$zt <- as.integer(beta$zt)

  temp <- temp[temp$day %in% c("Day1", "Day28", "Day48", "1d", "28d", "48d"), , drop = FALSE]
  temp$day <- normalize_temperature_day(temp$day)
  temp$group <- as.character(temp$group)
  temp$zt <- as.integer(temp$zt)
  temp$temperature <- as.numeric(temp$mean)

  merge(
    beta,
    temp[, c("day", "group", "zt", "temperature")],
    by = c("day", "group", "zt"),
    all = FALSE
  )
}

add_reference_deviation <- function(df, ref_group, target_group) {
  sub <- df[df$group %in% c(ref_group, target_group), , drop = FALSE]
  ref <- sub[sub$group == ref_group, , drop = FALSE]
  centroids <- aggregate(cbind(PCoA1, PCoA2) ~ day, data = ref, FUN = mean)
  names(centroids)[names(centroids) == "PCoA1"] <- "ref_PCoA1"
  names(centroids)[names(centroids) == "PCoA2"] <- "ref_PCoA2"
  sub <- merge(sub, centroids, by = "day", all.x = TRUE)
  sub$outcome <- sqrt((sub$PCoA1 - sub$ref_PCoA1)^2 + (sub$PCoA2 - sub$ref_PCoA2)^2)
  sub$treatment <- as.numeric(sub$group == target_group)
  sub <- sub[is.finite(sub$temperature) & is.finite(sub$outcome) & !is.na(sub$treatment), , drop = FALSE]
  sub
}

write_outputs <- function(summary, sample_table, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  write.csv(
    summary,
    file.path(outdir, "figure5A_temperature_mediation_exploratory_summary.csv"),
    row.names = FALSE
  )
  write.csv(
    sample_table,
    file.path(outdir, "figure5A_temperature_mediation_exploratory_sample_table.csv"),
    row.names = FALSE
  )
}

plot_outputs <- function(summary, sample_table, outdir) {
  labels <- summary$contrast
  y <- seq_along(labels)
  group_colors <- c(Ctl = "#6A6A6A", Sus = "#0073C2", Rad = "#E64B35", RadSus = "#7030A0")
  colors <- group_colors[summary$target_group]
  colors[is.na(colors)] <- "#555555"

  draw_plot <- function() {
    layout(matrix(c(1, 2), nrow = 1), widths = c(1.15, 1.0))

    par(mar = c(4.8, 9.6, 1.2, 1.0), cex.axis = 0.9, cex.lab = 1.0)
    x_min <- min(summary$indirect_ci_low, summary$indirect_effect, na.rm = TRUE)
    x_max <- max(summary$indirect_ci_high, summary$indirect_effect, na.rm = TRUE)
    pad <- max(1e-6, (x_max - x_min) * 0.12)
    plot(
      summary$indirect_effect,
      y,
      xlim = c(x_min - pad, x_max + pad),
      ylim = c(length(labels) + 0.5, 0.5),
      yaxt = "n",
      xlab = "Indirect effect via temperature",
      ylab = "",
      pch = 16,
      col = colors,
      cex = 1.4,
      bty = "l"
    )
    axis(2, at = y, labels = labels, las = 1)
    abline(v = 0, col = "#333333", lwd = 1.2)
    grid(nx = NULL, ny = NA, col = "#E5E7EB")
    for (i in seq_len(nrow(summary))) {
      arrows(
        summary$indirect_ci_low[i],
        y[i],
        summary$indirect_ci_high[i],
        y[i],
        angle = 90,
        code = 3,
        length = 0.04,
        lwd = 1.2,
        col = "#1F2937"
      )
      points(summary$indirect_effect[i], y[i], pch = 21, bg = colors[i], col = "#111827", cex = 1.5, lwd = 0.8)
    }

    par(mar = c(4.8, 4.8, 1.2, 1.0), cex.axis = 0.9, cex.lab = 1.0)
    contrasts <- unique(sample_table$contrast)
    contrast_colors <- grDevices::rainbow(length(contrasts), alpha = 0.65)
    plot(
      sample_table$temperature,
      sample_table$outcome,
      xlab = "ZT-matched intestinal temperature (C)",
      ylab = "Microbiome deviation from reference centroid",
      pch = 16,
      col = contrast_colors[match(sample_table$contrast, contrasts)],
      cex = 0.8,
      bty = "l"
    )
    grid(col = "#E5E7EB")
    legend(
      "bottomleft",
      inset = c(0, -0.34),
      legend = contrasts,
      col = contrast_colors,
      pch = 16,
      bty = "n",
      xpd = TRUE,
      cex = 0.72
    )
  }

  png(
    file.path(outdir, "figure5A_temperature_mediation_exploratory.png"),
    width = 3240,
    height = 1380,
    res = 300
  )
  draw_plot()
  dev.off()

  svg(
    file.path(outdir, "figure5A_temperature_mediation_exploratory.svg"),
    width = 10.8,
    height = 4.6
  )
  draw_plot()
  dev.off()
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))

  beta <- read.csv(opts$beta_scores, stringsAsFactors = FALSE)
  temp <- read.csv(opts$temperature_summary, stringsAsFactors = FALSE)
  require_columns(beta, c("sample_id", "day", "group", "zt", "PCoA1", "PCoA2"), "Beta-diversity score table")
  require_columns(temp, c("day", "group", "zt", "mean"), "Temperature summary table")

  data <- build_analysis_table(beta, temp)
  contrasts <- data.frame(
    contrast = c("Sus vs Ctl", "Rad vs Ctl", "RadSus vs Ctl", "RadSus vs Sus", "RadSus vs Rad"),
    reference_group = c("Ctl", "Ctl", "Ctl", "Sus", "Rad"),
    target_group = c("Sus", "Rad", "RadSus", "RadSus", "Rad"),
    stringsAsFactors = FALSE
  )

  summary_list <- list()
  sample_list <- list()
  for (i in seq_len(nrow(contrasts))) {
    sub <- add_reference_deviation(data, contrasts$reference_group[i], contrasts$target_group[i])
    sub <- sub[complete.cases(sub[, c("temperature", "outcome", "treatment", "day", "zt")]), , drop = FALSE]
    if (nrow(sub) < 20 || length(unique(sub$treatment)) < 2) {
      next
    }
    result <- mediation_one(sub, n_boot = opts$n_boot, seed = opts$seed + length(summary_list))
    result$contrast <- contrasts$contrast[i]
    result$reference_group <- contrasts$reference_group[i]
    result$target_group <- contrasts$target_group[i]
    summary_list[[length(summary_list) + 1L]] <- result
    sub$contrast <- contrasts$contrast[i]
    sample_list[[length(sample_list) + 1L]] <- sub
  }

  if (length(summary_list) == 0) {
    stop("No valid contrasts were available for mediation analysis.", call. = FALSE)
  }

  summary <- do.call(rbind, summary_list)
  summary <- summary[, c(
    "n_samples",
    "temperature_effect_a",
    "composition_effect_b",
    "indirect_effect",
    "indirect_ci_low",
    "indirect_ci_high",
    "indirect_bootstrap_p_sign",
    "direct_effect",
    "total_effect",
    "mediated_fraction",
    "contrast",
    "reference_group",
    "target_group"
  )]
  sample_table <- do.call(rbind, sample_list)

  write_outputs(summary, sample_table, opts$outdir)
  plot_outputs(summary, sample_table, opts$outdir)
  message("Wrote mediation analysis outputs to: ", normalizePath(opts$outdir, mustWork = FALSE))
}

if (sys.nframe() == 0) {
  main()
}
