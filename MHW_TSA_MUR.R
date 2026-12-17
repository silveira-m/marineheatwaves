## ============================================================
## Marine Heatwave (MHW) Time Series Analysis — Portugal (MUR SST, 2003-2025)
## Standalone R script — analyses ALL 8 variables in the WIDE MUR CSVs:
##   number_of_events, mean_n_events,
##   mean_intensity_degC, mean_duration_days,
##   max_extent_frac, max_extent_km2, mean_extent_frac, mean_extent_km2
## Each bathymetry file x variable gets its own results folder:
##   <output_base_dir>/<bathymetry_tag>/<variable>_results/
## with STL/GESD, annual, breakpoint, seasonal, monthly and DFA outputs.
##
## ADAPTED FROM THE OISST (1981-2025) VERSION. Changes:
##  * Input: MUR files are already WIDE (Zone, Year, Month, <8 variables>),
##    so the pivot_wider() step is gone; columns are read directly.
##  * Period: 2003-2025 (23 full years, 276 months per zone).
##  * Output goes to a separate "TSA results/MUR" tree so the OISST
##    results are not overwritten; plot titles are tagged "MUR, <depth>".
##  * Data checks: every zone must have all 12 months in every year (the
##    ts()/STL step assumes consecutive months); any incomplete year is
##    dropped from the annual summaries with a message.
##  * DJF now uses Dec of the PREVIOUS year (season_year); seasons with
##    fewer than 3 months (Jan-Feb 2003, Dec 2025) are dropped.
##  * lm-based trend tests return NA instead of crashing when a group has
##    too few non-NA values; a failure in one variable no longer stops
##    the whole loop.
##  * STL output: months that were gap-filled only so stl() could run are
##    set back to NA in `observed` and are never flagged as anomalies.
##
## How the MUR tables define the metrics (checked on the 5 files):
##  * number_of_events / mean_n_events / mean_duration_days are attributed
##    to the month the event STARTS; intensity and extent cover every
##    month an event is ACTIVE. So a month can have mean_intensity_degC
##    and extent > 0 with number_of_events = 0 (an event carried over
##    from the previous month) -- this is expected, not an error.
##  * mean_intensity_degC / mean_duration_days are NA in months with no
##    active / starting event and are left as NA (conditional means).
## ============================================================

## ---- Setup ----
required_pkgs <- c(
  "tidyverse", "cowplot", "anomalize", "strucchange", "MARSS",
  "broom", "Kendall", "trend", "zoo", "ggh4x"
)
missing_pkgs <- setdiff(required_pkgs, rownames(installed.packages()))
if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}
invisible(lapply(required_pkgs, library, character.only = TRUE))

# Replacement for archived ggseas::tsdf()
tsdf <- function(timeseries, colname = "x") {
  out <- as.data.frame(timeseries)
  if (is.null(colnames(timeseries))) names(out) <- "y"
  out[[colname]] <- as.numeric(stats::time(timeseries))
  out[c(colname, setdiff(names(out), colname))]
}

# stl(), trend::sens.slope() and strucchange::breakpoints() cannot take NA.
# For those calls only, fill internal NA runs linearly and carry the nearest
# value to the edges. Never used for CSV values or plotted observations.
fill_gaps <- function(x) {
  if (!anyNA(x)) return(x)
  x %>%
    zoo::na.approx(na.rm = FALSE) %>%
    zoo::na.locf(na.rm = FALSE) %>%
    zoo::na.locf(fromLast = TRUE, na.rm = FALSE)
}

# lm trend that returns NA (instead of erroring) when there are fewer than
# 3 usable points or the slope can't be estimated.
safe_lm <- function(y, x) {
  ok <- is.finite(y) & is.finite(x)
  if (sum(ok) < 3 || length(unique(x[ok])) < 2) {
    return(tibble(lm_slope = NA_real_, lm_p = NA_real_, lm_r2 = NA_real_))
  }
  s  <- summary(lm(y[ok] ~ x[ok]))
  cf <- s$coefficients
  if (nrow(cf) < 2) {
    return(tibble(lm_slope = NA_real_, lm_p = NA_real_, lm_r2 = NA_real_))
  }
  tibble(lm_slope = cf[2, 1], lm_p = cf[2, 4], lm_r2 = s$r.squared)
}

theme_data <- theme_minimal(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "grey92", color = NA),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )
theme_set(theme_data)

palette_zone <- c(NW = "#1b9e77", SW = "#d95f02", S = "#7570b3")

## ---- Input files ----
# >>> EDIT THIS: the MUR wide CSVs to process (one results tree per file).
data_source <- "MUR"
data_dir    <- "/Users/miguelsilveira/Documents/GitHub/marineheatwaves/DATA/OUTPUT"
data_files  <- file.path(
  data_dir,
  sprintf("MHW_summary_table_wide_mur.20032025.Portugal_%dm_bathymetry.csv",
          c(200, 400, 600, 800, 1000))
)
stopifnot(all(file.exists(data_files)))

# Annual TOTALS (events started in the year; events per grid cell)
sum_type_vars    <- c("number_of_events", "mean_n_events")
# Annual MAXIMUM (largest monthly extent reached in the year)
max_type_vars    <- c("max_extent_frac", "max_extent_km2")
# Annual MEAN; 0 extent is a real value
extent_mean_vars <- c("mean_extent_frac", "mean_extent_km2")
# Conditional means: NA when no event, annual MEAN with na.rm = TRUE
mean_type_vars   <- c("mean_intensity_degC", "mean_duration_days")

zero_fill_vars <- c(sum_type_vars, max_type_vars, extent_mean_vars)
all_variables  <- c(sum_type_vars, mean_type_vars, max_type_vars, extent_mean_vars)

# >>> EDIT THIS: root of all outputs. Kept separate from the OISST results.
output_base_dir <- "/Users/miguelsilveira/Documents/GitHub/marineheatwaves/TSA results/MUR"
if (!dir.exists(output_base_dir)) dir.create(output_base_dir, recursive = TRUE)
message("Output base directory: ", normalizePath(output_base_dir))

## ---- Load one bathymetry file (WIDE format) ----
load_bathymetry_file <- function(data_file) {
  raw <- read_csv(data_file, show_col_types = FALSE)
  stopifnot(all(c("Zone", "Year", "Month", all_variables) %in% names(raw)))

  bathymetry_tag <- str_extract(basename(data_file), "\\d+m(?=_bathymetry)")
  if (is.na(bathymetry_tag)) bathymetry_tag <- "unknown_depth"
  message("Bathymetry tag detected: ", bathymetry_tag, "  (", basename(data_file), ")")

  # Every zone needs one row per month, with no gaps, for ts()/STL.
  dups <- raw %>% count(Zone, Year, Month) %>% filter(n > 1)
  if (nrow(dups) > 0) stop("Duplicate Zone/Year/Month rows in ", basename(data_file))

  data_wide <- raw %>%
    mutate(date = as.Date(sprintf("%d-%02d-01", Year, Month))) %>%
    group_by(Zone) %>%
    complete(date = seq(min(date), max(date), by = "month")) %>%
    ungroup()
  n_added <- sum(is.na(data_wide$Year))
  if (n_added > 0) {
    message("  ", n_added, " missing zone-months were added (counts/extents set to 0).")
  }

  data_wide <- data_wide %>%
    mutate(
      Year  = as.integer(format(date, "%Y")),
      Month = as.integer(format(date, "%m")),
      Zone  = factor(Zone, levels = c("NW", "SW", "S")),
      month_name = factor(month.abb[Month], levels = month.abb),
      season = factor(
        case_when(
          Month %in% c(12, 1, 2)  ~ "DJF",
          Month %in% c(3, 4, 5)   ~ "MAM",
          Month %in% c(6, 7, 8)   ~ "JJA",
          Month %in% c(9, 10, 11) ~ "SON"
        ),
        levels = c("DJF", "MAM", "JJA", "SON")
      ),
      # December belongs to the following winter (Dec Y-1, Jan Y, Feb Y)
      season_year = if_else(Month == 12L, Year + 1L, Year),
      across(all_of(zero_fill_vars), ~ replace_na(.x, 0))
      # mean_type_vars are intentionally NOT zero-filled.
    ) %>%
    select(Zone, Year, Month, date, month_name, season, season_year, all_of(all_variables)) %>%
    arrange(Zone, date)

  # Years with < 12 months are excluded from annual summaries.
  incomplete_years <- data_wide %>%
    count(Zone, Year) %>%
    filter(n < 12)
  if (nrow(incomplete_years) > 0) {
    message("  Incomplete years excluded from annual summaries: ",
            paste(unique(incomplete_years$Year), collapse = ", "))
  }

  list(data_wide = data_wide, bathymetry_tag = bathymetry_tag)
}

## ---- Variable configuration ----
agg_fun_for <- function(var) {
  if (var %in% sum_type_vars) "sum"
  else if (var %in% max_type_vars) "max"
  else "mean"
}

y_label_for <- function(var) {
  switch(var,
    "number_of_events"      = "Number of events",
    "mean_n_events"         = "Mean events per grid cell",
    "mean_intensity_degC"   = expression(Mean~intensity~(degree*C)),
    "mean_duration_days"    = "Mean duration (days)",
    "max_extent_frac"       = "Max. extent (fraction of zone)",
    "max_extent_km2"        = expression(Max.~extent~(km^2)),
    "mean_extent_frac"      = "Mean extent (fraction of zone)",
    "mean_extent_km2"       = expression(Mean~extent~(km^2))
  )
}

display_name_for <- function(var) {
  switch(var,
    "number_of_events"      = "MHW Event Count",
    "mean_n_events"         = "MHW Events per Grid Cell",
    "mean_intensity_degC"   = "MHW Mean Intensity",
    "mean_duration_days"    = "MHW Mean Duration",
    "max_extent_frac"       = "MHW Maximum Spatial Extent (fraction)",
    "max_extent_km2"        = "MHW Maximum Spatial Extent",
    "mean_extent_frac"      = "MHW Mean Spatial Extent (fraction)",
    "mean_extent_km2"       = "MHW Mean Spatial Extent"
  )
}

# STL trend window in months (odd). 133 months (~11 yr) as in the OISST run;
# with only 276 months of MUR data you may want a shorter window (e.g. 61).
t_window <- 133
alpha    <- 0.05

## ---- Full analysis pipeline for one variable ----
analyse_variable <- function(var, data_wide, bathymetry_tag) {

  message("== Analysing: ", var, " (", bathymetry_tag, ") ==")

  agg_fun        <- agg_fun_for(var)
  y_lab          <- y_label_for(var)
  disp_name      <- display_name_for(var)
  disp_name_full <- paste0(disp_name, " (", data_source, ", ", bathymetry_tag, ")")
  results_dir    <- file.path(output_base_dir, bathymetry_tag, paste0(var, "_results"))
  if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

  dw <- data_wide %>% rename(value = all_of(var))

  ## ---- STL decomposition + GESD anomaly detection ----
  run_stl_for_zone <- function(zone) {
    df_zone <- dw %>% filter(Zone == zone) %>% arrange(date)
    if (all(is.na(df_zone$value))) {
      message("  STL skipped for ", zone, ": no data.")
      return(NULL)
    }
    ts_zone <- ts(fill_gaps(df_zone$value),
                  start = c(df_zone$Year[1], df_zone$Month[1]), frequency = 12)

    ts_zone %>%
      stl(s.window = "periodic", t.window = t_window, robust = TRUE) %>%
      .$time.series %>%
      tsdf() %>%
      as_tibble() %>%
      anomalize(remainder, alpha = alpha, method = "gesd") %>%
      mutate(
        date     = df_zone$date,
        Zone     = zone,
        gap_filled = is.na(df_zone$value),
        # real observation: NA where the month had no event (mean-type vars)
        observed = df_zone$value,
        anomaly  = if_else(gap_filled, NA_character_, anomaly)
      )
  }

  data_stl <- map_dfr(levels(dw$Zone), run_stl_for_zone) %>%
    mutate(Zone = factor(Zone, levels = levels(dw$Zone)))

  write_csv(data_stl, file.path(results_dir, paste0(var, "_stl_anomalies.csv")))

  plot_stl <- data_stl %>%
    pivot_longer(cols = c(observed, trend, seasonal, remainder),
                 names_to = "component", values_to = "val") %>%
    mutate(component = factor(component, levels = c("observed", "trend", "seasonal", "remainder")))

  obs_panel <- ggplot(filter(plot_stl, component == "observed"), aes(x, val, color = Zone)) +
    geom_line() +
    geom_point(data = filter(plot_stl, component == "observed", anomaly %in% "Yes"),
               shape = 21, size = 2.5, fill = "white") +
    facet_grid2(component ~ Zone, scales = "free_y", independent = "y") +
    scale_color_manual(values = palette_zone) +
    labs(title = paste0("Observed ", disp_name_full, " & anomalies"), x = NULL, y = y_lab) +
    theme(legend.position = "none")

  decomp_panel <- ggplot(filter(plot_stl, component != "observed"), aes(x, val, color = Zone)) +
    geom_line() +
    geom_point(data = filter(plot_stl, component == "remainder", anomaly %in% "Yes"), size = 1.5) +
    facet_grid2(component ~ Zone, scales = "free_y", independent = "y") +
    scale_color_manual(values = palette_zone) +
    labs(x = NULL, y = NULL) +
    theme(legend.position = "none", strip.text.x = element_blank())

  stl_combo <- plot_grid(obs_panel, decomp_panel, ncol = 1, rel_heights = c(1.2, 2))
  ggsave(file.path(results_dir, paste0(var, "_stl.png")), stl_combo,
         width = 260, height = 220, units = "mm", dpi = 400)

  ## ---- Annual means/totals, trends & breakpoints ----
  data_annual <- dw %>%
    group_by(Zone, Year) %>%
    filter(n_distinct(Month) == 12) %>%          # full years only
    summarise(
      value_annual = switch(agg_fun,
        sum  = sum(value, na.rm = TRUE),
        max  = if (all(is.na(value))) NA_real_ else max(value, na.rm = TRUE),
        mean = mean(value, na.rm = TRUE)
      ),
      .groups = "drop"
    ) %>%
    mutate(value_annual = ifelse(is.nan(value_annual), NA_real_, value_annual))

  write_csv(data_annual, file.path(results_dir, paste0(var, "_annual_summary.csv")))

  annual_trend_tests <- data_annual %>%
    group_by(Zone) %>%
    summarise(
      n_years           = n(),
      n_years_no_events = sum(is.na(value_annual)),
      safe_lm(value_annual, Year),
      mk_tau    = if (sum(!is.na(value_annual)) >= 3)
                    Kendall::MannKendall(na.omit(value_annual))$tau[1] else NA_real_,
      mk_p      = if (sum(!is.na(value_annual)) >= 3)
                    Kendall::MannKendall(na.omit(value_annual))$sl[1] else NA_real_,
      sen_slope = if (sum(!is.na(value_annual)) >= 3)
                    unname(trend::sens.slope(fill_gaps(value_annual))$estimates) else NA_real_,
      .groups = "drop"
    )
  write_csv(annual_trend_tests, file.path(results_dir, paste0(var, "_annual_trend_tests.csv")))
  print(annual_trend_tests)

  annual_plot <- ggplot(data_annual, aes(Year, value_annual, color = Zone, fill = Zone)) +
    geom_smooth(method = "lm", formula = y ~ x, alpha = 0.15) +
    geom_line() +
    geom_point(size = 1.2) +
    facet_grid(Zone ~ ., scales = "free_y") +
    scale_color_manual(values = palette_zone) +
    scale_fill_manual(values = palette_zone) +
    labs(title = paste0("Annual ", switch(agg_fun, sum = "total ", max = "maximum ", mean = "mean "), disp_name_full),
         x = NULL, y = y_lab) +
    theme(legend.position = "none")
  ggsave(file.path(results_dir, paste0(var, "_annual.png")), annual_plot,
         width = 150, height = 170, units = "mm", dpi = 400)

  find_breaks <- function(zone) {
    df_zone <- data_annual %>% filter(Zone == zone) %>% arrange(Year)
    out <- tibble(Year = df_zone$Year, value = df_zone$value_annual, Zone = zone, breakpoint = FALSE)
    if (all(is.na(df_zone$value_annual))) return(out)
    ts_zone <- ts(fill_gaps(df_zone$value_annual), start = min(df_zone$Year), frequency = 1)
    bp <- tryCatch(strucchange::breakpoints(ts_zone ~ 1), error = function(e) NULL)
    if (!is.null(bp) && length(bp$breakpoints) > 0 && !anyNA(bp$breakpoints)) {
      # Year = last year BEFORE the shift in mean
      bp_years <- df_zone$Year[bp$breakpoints]
      out$breakpoint[out$Year %in% bp_years] <- TRUE
    }
    out
  }

  data_bp <- map_dfr(levels(dw$Zone), find_breaks) %>%
    mutate(Zone = factor(Zone, levels = levels(dw$Zone)))
  write_csv(filter(data_bp, breakpoint) %>% select(Zone, Year),
            file.path(results_dir, paste0(var, "_annual_breakpoints.csv")))

  bp_plot <- ggplot(data_bp, aes(Year, value)) +
    geom_line(color = "grey60") +
    geom_vline(data = filter(data_bp, breakpoint), aes(xintercept = Year),
               color = "firebrick", linetype = "dashed") +
    geom_text(data = filter(data_bp, breakpoint), aes(x = Year, label = Year),
              y = Inf, angle = 90, vjust = -0.4, hjust = 1.1, size = 3, color = "firebrick") +
    facet_grid(Zone ~ ., scales = "free_y") +
    labs(title = paste0("Trend changes / breakpoints — ", disp_name_full),
         caption = "Dashed line = last year before the shift in mean",
         x = NULL, y = y_lab)
  ggsave(file.path(results_dir, paste0(var, "_annual_breakpoints.png")), bp_plot,
         width = 150, height = 170, units = "mm", dpi = 400)

  ## ---- Seasonal means (DJF = Dec of previous year + Jan + Feb) ----
  data_seasonal <- dw %>%
    group_by(Zone, season, season_year) %>%
    filter(n_distinct(Month) == 3) %>%            # complete seasons only
    summarise(value_mean = mean(value, na.rm = TRUE), .groups = "drop") %>%
    mutate(value_mean = ifelse(is.nan(value_mean), NA_real_, value_mean)) %>%
    rename(Year = season_year)

  write_csv(
    data_seasonal %>% pivot_wider(names_from = Zone, values_from = value_mean),
    file.path(results_dir, paste0(var, "_seasonal_summary.csv"))
  )

  seasonal_trend_tests <- data_seasonal %>%
    group_by(Zone, season) %>%
    summarise(safe_lm(value_mean, Year), .groups = "drop") %>%
    select(-lm_r2)
  write_csv(seasonal_trend_tests, file.path(results_dir, paste0(var, "_seasonal_trend_tests.csv")))

  seasonal_box <- ggplot(dw, aes(x = season, y = value, color = Zone)) +
    geom_boxplot(na.rm = TRUE) +
    facet_grid(Zone ~ .) +
    scale_color_manual(values = palette_zone) +
    labs(title = paste0("Seasonal distribution of monthly ", disp_name_full), x = NULL, y = y_lab) +
    theme(legend.position = "none")

  seasonal_trend_plot <- ggplot(data_seasonal, aes(Year, value_mean, color = Zone, fill = Zone)) +
    geom_point(alpha = 0.3, na.rm = TRUE) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, na.rm = TRUE) +
    facet_grid(Zone ~ season, scales = "free_y") +
    scale_color_manual(values = palette_zone) +
    scale_fill_manual(values = palette_zone) +
    labs(title = paste0("Seasonal trends — ", disp_name_full), x = NULL, y = y_lab) +
    theme(legend.position = "none")

  ggsave(file.path(results_dir, paste0(var, "_seasonal_box.png")), seasonal_box,
         width = 183, height = 150, units = "mm", dpi = 400)
  ggsave(file.path(results_dir, paste0(var, "_seasonal_trend.png")), seasonal_trend_plot,
         width = 183, height = 150, units = "mm", dpi = 400)

  ## ---- Monthly means / climatology ----
  data_monthly <- dw %>%
    group_by(Zone, month_name, Month) %>%
    summarise(value_mean = mean(value, na.rm = TRUE), .groups = "drop") %>%
    mutate(value_mean = ifelse(is.nan(value_mean), NA_real_, value_mean))

  monthly_trend_tests <- dw %>%
    group_by(Zone, month_name) %>%
    summarise(safe_lm(value, Year), .groups = "drop") %>%
    select(-lm_r2)
  write_csv(monthly_trend_tests, file.path(results_dir, paste0(var, "_monthly_trend_tests.csv")))

  monthly_climatology <- ggplot(data_monthly, aes(month_name, value_mean, group = Zone, color = Zone)) +
    geom_line(na.rm = TRUE) +
    geom_point(na.rm = TRUE) +
    scale_color_manual(values = palette_zone) +
    labs(title = paste0("Monthly climatology — ", disp_name_full), x = NULL, y = y_lab, color = "Zone") +
    theme(axis.text.x = element_text(angle = 90))

  monthly_box <- ggplot(dw, aes(month_name, value, color = Zone)) +
    geom_boxplot(outlier.size = 0.7, na.rm = TRUE) +
    facet_grid(Zone ~ .) +
    scale_color_manual(values = palette_zone) +
    labs(title = paste0("Monthly means — ", disp_name_full), x = NULL, y = y_lab) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 90))

  monthly_combo <- plot_grid(monthly_box, monthly_climatology, rel_widths = c(2, 1.3), nrow = 1)
  ggsave(file.path(results_dir, paste0(var, "_monthly.png")), monthly_combo,
         width = 220, height = 120, units = "mm", dpi = 400)

  ## ---- Dynamic Factor Analysis (common trends across zones) ----
  dfa_wide <- data_annual %>%
    select(Zone, Year, value_annual) %>%
    pivot_wider(names_from = Zone, values_from = value_annual) %>%
    arrange(Year)

  dfa_mat <- dfa_wide %>% select(-Year) %>% as.matrix() %>% t()
  row_sd  <- apply(dfa_mat, 1, sd, na.rm = TRUE)
  if (any(row_sd == 0 | is.na(row_sd))) {
    message("  Skipping DFA for ", var, ": one or more zones have zero variance.")
    return(invisible(NULL))
  }
  dfa_mat_z <- t(scale(t(dfa_mat)))
  rownames(dfa_mat_z) <- colnames(dfa_wide)[-1]
  colnames(dfa_mat_z) <- dfa_wide$Year

  fit_dfa <- function(n_trends) {
    MARSS(dfa_mat_z, model = list(m = n_trends, R = "diagonal and equal"),
          form = "dfa", z.score = FALSE, silent = TRUE, control = list(maxit = 2000))
  }

  dfa_models <- map(1:min(2, nrow(dfa_mat_z) - 1), fit_dfa)
  aicc_vals  <- map_dbl(dfa_models, ~ .x$AICc)
  best_idx   <- which.min(aicc_vals)
  best_dfa   <- dfa_models[[best_idx]]
  write_csv(tibble(n_trends = seq_along(aicc_vals), AICc = aicc_vals),
            file.path(results_dir, paste0(var, "_dfa_aicc.csv")))

  trends_est <- as.data.frame(t(best_dfa$states)) %>%
    mutate(Year = dfa_wide$Year) %>%
    pivot_longer(-Year, names_to = "trend", values_to = "trend_value")

  dfa_plot <- ggplot(trends_est, aes(Year, trend_value, color = trend)) +
    geom_line(linewidth = 1) +
    labs(title = paste0(disp_name_full, " — MARSS/DFA common trend(s), best model m = ", best_idx),
         x = NULL, y = "Trend (standardized units)")
  ggsave(file.path(results_dir, paste0(var, "_dfa.png")), dfa_plot,
         width = 183, height = 120, units = "mm", dpi = 400)

  loadings <- as.data.frame(coef(best_dfa, type = "matrix")$Z)
  rownames(loadings) <- rownames(dfa_mat_z)
  write_csv(loadings %>% rownames_to_column("Zone"), file.path(results_dir, paste0(var, "_dfa_loadings.csv")))

  invisible(NULL)
}

## ---- Run for every bathymetry file, and every variable within it ----
failures <- list()
for (data_file in data_files) {
  loaded <- load_bathymetry_file(data_file)
  for (v in all_variables) {
    res <- tryCatch(
      analyse_variable(v, loaded$data_wide, loaded$bathymetry_tag),
      error = function(e) {
        message("  !! ", v, " (", loaded$bathymetry_tag, ") failed: ", conditionMessage(e))
        failures[[paste(loaded$bathymetry_tag, v)]] <<- conditionMessage(e)
        NULL
      }
    )
  }
}

## ---- Done ----
if (length(failures) > 0) {
  message("\n", length(failures), " analysis run(s) failed:")
  print(failures)
} else {
  message("\nAll ", length(data_files) * length(all_variables), " analyses completed.")
}
sessionInfo()
