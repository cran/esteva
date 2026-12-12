# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The job.ini of a classical or disaggregation package: its configuration
# from the recipe, the site and the IT_*.ini of the source model, then its
# text. The bytes are the reference job.ini bytes for the same recipe with the
# investigation time and probabilities of that file; keys and sections the
# recipe adds beyond them are written in the recipe's order.

# Sections of job that the configuration consumes; any other is written as
# its own section after [output].
JOBSECTIONS <- c("general", "erf", "calculation", "output", "disaggregation", "logic_tree")

.buildConfiguration <- function(calc, site, policy, ssmFile, gmmFile, VS30) {
  Job <- calc[["job"]]
  Config <- list(
    general = Job[["general"]] %||% list(),
    erf = utils::modifyList(ERF, Job[["erf"]] %||% list()),
    site_params = list(siteParamsModel = site[["siteParamsModel"]] %||% "hybrid",
                       reference_vs30_type = site[["siteParams"]][["reference_vs30_type"]] %||% "inferred"),
    calculation = Job[["calculation"]] %||% list(),
    output = Job[["output"]] %||% list(),
    extra = Job[setdiff(names(Job), JOBSECTIONS)]
  )
  Config$calculation$source_model_logic_tree_file <- ssmFile
  Config$calculation$gsim_logic_tree_file <- gmmFile
  Config$calculation$investigation_time <- policy$investigation_time
  Config$calculation$truncation_level <- Config$calculation[["truncation_level"]] %||% TRUNCATION
  IMLines <- if (calc[["mode"]] == "classical") IMTLINES else .buildDisaggregationIMTLines(Job[["disaggregation"]][["imts"]])
  IMTL <- calc[["imtl"]]
  Config$calculation$intensity_measure_types_and_levels <-
    c("{", .applyIMTLBounds(IMLines, IMTL[["min"]], IMTL[["max"]], IMTL[["n"]]))
  if (calc[["mode"]] == "classical") Config$output$poes <- policy$poes
  if (calc[["mode"]] == "disaggregation") {
    Config$disaggregation <- Job[["disaggregation"]]
    Config$disaggregation$poes_disagg <- policy$poes
    if (!is.null(policy$num_rlzs_disagg)) Config$disaggregation$num_rlzs_disagg <- policy$num_rlzs_disagg
  }
  # By-source output for exactly one velocity, the reference one by default.
  BySource <- calc[["sourceDisagg"]]
  if (calc[["mode"]] == "classical" && isTRUE(BySource[["enabled"]]) &&
      as.integer(VS30) == as.integer(BySource[["vs30"]] %||% VREF)) {
    Config$general$ps_grid_spacing <- 0L
    Config$general$disagg_by_src <- TRUE
    Config$general$use_rates <- TRUE
    if (length(BySource[["imts"]])) {
      POE <- BySource[["poe"]]
      if (is.null(POE)) POE <- -expm1(-policy$investigation_time / BySource$TR)
      if (!is.finite(POE) || POE <= 0 || POE >= 1) stop("sourceDisagg target is outside representable (0, 1)")
      POE <- .formatNumber(POE)
      POEs <- .splitPOEs(policy$poes)
      i <- match(POE, vapply(as.numeric(POEs), .formatNumber, ""))
      if (!is.na(i)) POE <- POEs[[i]]
      Config$sourceDisagg <- list(poe = POE, imts = I(BySource$imts),
                                  bins = BySource[c("mag_bin_width", "distance_bin_width", "coordinate_bin_width", "num_epsilon_bins")])
      Config$output$poes <- paste(unique(c(POEs, POE)), collapse = " ")
      Config$output$mean <- TRUE
      Config$output$hazard_maps <- TRUE
      IMTs <- c(IMTS, BySource$imts[!.resolveIMTPeriod(BySource$imts) %in% .resolveIMTPeriod(IMTS)])
      Config$calculation$intensity_measure_types_and_levels <-
        c("{", .applyIMTLBounds(.buildDisaggregationIMTLines(IMTs), IMTL$min, IMTL$max, IMTL$n))
    }
  }
  Config
}

.buildJobINI <- function(config, description, mode, lon, lat, VS30, plan) {
  Depths <- .computeSiteDepths(site = config$site_params, VS30 = VS30)
  Calc <- config$calculation
  SMLT <- Calc$source_model_logic_tree_file
  GSIM <- Calc$gsim_logic_tree_file
  Lines <- character()
  add <- function(...) Lines <<- c(Lines, paste0(...))
  writeKeys <- function(values, first, skip = first) {
    for (Key in first) if (!is.null(values[[Key]])) add(Key, " = ", .formatScalar(values[[Key]]))
    for (Key in sort(names(values))) if (!Key %in% skip) add(Key, " = ", .formatScalar(values[[Key]]))
  }

  add("[general]")
  add("description = ", description)
  add("calculation_mode = ", mode)
  writeKeys(config$general, c("random_seed", "concurrent_tasks", "postproc_func", "postproc_args"))
  add("")

  add("[site_params]")
  add("reference_vs30_type = ", config$site_params$reference_vs30_type)
  add("reference_vs30_value = ", VS30)
  add("reference_depth_to_1pt0km_per_sec = ", sprintf("%.3f", Depths$z1pt0))
  add("reference_depth_to_2pt5km_per_sec = ", sprintf("%.3f", Depths$z2pt5))
  add("")

  add("[geometry]")
  add("# sites = LON LAT")
  add(sprintf("sites = %.4f %.4f", lon, lat))

  add("[logic_tree]")
  add("# -----------------------------------------------------------------")
  add("# Logic-tree path accounting (computed from XML)")
  add("#   SMLT (sources) = ", basename(SMLT))
  add("#     N_smlt_paths = ", plan$sourcePathCount)
  if (length(plan$TRT)) add("#     TRTs = ", paste(plan$TRT, collapse = ", "))
  add("#   GSIM LT (GMPE) = ", basename(GSIM))
  add("#     N_gsim_paths = ", plan$GMMPathCount)
  if (length(plan$included)) {
    Included <- vapply(plan$included, function(x) {
      if (is.na(x$applyToTRT) || !nzchar(x$applyToTRT)) paste0("ALL=", x$n) else paste0(x$applyToTRT, "=", x$n)
    }, "")
    add("#     Included = ", paste(Included, collapse = ", "))
  }
  add("#   p = N_smlt_paths * N_gsim_paths = ", plan$pathCount, " potential paths")
  add("#")
  add("# Notes:")
  add("# - classical: number_of_logic_tree_samples = 0 => full enumeration")
  add("#              (requires max_potential_paths >= p)")
  add("# - classical: number_of_logic_tree_samples > 0 => sampling")
  add("#              (N >= p => oversampling/duplicates; see oversampling=forbid)")
  add("# - event_based: number_of_logic_tree_samples must be < 65,536 (2**16)")
  add("#                (classical has no such cap)")
  add("# - for huge p: prefer sampling (N << p)")
  add("# -----------------------------------------------------------------")
  # The counts print as the producer of the reference products printed them (as.character of their
  # storage), so its packages and signatures are reproduced.
  add("number_of_logic_tree_samples = ", plan$sampleCount)
  if (plan$sampleCount == 0L && !is.na(plan$maxPaths)) add("max_potential_paths = ", plan$maxPaths)
  add("")

  add("[erf]")
  for (Key in names(config$erf)) add(Key, " = ", .formatScalar(config$erf[[Key]]))
  add("")

  add("[calculation]")
  add("source_model_logic_tree_file = ", SMLT)
  add("gsim_logic_tree_file = ", GSIM)
  for (Key in c("minimum_magnitude", "investigation_time")) {
    if (!is.null(Calc[[Key]])) add(Key, " = ", .formatScalar(Calc[[Key]]))
  }
  IMLines <- Calc$intensity_measure_types_and_levels
  add("intensity_measure_types_and_levels = {")
  Lines <- c(Lines, IMLines[-1L])
  if (!is.null(Calc$maximum_distance)) add("maximum_distance = ", .formatMaximumDistance(Calc$maximum_distance))
  if (!is.null(Calc$truncation_level)) add("truncation_level = ", .formatScalar(Calc$truncation_level))
  Handled <- c("source_model_logic_tree_file", "gsim_logic_tree_file", "minimum_magnitude", "investigation_time",
               "intensity_measure_types_and_levels", "maximum_distance", "truncation_level")
  for (Key in sort(names(Calc))) if (!Key %in% Handled) add(Key, " = ", .formatScalar(Calc[[Key]]))
  add("")

  if (mode == "disaggregation") {
    Disaggregation <- config$disaggregation %||% list()
    add("[disaggregation]")
    if (!is.null(Disaggregation$disagg_outputs)) add("disagg_outputs = ", .formatScalar(Disaggregation$disagg_outputs))
    for (Key in c("poes_disagg", "mag_bin_width", "distance_bin_width", "coordinate_bin_width",
                  "num_epsilon_bins", "num_rlzs_disagg")) {
      if (is.null(Disaggregation[[Key]])) next
      add(Key, " = ", if (Key == "poes_disagg") .formatPOEs(Disaggregation[[Key]]) else .formatScalar(Disaggregation[[Key]]))
    }
    Handled <- c("disagg_outputs", "poes_disagg", "mag_bin_width", "distance_bin_width", "coordinate_bin_width",
                 "num_epsilon_bins", "num_rlzs_disagg", "imts")
    for (Key in sort(names(Disaggregation))) {
      if (!Key %in% Handled) add(Key, " = ", .formatScalar(Disaggregation[[Key]]))
    }
    add("")
  }

  Output <- config$output
  add("[output]")
  First <- c("mean", "std", "individual_curves", "export_dir", "hazard_maps", "uniform_hazard_spectra")
  writeKeys(Output, First, skip = c(First, "quantiles", "poes"))
  if (!is.null(Output$quantiles)) {
    Quantiles <- Output$quantiles
    add("quantiles = ", if (is.character(Quantiles)) trimws(Quantiles)
        else paste(vapply(as.numeric(Quantiles), .formatNumber, ""), collapse = " "))
  }
  if (!is.null(Output$poes)) add("poes = ", .formatPOEs(Output$poes))
  add("")

  for (Section in names(config$extra)) {
    add("[", Section, "]")
    Values <- config$extra[[Section]]
    for (Key in names(Values)) add(Key, " = ", .formatScalar(Values[[Key]]))
    add("")
  }
  paste(Lines, collapse = "\n")
}

.formatScalar <- function(v) {
  if (is.logical(v)) return(if (v) "true" else "false")
  if (is.integer(v)) return(as.character(v))
  if (is.numeric(v)) return(.formatNumber(v))
  if (is.character(v)) return(v)
  stop("Unsupported scalar type: ", class(v))
}

.formatNumber <- function(x) sprintf("%.15g", x)

.formatPOEs <- function(v) {
  if (is.character(v) && length(v) == 1L) return(trimws(v))
  if (is.numeric(v)) return(paste(vapply(v, .formatNumber, ""), collapse = " "))
  stop("Invalid poes: ", class(v))
}

# maximum_distance as a dictionary with the key default or upper-case region
# codes; an integer value keeps a trailing point.
.formatMaximumDistance <- function(v) {
  format1 <- function(x) {
    x <- as.numeric(x)
    if (x == floor(x)) paste0(as.integer(x), ".") else .formatNumber(x)
  }
  if (is.numeric(v) && length(v) == 1L) return(paste0("{'default': ", format1(v), "}"))
  if (is.character(v) && length(v) == 1L) return(trimws(v))
  if (is.list(v)) {
    AUX <- vapply(names(v), function(k) {
      paste0("'", if (tolower(k) == "default") "default" else toupper(k), "': ", format1(v[[k]]))
    }, "")
    return(paste0("{", paste(AUX, collapse = ", "), "}"))
  }
  stop("Invalid maximum_distance: ", class(v))
}

# The levels logscale(min, max, n) of imtl on each IMT line.
.applyIMTLBounds <- function(lines, min, max, n) {
  Pattern <- "logscale\\(\\s*([^,]+?)\\s*,\\s*([^,]+?)\\s*,\\s*([0-9]+)\\s*\\)"
  vapply(lines, function(Line) {
    if (regexpr(Pattern, Line, perl = TRUE) == -1L) return(Line)
    sub(Pattern, paste0("logscale(", .formatNumber(min), ", ", .formatNumber(max), ", ", as.character(as.integer(n)), ")"),
        Line, perl = TRUE)
  }, "", USE.NAMES = FALSE)
}

# IMT lines of a disaggregation, padded like IMTLINES.
.buildDisaggregationIMTLines <- function(IMTs) {
  vapply(seq_along(IMTs), function(i) {
    paste0("    ", sprintf("%-10s", paste0('"', IMTs[[i]], '"')), ": logscale(1e-5, 5, 40)",
           if (i == length(IMTs)) "}" else ",")
  }, "")
}

# Reference depths of a site velocity: z1pt0 in metres and z2pt5 in km.
# Confirmed against the engine at full precision: OpenQuake's own reference
# site model writes 31.070148646647844 for vs30 = 800
# (qa_tests_data/mosaic/Projects/AELO/.../sites_CEA_dos.csv), which is the
# z1pt0 expression below without any division. hazardlib documents the unit
# twice (the Site docstring and calculate_z1pt0), and its own implementation
# of the same CY14 relation does not divide either.
.computeSiteDepths <- function(site, VS30) {
  Model <- tolower(site[["siteParamsModel"]] %||% "hybrid")
  x <- as.numeric(VS30)
  Z1 <- if (Model == "japan") {
    exp((-5.23 / 2.0) * log((x^2 + 412.39^2) / (1360^2 + 412.39^2)))
  } else {
    exp((-7.15 / 4.0) * log((x^4 + 571^4) / (1360^4 + 571^4)))
  }
  Z2 <- if (Model %in% c("california", "china", "italy", "turkey")) {
    exp(7.089 - 1.144 * log(x))
  } else {
    exp(5.359 - 1.102 * log(x))
  }
  list(z1pt0 = Z1, z2pt5 = Z2)
}
