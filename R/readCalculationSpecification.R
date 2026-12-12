# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of esteva: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Read a calculation specification
#'
#' Reads and validates `calc.json`, the recipe of a classical,
#' disaggregation, scenario or gmpe calculation.
#' @param path Path of the recipe, `calcs/<mode>/<modelID>.json`, or
#'   `calcs/scenario/<siteID>/<modelID>.json` for a scenario.
#' @param siteID Site identifier that owns a scenario recipe, checked against
#'   its directory; `NULL` skips that check.
#' @return `list(spec, path)`: the validated recipe as parsed from JSON and
#'   its normalized path. The pointers `ssmDir`, `ssmFile`, `gmmDir`,
#'   `gmmFile` and the region map `TRT` are read in `spec`. Each declared
#'   list of intensity measures (`job.disaggregation.imts`,
#'   `job.calculation.intensity_measure_types`, `intensity_measure_types`),
#'   an array or comma-separated text, is returned as a character vector of
#'   trimmed names, the list the packages are written with. Reads `path`;
#'   writes nothing.
#' @details A rule that fails stops with the file name and the key:
#'   a `null` value left from a template; `modelID` that is not an identifier
#'   equal to the file name; a mode other than `classical`, `disaggregation`,
#'   `scenario` or `gmpe`, or a directory that does not match it;
#'   `sourceDisagg.imls`; an incomplete SRMw target; a missing required key of the
#'   mode; a region code outside `ASC`, `SCC`, `SIF`, `SIS`, `SIS30` and
#'   `SIS55`. A classical or disaggregation recipe does not declare
#'   `job.calculation.investigation_time`, `job.output.poes`,
#'   `job.disaggregation.poes_disagg` or `job.disaggregation.iml_disagg`: the
#'   investigation time and the probabilities come from the `IT_*.ini` of
#'   `ssmDir` when the package is built. Its `poesExtra`, when declared, is
#'   one text of distinct probabilities in (0, 1) separated by spaces, which
#'   the packer appends to those of the `IT_*.ini`; no other mode declares
#'   it. Each key of its `job.erf` holds one value. It does not declare
#'   `job.site_params` or `job.geometry`, which the packer writes,
#'   nor keys of `job.logic_tree` other than `number_of_logic_tree_samples`
#'   and `max_potential_paths`. A scenario recipe declares `rake` and `msr` in
#'   `ruptureBase` or in every variant and `random_seed` in `job.calculation`
#'   (a seed only in `job.general` is an error), and does not declare
#'   `job.site_params`; a gmpe recipe declares `rupture.rake`,
#'   `rupture.strike`, `rupture.dip` and `rupture.msr`. Every declared
#'   intensity measure is PGA or SA(T), and `intensityMeasureTypes` is not a
#'   key.
#'   For SRMw, `sourceDisagg` declares `enabled = true`, `vs30`, exactly one
#'   positive `TR` (years) or `poe` in (0, 1), nonempty distinct `imts`, and
#'   `mag_bin_width`, `distance_bin_width`, `coordinate_bin_width` and
#'   `num_epsilon_bins`. The recipe also declares `maximum_distance` and
#'   `truncation_level` in `job.calculation`. It supplies no fixed IMLs or
#'   `job.general.postproc_*`: levels come from the classical parent. A
#'   block containing only `enabled` and `vs30` retains source-rate output.
#' @examples
#' Dir <- file.path(tempfile("calcs"), "gmpe")
#' dir.create(Dir, recursive = TRUE)
#' FILE <- file.path(Dir, "GMPEASC.json")
#' writeLines('{"modelID": "GMPEASC", "mode": "gmpe", "description": "ASC attenuation grid",
#'   "gmmDir": "gmm", "TRT": {"ASC": "ASC"},
#'   "grid": {"Mw": {"min": 4.5, "max": 9.0, "step": 0.1},
#'            "Repi": {"min": 25, "max": 500, "n": 24}},
#'   "dep": 15, "vs30": 760,
#'   "rupture": {"rake": 0, "strike": 0, "dip": 90, "msr": "WC1994"}}', FILE)
#' readCalculationSpecification(FILE)$spec[c("modelID", "mode", "TRT", "rupture")]
#' unlink(dirname(Dir), recursive = TRUE)
#' @export
readCalculationSpecification <- function(path, siteID = NULL) {
  Calc <- .readJSON(path)
  check <- function(ok, message) if (!isTRUE(ok)) stop(path, ": ", message, call. = FALSE)
  Nulls <- .listNullKeys(Calc)
  check(!length(Nulls), paste0("complete the template values: ", paste(Nulls, collapse = ", ")))

  ID <- Calc[["modelID"]]
  check(!is.null(ID), "missing modelID")
  tryCatch(.checkID(ID, "modelID"), error = function(e) stop(path, ": ", conditionMessage(e), call. = FALSE))
  Name <- sub("\\.json$", "", basename(path))
  check(identical(ID, Name), paste0("modelID '", ID, "' != filename basename '", Name, "'"))
  Mode <- Calc[["mode"]]
  check(!is.null(Mode), "missing mode")
  check(length(Mode) == 1L && Mode %in% c("classical", "disaggregation", "scenario", "gmpe"),
        paste0("invalid mode: '", paste(Mode, collapse = ", "), "'"))
  Calc$sourceDisagg <- .checkSourceDisagg(Calc, check)

  # A scenario belongs to one site, calcs/scenario/<siteID>/<modelID>.json;
  # the other modes cover the whole project and stay flat under their mode.
  DIR <- dirname(normalizePath(path, mustWork = FALSE))
  Parent <- basename(DIR)
  if (Parent != Mode) {
    check(basename(dirname(DIR)) == Mode, paste0("mode '", Mode, "' != parent dir '", Parent, "'"))
    check(is.null(siteID) || Parent == siteID, paste0("per-site calc dir '", Parent, "' != siteID '", siteID, "'"))
  }
  if (Parent == Mode) {
    check(Mode != "scenario", paste0("scenario calc must live under calcs/scenario/<siteID>/, not flat: ",
                                     basename(path)))
  }

  Required <- switch(Mode,
                     scenario = c("gmmDir", "TRT", "ruptureBase", "ruptureVariants", "job"),
                     gmpe = c("gmmDir", "TRT", "grid", "dep", "rupture"),
                     c("ssmDir", "ssmFile", "gmmDir", "gmmFile", "TRT", "imtl", "job"))
  for (Key in Required) check(!is.null(Calc[[Key]]), paste0("missing ", Key))
  TRT <- Calc[["TRT"]]
  check(is.list(TRT) && length(names(TRT)) > 0L, "TRT must be non-empty object")
  Unknown <- setdiff(names(TRT), TRTS)
  check(!length(Unknown), paste0("non-canonical TRTs: ", paste(Unknown, collapse = ", ")))
  Job <- Calc[["job"]]
  Calculation <- Job[["calculation"]]
  check(!("intensityMeasureTypes" %in% c(names(Calculation), names(Calc))),
        "intensityMeasureTypes is not a recipe key; use intensity_measure_types")

  # Each list of intensity measures is normalized once, here, and the recipe
  # returns it in that form.
  if (Mode == "scenario") {
    .checkScenarioRecipe(Calc, check)
    Calc$job$calculation$intensity_measure_types <-
      .normalizeIMTs(Calculation[["intensity_measure_types"]], "job.calculation.intensity_measure_types", check)
  }
  if (Mode == "gmpe") {
    for (Key in c("rake", "strike", "dip", "msr")) {
      check(!is.null(Calc[["rupture"]][[Key]]), paste0("rupture.", Key, " is missing"))
    }
    Calc$intensity_measure_types <- .normalizeIMTs(Calc[["intensity_measure_types"]], "intensity_measure_types", check)
  }
  if (Mode %in% c("classical", "disaggregation")) .checkHazardRecipe(Calc, check)
  if (!Mode %in% c("classical", "disaggregation")) {
    check(is.null(Calc[["poesExtra"]]), "poesExtra extends a classical or disaggregation recipe only")
  }
  if (Mode == "disaggregation") {
    Calc$job$disaggregation$imts <- .normalizeIMTs(Job[["disaggregation"]][["imts"]], "job.disaggregation.imts", check)
    check(length(Calc$job$disaggregation$imts) > 0L, "disagg requires job.disaggregation.imts")
  }
  list(spec = Calc, path = normalizePath(path))
}

# A source-first recipe may also request SRMw. Its scientific controls are
# explicit; an enabled/vs30-only recipe retains its AEPS contract.
.checkSourceDisagg <- function(calc, check) {
  Source <- calc[["sourceDisagg"]]
  if (is.null(Source)) return(NULL)
  check(is.list(Source), "sourceDisagg must be an object")
  check(is.null(Source[["imls"]]), "sourceDisagg.imls is unsupported; levels come from the classical parent")
  Bins <- c("mag_bin_width", "distance_bin_width", "coordinate_bin_width", "num_epsilon_bins")
  check(!length(setdiff(names(Source), c("enabled", "vs30", "TR", "poe", "imts", Bins))),
        "unsupported sourceDisagg key")
  if (!length(setdiff(names(Source), c("enabled", "vs30")))) return(Source)
  check(calc[["mode"]] == "classical" && isTRUE(Source[["enabled"]]),
        "SRMw requires classical mode and sourceDisagg.enabled = true")
  check(xor(is.null(Source[["TR"]]), is.null(Source[["poe"]])),
        "declare exactly one of sourceDisagg.TR and sourceDisagg.poe")
  for (Key in c(intersect(c("TR", "poe"), names(Source)), "vs30", Bins)) {
    x <- Source[[Key]]
    check(is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0,
          paste0("sourceDisagg.", Key, " must be one finite positive number"))
    if (Key == "poe") check(x < 1, "sourceDisagg.poe must be in (0, 1)")
    if (Key %in% c("vs30", "num_epsilon_bins")) check(x == floor(x), paste0("sourceDisagg.", Key, " must be an integer"))
  }
  Source$imts <- .normalizeIMTs(Source[["imts"]], "sourceDisagg.imts", check)
  check(length(Source$imts) > 0L && !anyDuplicated(.resolveIMTPeriod(Source$imts)),
        "sourceDisagg.imts must declare distinct PGA or SA(T) targets")
  for (Key in c("maximum_distance", "truncation_level")) {
    check(!is.null(calc[["job"]][["calculation"]][[Key]]), paste0("SRMw requires explicit job.calculation.", Key))
  }
  check(!any(c("postproc_func", "postproc_args") %in% names(calc[["job"]][["general"]])),
        "SRMw owns postproc_func and postproc_args; remove them from job.general")
  Source
}

# Dotted names of every JSON null of a parsed recipe, in its order: a null is
# a template value the user has not completed.
.listNullKeys <- function(x, prefix = character()) {
  if (!is.list(x)) return(character())
  Keys <- names(x)
  if (is.null(Keys)) Keys <- as.character(seq_along(x))
  unlist(lapply(seq_along(x), function(i) {
    Name <- paste(c(prefix, Keys[[i]]), collapse = ".")
    if (is.null(x[[i]])) return(Name)
    .listNullKeys(x[[i]], c(prefix, Keys[[i]]))
  }), use.names = FALSE)
}

# Intensity measures declared as an array or as comma-separated text, as one
# vector of trimmed names, each PGA or SA(T); NULL when none is declared.
.normalizeIMTs <- function(IMTs, key, check) {
  if (is.null(IMTs)) return(NULL)
  IMTs <- trimws(unlist(strsplit(as.character(unlist(IMTs, use.names = FALSE)), ",")))
  IMTs <- IMTs[nzchar(IMTs)]
  # .resolveIMTPeriod signals nothing but the unsupported-IMT error.
  tryCatch(.resolveIMTPeriod(IMTs), error = function(e) check(FALSE, paste0(key, ": ", conditionMessage(e))))
  IMTs
}

# The literals of probabilities written as space- or comma-separated text.
.splitPOEs <- function(text) unlist(strsplit(trimws(text), "[[:space:],]+"))

# Probabilities of exceedance as space- or comma-separated text or numbers,
# returned as numbers once each lies in (0, 1).
.checkPOEs <- function(x, key, check) {
  if (is.character(x)) x <- .splitPOEs(x)
  POE <- suppressWarnings(as.numeric(unlist(x, use.names = FALSE)))
  check(length(POE) > 0L && all(is.finite(POE) & POE > 0 & POE < 1),
        paste0(key, " must hold probabilities in (0, 1)"))
  POE
}

# Classical and disaggregation recipes: no investigation time or
# probabilities of their own (the IT_*.ini of ssmDir owns them), the
# probabilities that extend it, one value per job.erf key, IMT levels and the
# sections the packer owns.
.checkHazardRecipe <- function(Calc, check) {
  Mode <- Calc[["mode"]]
  Job <- Calc[["job"]]
  check(!identical(Job[["general"]][["postproc_func"]], "disagg_by_rel_sources.main"),
        "declare the SRMw target in sourceDisagg; job.general.postproc_func would reuse fixed IMLs across sites")
  Owned <- list(job.calculation.investigation_time = Job[["calculation"]][["investigation_time"]],
                job.output.poes = Job[["output"]][["poes"]],
                job.disaggregation.poes_disagg = Job[["disaggregation"]][["poes_disagg"]],
                job.disaggregation.iml_disagg = Job[["disaggregation"]][["iml_disagg"]])
  for (Key in names(Owned)) {
    check(is.null(Owned[[Key]]), paste0(Key, " comes from the IT_*.ini of ssmDir (", Calc[["ssmDir"]],
                                        "); remove it from the recipe"))
  }
  Extra <- Calc[["poesExtra"]]
  if (!is.null(Extra)) {
    check(is.character(Extra) && length(Extra) == 1L && !grepl(",", Extra, fixed = TRUE),
          "poesExtra must be one text of probabilities separated by spaces")
    POE <- .checkPOEs(Extra, "poesExtra", check)
    check(!anyDuplicated(POE), paste0("poesExtra repeats ", paste(unique(POE[duplicated(POE)]), collapse = ", ")))
  }
  ERFKeys <- names(Job[["erf"]])
  check(is.null(Job[["erf"]]) || (is.list(Job[["erf"]]) && !is.null(ERFKeys) && all(nzchar(ERFKeys))),
        "job.erf must be an object of keys")
  for (Key in ERFKeys) {
    Value <- Job[["erf"]][[Key]]
    check(is.atomic(Value) && length(Value) == 1L, paste0("job.erf.", Key, " must be one value"))
  }
  IMTL <- Calc[["imtl"]]
  check(!is.null(IMTL[["min"]]) && !is.null(IMTL[["max"]]) && !is.null(IMTL[["n"]]), "imtl requires min, max, n")
  check(IMTL[["min"]] < IMTL[["max"]], "imtl.min must be < imtl.max")
  check(as.integer(IMTL[["n"]]) >= 2L, "imtl.n must be >= 2")
  for (Key in c("site_params", "geometry")) {
    check(is.null(Job[[Key]]), paste0("job.", Key, " is written by the packer and cannot be declared"))
  }
  .checkLogicTreeKeys(Job[["logic_tree"]], check)
  Disaggregation <- Job[["disaggregation"]]
  if (Mode == "classical") check(is.null(Disaggregation), "classical mode forbids job.disaggregation")
  if (Mode == "disaggregation") {
    check(!is.null(Disaggregation), "disagg mode requires job.disaggregation")
    check(!isTRUE(Calc[["sourceDisagg"]][["enabled"]]), "sourceDisagg.enabled forbidden in disaggregation mode")
  }
  invisible(NULL)
}

# Scenario recipes: one region, the rupture and the engine controls the
# helper reads, with rake, msr and random_seed from the recipe.
.checkScenarioRecipe <- function(Calc, check) {
  Job <- Calc[["job"]]
  Calculation <- Job[["calculation"]]
  check(length(Calc[["TRT"]]) == 1L, "scenario mode requires exactly one TRT")
  Base <- Calc[["ruptureBase"]]
  Variants <- Calc[["ruptureVariants"]]
  check(is.list(Base), "ruptureBase must be an object")
  check(is.list(Variants) && length(Variants) > 0L, "ruptureVariants must be a non-empty array")
  check(!is.null(Calculation), "scenario mode requires job.calculation")
  for (Key in c("maximum_distance", "truncation_level", "number_of_ground_motion_fields")) {
    check(!is.null(Calculation[[Key]]), paste0("scenario job.calculation missing ", Key))
  }
  check(is.null(Calculation[["gsim"]]), "scenario mode uses gmmDir/TRT; job.calculation.gsim is forbidden")
  check(is.null(Calculation[["gsim_logic_tree_file"]]), "scenario mode sets gsim_logic_tree_file from gmmDir/TRT")
  check(is.null(Job[["disaggregation"]]), "scenario mode forbids job.disaggregation")
  for (i in seq_along(Variants)) {
    for (Key in c("rake", "msr")) {
      check(!is.null(Variants[[i]][[Key]]) || !is.null(Base[[Key]]),
            paste0("ruptureBase.", Key, " is missing for variant ", i))
    }
  }
  # The ruptures are seeded from job.calculation only (B1, D3b).
  check(!is.null(Calculation[["random_seed"]]) || is.null(Job[["general"]][["random_seed"]]),
        "random_seed belongs in job.calculation, not only in job.general")
  check(!is.null(Calculation[["random_seed"]]), "job.calculation.random_seed is missing")
  check(is.null(Job[["site_params"]]), "scenario mode writes [site_params]; job.site_params is forbidden")
  invisible(NULL)
}
