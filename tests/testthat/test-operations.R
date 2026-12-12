# The registry of operations that the command-line interface reads from the
# installed package, against the functions it names: the interface decodes
# INPUT.json and the verb options with these argument kinds and refuses a
# registry whose schema it does not read.
REGISTRY <- jsonlite::read_json(system.file("api", "operations.json", package = "esteva"), simplifyVector = FALSE)

test_that("the registry has schema 1, the schema the command-line interface reads", {
  expect_identical(REGISTRY$schema, 1L)
})

test_that("every export has exactly one entry, and every entry exactly the formal arguments of its function", {
  Functions <- vapply(REGISTRY$operations, `[[`, "", "function")
  expect_setequal(Functions, getNamespaceExports("esteva"))
  expect_false(anyDuplicated(Functions) > 0L)
  for (Entry in REGISTRY$operations) {
    Formals <- formals(getExportedValue("esteva", Entry[["function"]]))
    expect_identical(vapply(Entry$arguments, `[[`, "", "name"), as.character(names(Formals)), info = Entry$name)
    # An argument is required exactly when its formal has no default.
    expect_identical(vapply(Entry$arguments, function(x) isTRUE(x$required), logical(1L)),
                     unname(vapply(Formals, function(x) identical(x, quote(expr = )), logical(1L))), info = Entry$name)
  }
})

test_that("every entry uses the vocabulary that the command-line interface decodes", {
  Names <- vapply(REGISTRY$operations, `[[`, "", "name")
  expect_false(anyDuplicated(Names) > 0L)
  Kinds <- c("number", "integer", "text", "logical", "table", "tables", "named", "namedText", "numberOrNull", "rds",
             "path")
  for (Entry in REGISTRY$operations) {
    expect_true(Entry$route %in% c("general", "compatibility", "project", "meta"), info = Entry$name)
    expect_identical(Entry$random, "none", info = Entry$name)
    expect_true(is.logical(Entry$json) && length(Entry$json) == 1L, info = Entry$name)
    expect_true(Entry$family %in% c("openquake", "sources", "spectra", "scenario", "design", "project", "meta"),
                info = Entry$name)
    expect_identical(unlist(Entry$interfaces), c("R", "CLI"), info = Entry$name)
    expect_identical(!is.null(Entry$usage), Entry$route == "project", info = Entry$name)
    for (Argument in Entry$arguments) {
      expect_true(Argument$kind %in% Kinds, info = paste(Entry$name, Argument$name))
      for (Column in Argument$columns) {
        expect_true(Column$type %in% c("double", "integer", "text", "logical"), info = paste(Entry$name, Argument$name))
        expect_true(is.logical(Column$null) && length(Column$null) == 1L, info = paste(Entry$name, Argument$name))
      }
    }
    # An example is an INPUT.json of the function's arguments, required ones included.
    if (!is.null(Entry$example)) {
      Names.argument <- vapply(Entry$arguments, `[[`, "", "name")
      Required <- Names.argument[vapply(Entry$arguments, function(x) isTRUE(x$required), logical(1L))]
      expect_true(all(names(Entry$example) %in% Names.argument) && all(Required %in% names(Entry$example)),
                  info = Entry$name)
    }
  }
  # Function operations and listCalculations, the --list form of extract, are
  # named as their functions; the verbs and doctor are the only other names.
  Functions <- vapply(REGISTRY$operations, `[[`, "", "function")
  Other <- Names != Functions
  expect_identical(stats::setNames(Functions[Other], Names[Other]),
                   c(doctor = "describeModule", init = "writeSpecificationTemplate", pack = "packOpenQuake",
                     run = "submitCalculations", extract = "extractCalculations", info = "describeCalculation",
                     webui = "openServer", check = "describeServer", process = "processProject",
                     products = "listProjectTables", query = "queryProjectTable"))
})
