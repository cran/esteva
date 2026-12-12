# Synthetic OpenQuake classical exports for one cell: the total hazard curves
# (investigation_time in its header) and the source-first rates.
writeZipMember <- function(zipfile, member, lines) {
  zipfile <- file.path(normalizePath(dirname(zipfile), mustWork = TRUE), basename(zipfile))
  Stage <- tempfile("saep-stage-")
  dir.create(Stage)
  on.exit(unlink(Stage, recursive = TRUE), add = TRUE)
  writeLines(lines, file.path(Stage, member), useBytes = TRUE)
  Previous <- setwd(Stage)
  on.exit(setwd(Previous), add = TRUE)
  utils::zip(zipfile = zipfile, files = member, flags = "-q")
  zipfile
}

writeSAEPArchives <- function(outputDir, modelID, siteID, vs30, sources, total = TRUE) {
  DIR <- file.path(outputDir, "classical", modelID, siteID, vs30)
  dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
  if (total) {
    writeZipMember(
      file.path(DIR, sprintf("hazard_curves.%s.%s.%s.zip", modelID, siteID, vs30)),
      "hazard_curve-mean-PGA_1.csv",
      c("#,,,\"generated_by='OpenQuake engine 3.25.0', investigation_time=50.0, imt='PGA'\"",
        "lon,lat,depth,poe-0.1,poe-0.2", "-70.5,-30.5,0.0,0.3,0.1"))
  }
  Rows <- unlist(lapply(seq_along(sources), function(i) sprintf(
    "%s,PGA,%s,%s", sources[[i]], c(0.1, 0.2), c(0.010, 0.002) / i)))
  writeZipMember(
    file.path(DIR, sprintf("hazard_curves_by_source.%s.%s.%s.zip", modelID, siteID, vs30)),
    "mean_rates_by_src_1.csv",
    c("#,,,\"generated_by='OpenQuake engine 3.25.0', lon=-70.5, lat=-30.5\"",
      "source_id,imt,iml,afoe", Rows))
  DIR
}

# A minimal source-model logic tree naming `sources.xml`, which carries the ids.
writeSourceTree <- function(root, ids) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  writeLines(c(
    '<?xml version="1.0" encoding="utf-8"?>',
    '<nrml xmlns="http://openquake.org/xmlns/nrml/0.5">',
    '  <logicTree logicTreeID="lt1"><logicTreeBranchSet uncertaintyType="sourceModel" branchSetID="bs1">',
    '    <logicTreeBranch branchID="b1"><uncertaintyModel>sources.xml</uncertaintyModel><uncertaintyWeight>1</uncertaintyWeight></logicTreeBranch>',
    '  </logicTreeBranchSet></logicTree>',
    '</nrml>'), file.path(root, "ssmLT.xml"))
  writeLines(c('<?xml version="1.0" encoding="utf-8"?>', '<nrml xmlns="http://openquake.org/xmlns/nrml/0.5">',
               sprintf('  <pointSource id="%s" name="%s"/>', ids, ids), '</nrml>'),
             file.path(root, "sources.xml"))
  root
}
