# A synthetic OpenQuake source-disaggregation export for one classical cell:
# output/classical/<model>/<site>/<vs30>/disagg_by_source.<model>.<site>.<vs30>.zip
writeSRMwArchive <- function(outputDir, modelID, siteID, vs30, calcID, rows,
                             targetIML = c(PGA = 0.4, `SA(1.0)` = 0.2),
                             vs30Meta = as.numeric(vs30), memberIDs = calcID,
                             memberNames = sprintf("mean_disagg_by_src_%s.csv", memberIDs),
                             header = "source_id,mag,dist,eps,imt,afoe",
                             includeMetadata = FALSE) {
  DIR <- file.path(outputDir, "classical", modelID, siteID, vs30)
  dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
  Archive <- file.path(DIR, sprintf("disagg_by_source.%s.%s.%s.zip", modelID, siteID, vs30))
  if (file.exists(Archive)) unlink(Archive)
  Stage <- tempfile("srmw-stage-")
  dir.create(Stage)
  on.exit(unlink(Stage, recursive = TRUE), add = TRUE)
  Meta <- sprintf(
    "#,,,,,\"generated_by='OpenQuake engine 3.25.0', lon=-70.5, lat=-30.5, vs30=%s, iml_disagg={%s}\"",
    format(vs30Meta, scientific = FALSE, trim = TRUE),
    paste(sprintf("'%s': %s", names(targetIML), format(targetIML, scientific = FALSE, trim = TRUE)),
          collapse = ", ")
  )
  for (FILE in memberNames) writeLines(c(Meta, header, rows), file.path(Stage, FILE), useBytes = TRUE)
  FILES <- memberNames
  if (includeMetadata) {
    writeLines(c("source_id,name", "001,Example"), file.path(Stage, "source_metadata.csv"), useBytes = TRUE)
    FILES <- c(FILES, "source_metadata.csv")
  }
  Previous <- setwd(Stage)
  on.exit(setwd(Previous), add = TRUE)
  utils::zip(zipfile = Archive, files = FILES, flags = "-q")
  Archive
}

SRMW.rows <- c(
  "Z_SRC,6.5,15,0.5,SA(1.0),0.03",
  "001,6.0,10,-1,PGA,0.01",
  "001,6.0,10,1,PGA,0.02",
  "Z_SRC,6.5,15,-0.5,SA(1.0),0.04"
)
