# Helpers of the source-model and GMPE tests (family F2).

# TRUE when this machine has an interpreter with OpenQuake hazardlib;
# ESTEVA_PYTHON keeps its value.
hasHazardlib <- function() {
  !inherits(try(esteva:::.resolveHazardlibPython(), silent = TRUE), "try-error")
}

# A two-source model whose tree carries an Mmax branch set without
# applyToSources and an a/b branch set of its own for source A (BUG-AUDIT-10).
writeUncertaintyTree <- function(root) {
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  Point <- function(id, lon) c(
    sprintf('      <pointSource id="%s" name="%s">', id, id),
    sprintf('        <pointGeometry><gml:Point><gml:pos>%s 0.0</gml:pos></gml:Point>', lon),
    '          <upperSeismoDepth>0.0</upperSeismoDepth><lowerSeismoDepth>20.0</lowerSeismoDepth></pointGeometry>',
    '        <magScaleRel>WC1994</magScaleRel><ruptAspectRatio>1.0</ruptAspectRatio>',
    '        <truncGutenbergRichterMFD aValue="3.0" bValue="1.0" minMag="5.0" maxMag="7.0"/>',
    '        <nodalPlaneDist><nodalPlane probability="1.0" strike="0.0" dip="90.0" rake="0.0"/></nodalPlaneDist>',
    '        <hypoDepthDist><hypoDepth probability="1.0" depth="10.0"/></hypoDepthDist>',
    '      </pointSource>')
  writeLines(c(
    '<?xml version="1.0" encoding="utf-8"?>',
    '<nrml xmlns:gml="http://www.opengis.net/gml" xmlns="http://openquake.org/xmlns/nrml/0.5">',
    '  <sourceModel name="uncertainties">',
    '    <sourceGroup tectonicRegion="Active Shallow Crust" name="g1">',
    Point("A", "0.0"), Point("B", "1.0"),
    '    </sourceGroup>', '  </sourceModel>', '</nrml>'), file.path(root, "sources.xml"))
  Branch <- function(id, model, weight) sprintf(
    '      <logicTreeBranch branchID="%s"><uncertaintyModel>%s</uncertaintyModel><uncertaintyWeight>%s</uncertaintyWeight></logicTreeBranch>',
    id, model, weight)
  writeLines(c(
    '<?xml version="1.0" encoding="utf-8"?>',
    '<nrml xmlns="http://openquake.org/xmlns/nrml/0.5">',
    '  <logicTree logicTreeID="lt1">',
    '    <logicTreeBranchSet uncertaintyType="sourceModel" branchSetID="bs1">',
    Branch("b1", "sources.xml", "1.0"),
    '    </logicTreeBranchSet>',
    '    <logicTreeBranchSet uncertaintyType="maxMagGRRelative" branchSetID="bs2">',
    Branch("m1", "-0.2", "0.5"), Branch("m2", "0.2", "0.5"),
    '    </logicTreeBranchSet>',
    '    <logicTreeBranchSet uncertaintyType="abGRAbsolute" branchSetID="bs3" applyToSources="A">',
    Branch("a1", "3.1 1.0", "0.6"), Branch("a2", "2.9 0.9", "0.4"),
    '    </logicTreeBranchSet>',
    '  </logicTree>', '</nrml>'), file.path(root, "ssmLT.xml"))
  root
}
