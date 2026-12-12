# esteva

<!-- badges: start -->
[![Downloads](https://cranlogs.r-pkg.org/badges/grand-total/esteva)](https://cran.r-project.org/package=esteva)
[![Monthly downloads](https://cranlogs.r-pkg.org/badges/esteva)](https://cran.r-project.org/package=esteva)
<!-- badges: end -->

The `esteva` library processes seismic hazard curves, uniform-hazard spectra and
scenario ground-motion distributions. It provides analytic lognormal mixture
summaries, hazard-product composition, the packages and server operations of
engine calculations, and the processing steps of a project with the listing
and query of its product tables. Site response uses the `newmark` package.

| Family | Articles |
| --- | --- |
| `openquake` | [Site specification](https://kanameishi.github.io/esteva/articles/site-spec.html); [Calculation specification](https://kanameishi.github.io/esteva/articles/calculation-spec.html); [Packaging, package signature and server authority](https://kanameishi.github.io/esteva/articles/esteva-impl-packaging.html); [Magnitude-distance disaggregation with all exported members](https://kanameishi.github.io/esteva/articles/esteva-impl-disaggregation.html) |
| `sources` | [Source-model index and ground-motion model grid](https://kanameishi.github.io/esteva/articles/esteva-sources.html); [Implementation of the source index and the GMPE grid](https://kanameishi.github.io/esteva/articles/esteva-impl-sources.html) |
| `spectra` | [Annual rate, probability of exceedance and return period](https://kanameishi.github.io/esteva/articles/esteva-rates.html); [Hazard curves, logic-tree statistics and uniform hazard](https://kanameishi.github.io/esteva/articles/esteva-curves.html); [Lognormal surrogate of the spectral ordinate anchored on the mean](https://kanameishi.github.io/esteva/articles/esteva-spectrum.html); [Lognormal surrogate per period anchored on the mean](https://kanameishi.github.io/esteva/articles/esteva-impl-spectrum.html); [Disaggregation by magnitude and distance](https://kanameishi.github.io/esteva/articles/esteva-disaggregation.html); [AEP and UHS composition: direct branch, site response and design mixture](https://kanameishi.github.io/esteva/articles/esteva-composition.html); [Source-resolved products: annual rates by source and remeshing of the disaggregation](https://kanameishi.github.io/esteva/articles/esteva-source-products.html); [Implementation of the hazard products](https://kanameishi.github.io/esteva/articles/esteva-impl-products.html) |
| `scenario` | [Scenario mixtures and the MCE envelope](https://kanameishi.github.io/esteva/articles/esteva-scenario.html); [Implementation of scenario mixtures and the MCE envelope](https://kanameishi.github.io/esteva/articles/esteva-impl-scenario.html) |
| `design` | [Risk-targeted ground motion](https://kanameishi.github.io/esteva/articles/esteva-rtgm.html); [Annual collapse rate and risk-targeted ordinate](https://kanameishi.github.io/esteva/articles/esteva-impl-rtgm.html); [Design acceleration parameters](https://kanameishi.github.io/esteva/articles/esteva-design.html); [Design parameters of Section 21.4 from an MCER spectrum](https://kanameishi.github.io/esteva/articles/esteva-impl-design.html); [MCER spectrum composition](https://kanameishi.github.io/esteva/articles/esteva-mcer.html); [Design-criterion spectra for dams](https://kanameishi.github.io/esteva/articles/esteva-deq.html); [Implementation of the MCER composition and of the design-criterion spectra for dams](https://kanameishi.github.io/esteva/articles/esteva-impl-mcer.html) |
| `project` | [Hazard products from explicit inputs](https://kanameishi.github.io/esteva/articles/esteva.html); [Command-line interface](https://kanameishi.github.io/esteva/articles/cli.html); [The process layer: contract, steps and publication](https://kanameishi.github.io/esteva/articles/esteva-impl-process.html); [Listing and querying products](https://kanameishi.github.io/esteva/articles/esteva-impl-query.html) |

The library and the `esteva` command-line interface are installed together from
the repository root with `sudo bash install/install.sh`; `install/USAGE.md`
documents the installer.

Books: [Mathematical Basis](https://kanameishi.github.io/esteva/books/model-en/index.html)
and [Numerical Implementation](https://kanameishi.github.io/esteva/books/implementation-en/index.html).

[Reference](https://kanameishi.github.io/esteva/reference/index.html)
