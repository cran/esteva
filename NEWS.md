# esteva 0.6.0

Esteva continues the hazard library and command-line interface under the package
and command name `esteva`.

Projects use the contract name `esteva.json` and the `data/esteva/` directory
convention. Explicit relative paths still resolve against the project root.

Module environment variables use the `ESTEVA_` prefix. The module-specific
conditions are `estevaUsage` and `estevaPartialPublication`.

New table metadata records the package version under `esteva` in `oqt`.
Existing tables retain their original provenance. OpenQuake `OQT_*` marks and
the `oqt` attribute keep their names.
