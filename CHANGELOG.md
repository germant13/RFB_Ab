# Changelog

## 1.0.0 — 2026-07-30

- Merged the four previously separate analysis packages into one repository.
- Consolidated all Python-only statistics, plotting, metadata, and lightweight closure steps in one analysis environment.
- Kept phylogenomics and synteny in separate environments to isolate external-tool constraints.
- Corrected the Gubbins Python compatibility pin and replaced the unrelated `clinker` Conda package with `clinker-py`.
- Added stable empty-result schemas for CMH and residual-association outputs.
- Added guards for small or sparse datasets in interpretation-focused plotting.
- Updated the Snippy/Gubbins hand-off to use a cleaned full alignment for recombination analysis.
- Added reproducible workflow launchers, installation checks, smoke tests, example data, and bilingual documentation.
