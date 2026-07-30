# Validation report

## Automated validation included

Run:

```bash
bash tests/smoke_test.sh
```

The smoke test performs:

1. Python syntax compilation for every script.
2. Bash syntax validation for every shell workflow.
3. End-to-end association analysis on the bundled example inputs.
4. Extended association modules.
5. Interpretation-focused plots in PNG format.
6. Lightweight closure analyses using example genome paths.
7. Presence checks for key output tables.

## Scope of validation performed during integration

Status on 2026-07-30: **PASS** for the lightweight smoke test.

- The Python-only analysis layer was executed end to end with the example dataset.
- Sparse/empty CMH outputs and small heatmaps were explicitly tested and corrected.
- All Python scripts passed byte-code compilation.
- All shell scripts passed `bash -n` syntax validation.
- All YAML files were parsed successfully.
- The environment split and version pins were reviewed against the current package recipes.
- A complete Conda/Mamba dependency solve was not executed in the integration container because no Conda-compatible solver was installed.

## Not runtime-tested in the integration container

The following heavy workflows require external Conda/Bioconda executables and real genome/protein inputs, so they are not run by the lightweight smoke test:

- Snippy/Snippy-core core-genome calling.
- Gubbins recombination filtering.
- MAFFT/trimAl/IQ-TREE protein or CDS trees.
- PHIPack tests.
- Prokka annotation, neighborhood extraction, and Clinker visualization.

Before a production run, create the corresponding environment and execute:

```bash
bash workflow/check_installation.sh phylogenomics
bash workflow/check_installation.sh synteny
```
