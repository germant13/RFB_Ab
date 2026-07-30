# Environment compatibility assessment

## Decision

The four source packages are integrated into **three Conda environments**:

| Environment | Purpose | Why it is separate |
|---|---|---|
| `rif_assoc_analysis` | Association, permutations, extended statistics, all plotting, balanced-ST reanalysis, selection/metadata, tree comparison, synteny summaries | These modules share a compatible Python scientific stack. |
| `rif_phylogenomics` | Snippy, Snippy-core, Gubbins, MAFFT, trimAl, IQ-TREE, SNP-sites, PHIPack | Gubbins 3.4.3 constrains Python to 3.10 and NumPy 1.23; isolating this stack prevents downgrading the analysis environment. |
| `rif_synteny` | Prokka, BLAST+, BEDTools, SeqKit, and the gene-cluster visualization program Clinker | Prokka brings Perl/BioPerl dependencies, while the correct Clinker Conda package is `clinker-py`; isolation makes resolution and HPC deployment safer. |

## Corrections incorporated

1. The former phylogenomics environment requested Python 3.11 together with Gubbins. It now uses Python 3.10 and compatible NumPy/Pandas pins.
2. The former synteny environment requested `clinker`, which resolves to an unrelated Python-2.7 fusion-analysis package on Bioconda. It now requests `clinker-py=0.0.32`, whose executable is still named `clinker`.
3. The Snippy workflow now runs `snippy-clean_full_aln` and provides:
   - `core.clean.full.aln` to Gubbins;
   - `core.clean.aln` to IQ-TREE.
4. The analysis environment absorbs the previous base, extended, improved-plot, and lightweight closure environments.

## Recommended solver

Use **Mamba** or **Micromamba** for environment creation. Create each environment independently; do not install all three YAML files into one environment.

## Platform

The workflow is designed for Linux or a Linux HPC system. On Windows, use WSL2 or a Linux server for Bioconda tools. macOS may run the Python-only modules, but availability of all heavy Bioconda packages depends on architecture and channel builds.
