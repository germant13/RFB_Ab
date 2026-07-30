# Source-package integration map

| Original archive | Integrated destination | Main role |
|---|---|---|
| `allele_ST_association_pipeline_v3.zip` | `scripts/association/`, `config/association.yaml` | Parsing, master table, QC, global and pairwise association, permutations, baseline plots |
| `rif_extended_association_package.zip` | `scripts/extended/`, `config/extended.yaml` | Pair prioritization, within-ST residuals, ST-stratified diagnostics, `Other` decomposition |
| `rif_improved_plots_scripts.zip` | `scripts/plots/` | Interpretation-focused figures and summary tables |
| `rif_closure_analyses_package(1).zip` | `scripts/closure/`, `config/closure.yaml` | ST-balanced analyses, phylogenomics, recombination, protein trees, and synteny |

The original analytical intent and output hierarchy were retained. Paths, environment definitions, shell launchers, and edge-case handling were standardized for a single GitHub repository.
