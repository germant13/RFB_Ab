# ABUW0143–FhuE ST–allele association pipeline

Integrated and reproducible workflow for the analyses used in the manuscript: association between *Acinetobacter baumannii* sequence types (STs), ABUW0143 alleles, FhuE alleles, and combined ABUW0143–FhuE profiles.

The repository merges four formerly separate packages and provides one configuration scheme, three compatible Conda environments, stepwise launchers, interpretation-oriented outputs, closure analyses, and a smoke test.

## Analyses included

1. Parse CD-HIT `.clstr` files and MLST output.
2. Build the genome–ST–allele master table and QC summaries.
3. Test global ST–allele and ABUW0143–FhuE associations.
4. Test specific ABUW0143/FhuE allele-pair co-occurrence, including Fisher, FDR, lift, Jaccard, and CMH statistics controlled by ST.
5. Perform global and ST-stratified permutation tests.
6. Prioritize lineage-specific markers versus candidate associations that persist after controlling for ST.
7. Quantify observed-versus-expected within-ST co-occurrence, ST breadth, and leave-one-ST-out robustness.
8. Produce manuscript-oriented figures and interpretation tables.
9. Run balanced-by-ST sensitivity analysis.
10. Select genomes and support core-genome phylogeny, recombination, protein/CDS trees, and synteny analyses.

## Repository layout

```text
config/                         YAML configurations
envs/                           three Conda environments
example_data/                   small inputs for smoke testing
scripts/association/            main association workflow
scripts/extended/               prioritization and ST-controlled extensions
scripts/plots/                  interpretation-focused figures
scripts/closure/                balanced, phylogenomic, tree and synteny modules
workflow/                       stage launchers
tests/smoke_test.sh             lightweight end-to-end validation
docs/                           column, interpretation and compatibility guides
results/                        generated main outputs
extended_association_results/   generated extended outputs
improved_plots/                 generated interpretation figures
closure_results/                generated closure-analysis outputs
```

## 1. System requirements

- Linux or Linux HPC is recommended.
- Conda, Mamba, or Micromamba.
- Sufficient memory and storage for the number of genomes. Core-genome and Prokka stages are the heaviest.
- Input genome identifiers must be consistent across MLST, `.clstr`, multifasta headers, and genome filenames.

## 2. Environments

Do **not** merge the three environments. Their separation is intentional.

### 2.1 Analysis environment

Used for the complete statistical workflow, all plots, balanced-ST analysis, subset selection, metadata, and summary modules.

```bash
conda config --set channel_priority strict
mamba env create -f envs/environment_analysis.yml
conda activate rif_assoc_analysis
bash workflow/check_installation.sh analysis
```

### 2.2 Phylogenomics environment

Used for Snippy, Gubbins, MAFFT, trimAl, IQ-TREE, SNP-sites, and PHIPack.

```bash
mamba env create -f envs/environment_phylogenomics.yml
conda activate rif_phylogenomics
bash workflow/check_installation.sh phylogenomics
```

### 2.3 Synteny environment

Used for Prokka, BLAST+, neighborhood extraction, and Clinker. The correct Conda dependency is `clinker-py`; its command-line executable is `clinker`.

```bash
mamba env create -f envs/environment_synteny.yml
conda activate rif_synteny
bash workflow/check_installation.sh synteny
```

See `docs/ENVIRONMENT_COMPATIBILITY.md` for the compatibility decisions.

## 3. Required inputs

### Main association analysis

- ABUW0143 CD-HIT cluster file, e.g. `ABUW0143.clstr`.
- FhuE CD-HIT cluster file, e.g. `FhuE.clstr`.
- MLST tab-separated output. The default parser expects no header, with genome path in column 1, scheme in column 2, and ST in column 3.

Default `.clstr` sequence headers are expected to start with a genome identifier before the first `|`:

```text
GCA_000018445.1_ASM1844v1_genomic|CP000863|h1
```

The corresponding genome ID is:

```text
GCA_000018445.1_ASM1844v1_genomic
```

### Closure analyses

For the lightweight closure stages, provide genome assemblies whose basenames match `genome_id`. For all heavy stages also provide:

- one reference genome for Snippy;
- ABUW0143 and FhuE protein multifastas;
- optional CDS multifastas for PHIPack;
- representative ABUW0143 and FhuE query proteins for neighborhood detection.

Recommended project data layout:

```text
data/
├── genomes/*.fna
├── reference/reference.fna
├── sequences/ABUW0143_all_proteins.faa
├── sequences/FhuE_all_proteins.faa
├── sequences/ABUW0143_cds.fna        # optional
├── sequences/FhuE_cds.fna            # optional
└── queries/
    ├── ABUW0143_query.faa
    └── FhuE_query.faa
```

Large biological inputs are ignored by Git by default.

## 4. Configure the workflow

### 4.1 Main association

Edit `config/association.yaml`:

```yaml
inputs:
  abuw0143_clstr: data/ABUW0143.clstr
  fhue_clstr: data/FhuE.clstr
  mlst_table: data/mlst.tab
```

The default regular expression is appropriate when the genome ID is before the first `|`:

```yaml
cdhit_parsing:
  abuw0143_genome_regex: "^(?P<genome>[^|\\s]+)"
  fhue_genome_regex: "^(?P<genome>[^|\\s]+)"
  allele_mode: "cluster_name"
```

For the manuscript-scale run, set an adequate permutation count:

```yaml
analysis:
  n_permutations: 9999
  random_seed: 123
```

### 4.2 Extended prioritization

Edit thresholds in `config/extended.yaml` only when the manuscript analysis plan requires a change. Defaults reproduce the developed prioritization logic.

### 4.3 Closure analyses

Edit every real-data path in `config/closure.yaml`. In particular:

```yaml
inputs:
  genomes_dir: data/genomes
  reference_genome: data/reference/reference.fna
  ABUW0143_protein_fasta: data/sequences/ABUW0143_all_proteins.faa
  FhuE_protein_fasta: data/sequences/FhuE_all_proteins.faa
  ABUW0143_query_protein: data/queries/ABUW0143_query.faa
  FhuE_query_protein: data/queries/FhuE_query.faa
```

Paths in the YAML files are interpreted relative to the repository root when launchers are run from this repository.

## 5. Run the statistical and lightweight analyses

Activate the analysis environment:

```bash
conda activate rif_assoc_analysis
```

### Stage 1 — main association

```bash
bash workflow/run_01_association.sh config/association.yaml
```

Override the number of permutations from the command line:

```bash
bash workflow/run_01_association.sh config/association.yaml 9999
```

Main outputs:

```text
results/02_master_table/master_ST_ABUW0143_FhuE.tsv
results/03_QC/
results/04_global_association/global_association_summary.tsv
results/05_pairwise_ABUW0143_FhuE/pairwise_ABUW0143_FhuE_associations.tsv
results/06_permutation_tests/
results/07_figures/
```

Check `results/03_QC/genomes_with_missing_data.tsv` before interpreting associations.

### Stage 2 — extended association and prioritization

```bash
bash workflow/run_02_extended.sh \
  results \
  extended_association_results \
  config/extended.yaml
```

Key outputs:

```text
extended_association_results/01_pair_prioritization/all_pairs_annotated.tsv
extended_association_results/01_pair_prioritization/lineage_specific_markers.tsv
extended_association_results/01_pair_prioritization/independent_candidates_min20.tsv
extended_association_results/01_pair_prioritization/independent_candidates_min50.tsv
extended_association_results/02_within_ST_residuals/within_ST_expected_residuals.tsv
extended_association_results/03_ST_stratified_pair_diagnostics/leave_one_ST_out_CMH.tsv
```

Default biological interpretation:

- **Lineage-specific marker:** significant Fisher/FDR enrichment, adequate support, high lift/Jaccard, but CMH absent or supported by too few informative STs. Interpret primarily as a clonal/lineage signal.
- **ST-independent candidate:** significant CMH after controlling for ST, support ≥20 or ≥50, at least three informative STs, and common odds ratio >1. Treat as a prioritized hypothesis, not proof of direct mechanistic coupling.

### Stage 3 — improved plots

```bash
bash workflow/run_03_improved_plots.sh results improved_plots
```

PNG-only run:

```bash
FORMATS=png bash workflow/run_03_improved_plots.sh results improved_plots
```

### Stage 4 — lightweight closure analysis

```bash
bash workflow/run_04_lightweight_closure.sh \
  config/closure.yaml \
  closure_results
```

This performs balanced-by-ST reanalysis, selects a phylogenomic subset, creates tree annotations, selects synteny genomes, and makes currently available closure plots.

### Run all four lightweight stages

```bash
bash workflow/run_all_lightweight.sh \
  config/association.yaml \
  config/extended.yaml \
  config/closure.yaml \
  9999
```

## 6. Run phylogenomics and recombination

Activate the phylogenomics environment:

```bash
conda activate rif_phylogenomics
```

The lightweight closure stage must already have generated `closure_results/02_phylogenomic_subset/genome_paths.tsv`. Then run:

```bash
bash workflow/run_phylogenomics_after_subset.sh \
  config/closure.yaml \
  closure_results
```

The launcher:

1. runs Snippy for each selected assembly;
2. constructs the core alignment with Snippy-core;
3. cleans the full alignment with `snippy-clean_full_aln`;
4. provides `core.clean.full.aln` to Gubbins;
5. provides `core.clean.aln` to IQ-TREE.

For a manual/resumable run, call the scripts in `scripts/closure/03_*` and `05_*` directly.

## 7. Run ABUW0143 and FhuE protein trees

With `inputs.ABUW0143_protein_fasta` and `inputs.FhuE_protein_fasta` defined:

```bash
conda activate rif_phylogenomics
bash workflow/run_gene_trees_after_subset.sh \
  config/closure.yaml \
  closure_results
```

Compare gene trees with the core tree:

```bash
python scripts/closure/08_compare_trees_and_ST.py \
  --metadata closure_results/02_phylogenomic_subset/selected_metadata_with_paths.tsv \
  --core-tree closure_results/04_core_tree/core/core_iqtree.treefile \
  --gene-trees \
    closure_results/07_protein_trees/ABUW0143/ABUW0143_iqtree.treefile \
    closure_results/07_protein_trees/FhuE/FhuE_iqtree.treefile \
  --outdir closure_results/08_tree_incongruence \
  --min-ST-size 5
```

Optional CDS recombination testing uses `scripts/closure/09_gene_recombination_phipack.sh`; supply nucleotide CDS, not proteins.

## 8. Run synteny and genomic-neighborhood analysis

The lightweight closure stage must already have produced `closure_results/10_synteny_selection/synteny_selection_with_paths.tsv`.

```bash
conda activate rif_synteny
bash workflow/run_synteny_after_selection.sh \
  config/closure.yaml \
  closure_results
```

The launcher annotates selected genomes with Prokka, finds ABUW0143/FhuE homologues by BLASTP, extracts flanking genes, runs Clinker, and summarizes neighborhood conservation.

## 9. Test the repository

The bundled example is intentionally small and validates code integration, not biological inference. Activate the analysis environment and run:

```bash
bash tests/smoke_test.sh
```

This test compiles Python files, validates shell syntax, and executes all Python-only modules end to end. It does not run Snippy, Gubbins, Prokka, IQ-TREE, or Clinker. See `docs/VALIDATION_REPORT.md`.

## 10. Reproducibility recommendations

- Commit the three YAML environment files and all edited configurations.
- Record the Git commit used for each manuscript result.
- Export exact resolved environments after the final run:

```bash
conda env export --no-builds -n rif_assoc_analysis > envs/resolved_analysis.yml
conda env export --no-builds -n rif_phylogenomics > envs/resolved_phylogenomics.yml
conda env export --no-builds -n rif_synteny > envs/resolved_synteny.yml
```

- Preserve command logs and random seeds.
- Do not change thresholds after inspecting candidate rankings without documenting the change.
- For large datasets, run Snippy and Prokka on a scheduler and preserve one output directory per genome. Both supplied shell scripts are resumable.

## 11. Interpretation and output documentation

- `docs/OUTPUT_COLUMNS.md` — statistical output columns.
- `docs/INTERPRETATION_GUIDE.md` — interpretation of main metrics.
- `docs/DISCUSSION_GUIDE.md` — discussion framework.
- `docs/RECOMMENDED_FIGURES_AND_TABLES.md` — manuscript-oriented selection.
- `docs/IMPROVED_PLOTS_INTERPRETATION_NOTES.md` — plot-specific notes.
- `docs/ENVIRONMENT_COMPATIBILITY.md` — environment decisions and corrections.
- `docs/VALIDATION_REPORT.md` — validation scope.
- `docs/ORIGINAL_ARCHIVE_CHECKSUMS.txt` — provenance checksums for the four merged ZIP archives.

## 12. GitHub initialization

After copying the repository to your computer:

```bash
git init
git add .
git commit -m "Initial integrated ST-allele association pipeline"
git branch -M main
git remote add origin <YOUR_GITHUB_REPOSITORY_URL>
git push -u origin main
```

Review `CITATION.cff` before release and add all software/manuscript contributors required by your authorship policy. No software license is asserted in this package; add an explicit license before making reuse terms public.
