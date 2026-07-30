# Recommended figures and tables after running closure analyses

## Main figures

1. **Balanced-by-ST metric stability plot**
   - File: `99_plots/balanced_AMI_mean.png` or `balanced_cramers_v_mean.png`
   - Message: association remains or weakens after reducing ST2 dominance.

2. **Core-genome tree with metadata rings**
   - Files: `core_iqtree.treefile` plus iTOL colorstrips.
   - Message: allele/pair distribution relative to population structure.

3. **Protein tree incongruence plot**
   - File: `99_plots/gene_tree_vs_core_normalized_RF.png`
   - Message: ABUW0143/FhuE gene histories vs core-genome history.

4. **ST purity/monophyly plot**
   - File: `99_plots/gene_tree_ST_purity_summary.png`
   - Message: whether protein trees recapitulate ST structure.

5. **Synteny clinker figure**
   - File: `13_clinker/ABUW0143/ABUW0143_clinker.html` and `13_clinker/FhuE/FhuE_clinker.html`
   - Message: neighborhood conservation or variability around target genes.

## Main tables

1. `balanced_global_metrics_summary.tsv`
2. `balanced_pair_stability_summary.tsv`
3. `selected_metadata_with_paths.tsv`
4. `gene_tree_vs_core_RF_distances.tsv`
5. `gene_tree_ST_monophyly_summary.tsv`
6. `neighborhood_position_product_conservation.tsv`
7. `neighborhood_products_by_pair_and_role.tsv`

## Supplementary tables

1. Full selected genome list.
2. Missing genome paths.
3. Snippy/Gubbins log summary.
4. PHI test outputs for CDS-level recombination.
5. Full gene order around ABUW0143/FhuE.
