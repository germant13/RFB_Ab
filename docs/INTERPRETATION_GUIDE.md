# Interpretation guide for the closure analyses

## 1. Balanced-by-ST reanalysis

Goal: reduce the disproportionate influence of ST2 and other over-represented STs.

Key outputs:

```text
01_balanced_ST_reanalysis/balanced_global_metrics_summary.tsv
01_balanced_ST_reanalysis/balanced_pair_stability_summary.tsv
01_balanced_ST_reanalysis/balanced_sampling_diagnostics.tsv
```

Interpretation:

- If ST-vs-allele and ABUW0143-vs-FhuE association metrics remain high after capping each ST, the signal is not solely an artifact of ST2 dominance.
- If metrics drop strongly as cap_per_ST decreases, the global signal is strongly driven by over-represented lineages.
- Prioritized pairs that remain supported across balanced iterations are more robust than pairs supported only in the unbalanced collection.

Recommended statement:

> To evaluate whether the association signal was driven by the over-representation of ST2, we repeated the categorical association analysis after iterative downsampling with a fixed maximum number of genomes per ST. Pairs and global metrics that remained stable under ST balancing were considered robust to sampling imbalance.

## 2. Core-genome tree with allele mapping

Goal: visually and quantitatively assess whether alleles/pairs follow the core-genome population structure.

Key outputs:

```text
04_core_tree/core/core_iqtree.treefile
03_tree_annotations/itol_colorstrip_ST.txt
03_tree_annotations/itol_colorstrip_ABUW0143_allele.txt
03_tree_annotations/itol_colorstrip_FhuE_allele.txt
03_tree_annotations/itol_colorstrip_ABUW0143_FhuE_profile.txt
```

Interpretation:

- Alleles/pairs restricted to a single clade are strong lineage markers.
- Alleles/pairs appearing in different parts of the core tree may indicate convergent acquisition, recombination, annotation ambiguity, or broader ancestral distribution.
- Candidate CMH-positive pairs should be checked visually on the core tree: if they appear across multiple ST clades, they are stronger candidates for association not fully explained by ST.

Recommended figure:

- Core-genome tree with four metadata rings: ST, ABUW0143 allele, FhuE allele, ABUW0143-FhuE pair/profile.

## 3. Recombination/incongruence

Goal: determine whether gene-specific evolutionary history differs from the core-genome history.

Key outputs:

```text
05_gubbins/gubbins.*
09_gene_recombination/*/*.PhiPack.txt
08_tree_incongruence/gene_tree_vs_core_RF_distances.tsv
```

Interpretation:

- Gubbins detects recombinant regions across the core alignment; a large recombination burden suggests strong horizontal exchange in the analyzed subset.
- PHI test on ABUW0143/FhuE CDS can indicate recombination signal within those genes, but it requires nucleotide CDS alignments.
- High RF distance between protein trees and core tree suggests topological incongruence. This can be caused by recombination, HGT, gene conversion, convergent evolution, alignment error, paralogy, or poor phylogenetic signal.

Recommended caution:

> Gene-tree incongruence alone should not be interpreted as proof of recombination. It is evidence of discordance that should be interpreted together with recombination tests, synteny, duplication/paralogy checks, and tree support.

## 4. Protein tree comparison with ST structure

Goal: test whether ABUW0143 and FhuE protein trees recapitulate ST-defined population structure.

Key outputs:

```text
08_tree_incongruence/gene_tree_ST_monophyly_purity.tsv
08_tree_incongruence/gene_tree_ST_monophyly_summary.tsv
```

Interpretation:

- High ST purity/monophyly in the FhuE protein tree supports the earlier observation that FhuE is strongly lineage-structured.
- Lower ST purity in ABUW0143 supports greater diversification/recombination/allelic turnover within lineages.
- A CMH-positive pair that is distributed across multiple STs but occupies related branches in the gene tree may indicate a gene-level evolutionary relationship that is not captured by MLST alone.

## 5. Synteny/neighborhood analysis

Goal: determine whether prioritized pairs are associated with conserved genomic contexts.

Key outputs:

```text
12_neighborhoods/neighborhood_gene_order_with_metadata.tsv
12_neighborhoods/summary/neighborhood_product_presence_matrix.tsv
12_neighborhoods/summary/neighborhood_position_product_conservation.tsv
13_clinker/ABUW0143/ABUW0143_clinker.html
13_clinker/FhuE/FhuE_clinker.html
```

Interpretation:

- Conserved neighborhoods among carriers across different STs support shared ancestry or conserved locus organization.
- Different neighborhoods around the same allele/pair may indicate recombination, mobile genetic elements, locus replacement, or assembly/annotation issues.
- If carriers and within-ST non-carriers differ in neighborhood composition, this may suggest local genomic context contributes to the allele-pair association.

## Suggested final discussion structure

1. Start with the global observation: ABUW0143 and FhuE variants are strongly structured by ST.
2. State that ST2 dominance was controlled by balanced-by-ST downsampling.
3. Separate lineage markers from residual candidates:
   - Lineage markers: Fisher/FDR + lift + Jaccard, but absent/weak CMH across STs.
   - Residual candidates: CMH q <= 0.05, support >= 20/50, CMH strata >= 3, CMH OR > 1.
4. Use the core tree to determine whether candidates are restricted to one clade or appear across multiple backgrounds.
5. Use protein trees and RF/ST purity to assess whether ABUW0143/FhuE histories follow the core tree.
6. Use synteny to determine whether local genome context supports conserved or variable gene neighborhoods.

## Minimal closure criteria

A pair can be discussed as a robust lineage marker if:

```text
Fisher/FDR significant
lift high
Jaccard high
restricted to one/few STs or one core-genome clade
CMH absent or low ST breadth
```

A pair can be discussed as a residual candidate beyond ST if:

```text
CMH q <= 0.05
support >= 20 or >= 50 genomes
CMH informative strata >= 3
CMH OR > 1
stable under balanced-by-ST reanalysis
visible across multiple ST/core-tree backgrounds
no obvious paralogy/duplication artifact
sensible local synteny or conserved neighborhood pattern
```
