# Important output columns

## 01_pair_prioritization/all_pairs_annotated.tsv

- `lineage_specific_marker`: pair meets Fisher/FDR, lift, Jaccard and support thresholds but lacks multi-ST CMH support.
- `independent_candidate_min20` / `independent_candidate_min50`: pair meets CMH-controlled criteria with support >=20 or >=50.
- `priority_class`: final class label.
- `lineage_marker_score`: ranking aid for clonal markers.
- `independent_candidate_score`: ranking aid for ST-controlled candidates.

## 02_within_ST_residuals/within_ST_expected_residuals.tsv

- `observed_both`: observed number of genomes with both alleles.
- `expected_both_given_ST`: expected co-occurrence after preserving ST-specific allele frequencies.
- `residual_observed_minus_expected`: observed minus expected.
- `observed_expected_ratio`: observed / expected.
- `within_ST_z`: standardized positive residual.
- `n_ST_with_both_alleles_present`: number of STs where both alleles occur individually.
- `n_ST_with_pair_observed`: number of STs where the pair is actually observed.

## 03_ST_stratified_pair_diagnostics/pair_ST_diagnostics.tsv

- `both_a`: number of genomes in that ST carrying the pair.
- `pair_prevalence_in_ST`: pair frequency inside that ST.
- `pair_fraction_of_global_pair_count`: fraction of all pair observations contributed by that ST.
- `FhuE_given_ABUW_in_ST`: among genomes with the ABUW0143 allele in that ST, fraction also carrying the FhuE allele.
- `ABUW_given_FhuE_in_ST`: among genomes with the FhuE allele in that ST, fraction also carrying the ABUW0143 allele.

## 03_ST_stratified_pair_diagnostics/leave_one_ST_out_CMH.tsv

- `left_out_ST`: ST removed before recomputing CMH.
- `cmh_common_oddsratio`: CMH pooled odds ratio after removing that ST.
- `cmh_pvalue`: CMH p-value after removing that ST.

## 04_other_dominated_ST_breakdown/all_other_dominated_STs_summary.tsv

- `other_fraction_in_global_topN_plot`: fraction of that ST collapsed into `Other` under the global top-N plotting logic.
- `dominant_actual_category_within_ST`: real dominant category inside that ST.
- `needs_individual_breakdown`: ST selected for an individual plot.
