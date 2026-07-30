# Interpretation notes for the current rifabutin allele-ST results

## Dataset structure

- Total genomes integrated: 49,834.
- Complete ST + ABUW0143 + FhuE records: 44,042.
- Missingness: ST 3.20%, ABUW0143 6.92%, FhuE 2.45%, combined profile 8.88%.
- The dataset is highly unbalanced: ST2 represents ~63% of the collection, ABUW0143_C45 ~51%, FhuE_C2 ~65%, and ABUW0143_C45|FhuE_C2 ~50%.

## Main association results

| Comparison | Cramer's V | AMI | ARI | Interpretation |
|---|---:|---:|---:|---|
| ST vs ABUW0143 | 0.737 | 0.730 | 0.664 | Strong lineage-associated structure. |
| ST vs FhuE | 0.772 | 0.839 | 0.887 | Stronger and cleaner ST association than ABUW0143. |
| ST vs ABUW0143-FhuE profile | 0.826 | 0.760 | 0.674 | Highest Cramer's V, but not higher AMI/ARI than FhuE alone. Adds resolution, but also many categories. |
| ABUW0143 vs FhuE | 0.712 | 0.745 | 0.694 | Strong global allele-allele co-occurrence. |

## Key interpretation

The allele distributions are not random. Both ABUW0143 and FhuE are strongly structured by ST. FhuE is more tightly associated with ST than ABUW0143, especially based on AMI, ARI, purity and lower entropy within ST.

The ABUW0143-FhuE co-occurrence is also strong globally. However, the ST-stratified permutation results show that most of this association is explained by clonal population structure. The residual association after controlling by ST is statistically significant but small in magnitude:

- Cramer's V: observed 0.697 vs ST-stratified null mean 0.670.
- AMI: observed 0.739 vs ST-stratified null mean 0.724.
- ARI: observed 0.688 vs ST-stratified null mean 0.672.

This suggests that ABUW0143-FhuE association is largely lineage-driven, with a smaller residual signal that should be inspected at the pair and within-ST level.

## Recommended pairwise filtering logic

Classify pairwise ABUW0143-FhuE pairs into two groups:

1. **Lineage markers**: significant global Fisher/FDR, high lift/Jaccard, but CMH not available or only 1-2 ST strata. These are useful as clonal markers but should not be interpreted as ST-independent associations.
2. **ST-controlled candidates**: CMH q <= 0.05, support >= 20 or >= 50, and cmh_n_strata >= 3. These are the best candidates for residual association beyond ST.

The strongest high-support ST-controlled positive candidates include:

- ABUW0143_C45 | FhuE_C2: very high support, CMH OR > 1, q significant.
- ABUW0143_C48 | FhuE_C7: lower support but recurrent across more ST strata and CMH-supported.

Pairs with high global lift but CMH OR < 1 should be interpreted carefully, as they may reflect Simpson's paradox or ST-specific distributions rather than a consistent within-ST positive association.
