# Discussion guide for ABUW0143-FhuE allele associations

## 1. How to discuss lineage-specific pairs

Pairs with strong Fisher/FDR, high lift and high Jaccard, but absent or weak CMH support, should be framed as **lineage-associated markers**.

Suggested wording:

> Several ABUW0143-FhuE allele pairs showed strong global enrichment. However, for many of these pairs the association was restricted to one or very few ST backgrounds, and therefore likely reflects clonal population structure rather than an ST-independent interaction between both loci.

These pairs may still be useful as markers:

- markers of specific STs or clonal complexes,
- indicators of vertical inheritance,
- lineage-specific allele combinations,
- candidates for population-level tracking.

Avoid wording such as:

> These alleles coevolved functionally.

unless the association persists across STs and is supported by additional genomic/functional data.

## 2. How to discuss CMH-supported pairs

Pairs with CMH q <= 0.05, support >= 20 or 50, cmh_n_strata >= 3 and CMH OR > 1 can be discussed as **candidate residual associations after controlling for ST**.

Suggested wording:

> A small subset of ABUW0143-FhuE pairs retained a significant positive association after ST stratification using the Cochran-Mantel-Haenszel framework. These pairs were observed across multiple informative ST strata, suggesting that their co-occurrence cannot be fully explained by the dominant clonal structure of the collection.

Use cautious wording:

- "candidate association"
- "residual association"
- "not fully explained by ST"
- "hypothesis-generating"

Avoid overclaiming direct physical, functional or evolutionary coupling unless additional evidence is available.

## 3. Additional analyses to strengthen the interpretation

### A. Conditioned expected co-occurrence by ST

This asks whether observed co-occurrence exceeds the number expected from the ST-specific frequencies of each allele.

If observed >> expected:

> The pair occurs more frequently than expected given the ST composition of the dataset.

If observed ≈ expected:

> The apparent association can be explained by ST composition.

### B. Leave-one-ST-out CMH

This asks whether CMH significance depends on a single ST.

If the signal remains after removing major STs:

> The association is robust across ST backgrounds.

If the signal disappears after removing one ST:

> The signal is likely driven by a single clonal background.

### C. ST breadth

Report the number of STs where the pair is observed and the number of informative ST strata used by CMH.

Strong residual candidates should have:

```text
n_ST_with_pair > 1
cmh_n_strata >= 3
no single ST explaining >80% of the pair count
```

### D. Phylogenetic correction beyond ST

ST is a useful but coarse population-structure proxy. If a core-genome phylogeny or cgMLST matrix becomes available, the next level would be:

- phylogenetic logistic regression,
- treeWAS-style association,
- permutation constrained by clonal complex,
- mixed models with phylogenetic relatedness.

These are not included in this package because the required tree/distance matrix was not part of the current results.

## 4. How to discuss `Other` in plots

When a top ST is dominated by `Other`, it usually means that the globally frequent alleles are not the main alleles inside that ST. This does not mean the ST is uninformative; it means the global top-N plot hides ST-specific categories.

Suggested wording:

> For several STs, a large fraction of allele calls collapsed into the global `Other` category. Therefore, global top-N plots were complemented with ST-specific breakdowns to reveal the actual allele composition within each lineage.
