# Methodology & Hypothesis Testing

This project deliberately runs **two methodologically distinct tests of the same null hypothesis** — "pathway S is not differentially expressed between relapse and no-relapse patients" — to see whether a modern, assumption-light method (GSEA) and a classical multivariate method (Hotelling's T²) agree.

## Method 1: Gene Set Enrichment Analysis (GSEA)

**H0 (per pathway S):** genes in pathway S are not preferentially concentrated at either extreme of a genome-wide ranking by relapse/no-relapse differential expression — i.e. pathway S shows no coordinated expression shift.

**Procedure** (following Subramanian et al. 2005):

1. **Rank all 12,643 genes** by Signal-to-Noise Ratio: `SNR(g) = (μ_relapse − μ_no-relapse) / (σ_relapse + σ_no-relapse)`.
2. **Compute a running enrichment score (ES)** per pathway: walk down the ranked gene list, incrementing the running sum when a pathway gene is encountered and decrementing otherwise; the ES is the peak (maximum absolute) deviation from zero.
3. **Permutation test:** shuffle the relapse/no-relapse group labels 1,000 times, recomputing ES each time to build an empirical null distribution. **Empirical p-value** = two-sided fraction of null |ES| values ≥ the observed |ES|.

**Key property:** GSEA is distribution-free — it makes no assumption about the shape of the expression data, only that the 286 patients are i.i.d. (reasonable, since GSE2034 draws from independent patients).

**Result:** Only HALLMARK_INFLAMMATORY_RESPONSE rejects H0 at α=0.05 (ES=−0.507, p=0.017). The other four pathways do not reach significance, though APICAL_JUNCTION is borderline (p=0.073).

## Method 2: Hotelling's T² (two-sample multivariate test)

**H0 (per pathway S):** the mean expression vector across pathway S's genes is identical between the relapse and no-relapse groups (a genuinely multivariate null — it tests the joint mean vector, not gene-by-gene).

**Test statistic:** `T² = [n₁n₂/(n₁+n₂)] (x̄₁−x̄₂)ᵀ S_pl⁻¹ (x̄₁−x̄₂)`, where `S_pl` is the pooled sample covariance matrix, converted to an F-statistic with `(p, n₁+n₂−p−1)` degrees of freedom for exact inference. Implemented in `hotelling.R`'s `two_sample_test()`. Since all 5 pathways have `p < n₁+n₂−2 = 284`, the pooled covariance matrix is invertible and the exact F-distribution p-value applies (no need for a generalized-inverse workaround).

**Validity assumption — multivariate normality within each group.** This is the critical assumption GSEA does not need, and it is checked rather than assumed:

### Normality assessment (PCA + Shapiro-Wilk)

**Why PCA first:** testing each of a pathway's genes for normality individually creates a multiple-testing/overlapping-tests problem (genes are correlated). Instead: project each pathway's gene-expression submatrix onto its own principal components (uncorrelated by construction), keep enough PCs to explain ≥80% of variance, and apply Shapiro-Wilk to each PC, in each group, separately.

**Result — H0 (normality) rejected for every pathway, in both groups:**

| Pathway | k PCs (≥80% var.) | Relapse SW min p | No-relapse SW min p | Verdict |
|---|---|---|---|---|
| APICAL_JUNCTION | 7 | <0.05 | <0.05 | Violated |
| INFLAMMATORY_RESPONSE | 7 | <0.05 | <0.05 | Violated |
| E2F_TARGETS | 16 | <0.05 | <0.05 | Violated |
| UNFOLDED_PROTEIN_RESPONSE | 13 | <0.05 | <0.05 | Violated |
| CHOLESTEROL_HOMEOSTASIS | 6 | <0.05 | <0.05 | Violated |

A Yeo-Johnson power transformation (`yj_transform()`, per-gene optimal λ) was applied to every violated pathway; **normality remained violated for all five after transformation.**

**Why this happens, and why it's reported rather than hidden:** two factors explain the pervasive violation. (1) Gene expression data is inherently non-normal — RNA abundance is non-negative, often bimodal across molecular subtypes, and heavy-tailed in a way no single power transform fully resolves. (2) With n₂=217 in the no-relapse group, Shapiro-Wilk has substantial statistical power to detect even trivial, inference-irrelevant departures from normality. The QQ plots show light-to-moderate tail departures rather than gross distributional failure, and Hotelling's T² is known to be moderately robust to mild non-normality at large group sizes — so the no-relapse group's T² results are more trustworthy than the relapse group's (n=69).

**Conclusion on Hotelling's T² validity:** results must be interpreted with caution throughout, precisely because the assumption check — rather than being skipped — was run and failed. This is a deliberate methodological choice consistent with the "report the violation, don't sweep it under the rug" principle: GSEA's permutation-based p-values are **not affected** by this normality issue at all, since GSEA makes no such assumption — one clear practical advantage of the modern method surfaced by running both.

## Comparing the two methods

By GSEA, only INFLAMMATORY_RESPONSE reaches significance (p=0.017); the other four do not. The multivariate normality violation found above means any Hotelling's T² result for these pathways should be read as suggestive at best rather than confirmatory — a concrete illustration of why method choice matters: a permutation-based, assumption-free test and a classical parametric test can, and did, diverge in reliability even before comparing their point estimates, because one of the two methods' core validity assumption failed outright on this data.

---

**Software:** R (`hotelling.R` for the T² implementation, `GSEA_functions.R`/`GSEA_Analysis.R` for the enrichment pipeline, base `prcomp`/`shapiro.test` for the normality diagnostic). Full report: `Assignment.Rmd` (assignment brief) and the completed writeup, `GSEA Analysis.docx`.
