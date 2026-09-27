# Gene Set Enrichment Analysis — Multivariate Statistics Project

**DSK805 (Multivariate Statistics, SDU) group project: does breast cancer bone-metastasis relapse status differentially express 5 Hallmark genetic pathways?** Compares a modern, distribution-free method (GSEA) against a classical multivariate method (Hotelling's T²) on the same 5 pathways.

Group project (4 students, hash-assigned pathway lottery: `anman25, mhaus25, cesko25, dabay25`).

## Research question

Using 50 Hallmark genetic pathways (Molecular Signatures Database) and the GSE2034 breast cancer gene expression dataset (Gene Expression Omnibus, 286 patients: 69 relapse / 217 no-relapse), the project studies 5 lottery-assigned genetic pathways in relation to breast cancer metastasis, contrasting GSEA-based enrichment testing against a traditional Hotelling's T² multivariate group-difference test.

See [Methodology & Hypothesis Testing](Methodology-and-Hypothesis-Testing) for the full statistical writeup, including why the two methods can (and do) disagree.

## Data

- **Expression matrix:** 12,643 genes × 286 patients (GSE2034, van de Vijver et al. 2002)
- **Groups:** 69 relapse patients, 217 no-relapse patients
- **Pathways (lottery hash 45503):** APICAL_JUNCTION (182 genes), INFLAMMATORY_RESPONSE (194), E2F_TARGETS (189), UNFOLDED_PROTEIN_RESPONSE (113), CHOLESTEROL_HOMEOSTASIS (61) — gene counts after intersecting each pathway definition with the expression matrix; genes absent from the matrix were dropped (the statistically principled approach for gene sets defined independently of a specific assay).

## Headline result

**HALLMARK_INFLAMMATORY_RESPONSE was the only pathway to reach GSEA significance** (ES = −0.507, empirical permutation p = 0.017, N=1,000 permutations), with inflammatory-response genes systematically over-expressed in the **no-relapse** group — counterintuitive at first glance (inflammation is often associated with tumour progression), but consistent with literature suggesting a pro-inflammatory tumour microenvironment can suppress breast cancer bone metastasis via cytotoxic immune activity.

| Set | Pathway | p (genes) | ES | Direction | GSEA p | Sig. |
|---|---|---|---|---|---|---|
| 1 | APICAL_JUNCTION | 182 | −0.340 | No-relapse | 0.073 | — |
| 2 | INFLAMMATORY_RESPONSE | 194 | −0.507 | No-relapse | **0.017** | **\*** |
| 3 | E2F_TARGETS | 189 | +0.358 | Relapse | 0.457 | — |
| 4 | UNFOLDED_PROTEIN_RESPONSE | 113 | −0.238 | No-relapse | 0.539 | — |
| 5 | CHOLESTEROL_HOMEOSTASIS | 61 | −0.342 | No-relapse | 0.210 | — |

## Figures

![Running enrichment score curves for all 5 pathways](images/fig_ES_curves.png)
*GSEA running enrichment-score walk down the SNR-ranked gene list, all 5 pathways. Dotted orange line marks the peak deviation (the ES statistic).*

![Permutation null distributions](images/fig_null_dists.png)
*Empirical null distribution of ES under 1,000 label permutations per pathway, observed ES marked in red — the basis of the empirical p-values above.*

![Normality diagnostic QQ plots](images/fig_QQ_plots.png)
*PCA+Shapiro-Wilk normality diagnostic (PC1, per group, per pathway) — see the methodology page for why this matters for Hotelling's T² validity.*

## Architecture

```mermaid
flowchart TD
    Hallmark["Hallmark gene pathways (MSigDB)"] --> Clean["Pre-cleaned data: gene_expressions.RDS, group.RDS, HML.RDS"]
    GSE2034["GSE2034 breast cancer expression data (GEO)"] --> Clean
    Clean --> GSEA["GSEA_Analysis.R + GSEA_functions.R"]
    Clean --> Hotelling["hotelling.R — Hotelling's T-squared"]
    GSEA --> Report["Assignment writeup"]
    Hotelling --> Report
    Report --> Output["Output/ — figures, gsea_results.RDS"]
```

## Pages

- [Methodology & Hypothesis Testing](Methodology-and-Hypothesis-Testing)
