# Track B Summary Metrics: AlphaMissense Benchmarking on Ancient-DNA Positively Selected Variants

## Dataset Overview
- **Curated ancient-DNA panel:** 29 primary GRCh38 variants (19 AlphaMissense-scored missense [14 `ancestral->derived`, 5 `derived->ancestral` GRCh38 reference], 9 non-coding regulatory, 1 unscored start-lost variant `rs2228570`).
- **ClinVar >=2-star controls (MyVariant.info hg38, 1 variant/gene):** 200 Benign (200 genes), 200 Pathogenic (200 genes).

## Group Score Distributions (5,000-Resample Bootstrap 95% CIs & Wilson Binomial CIs)
| label                                  |   n |   median |   ci95_low |   ci95_high |   mean |   frac_ge_0.564 |   frac_ge_0.564_wilson_low |   frac_ge_0.564_wilson_high |
|:---------------------------------------|----:|---------:|-----------:|------------:|-------:|----------------:|---------------------------:|----------------------------:|
| ClinVar Benign                         | 200 |   0.0911 |     0.0846 |      0.1004 | 0.1494 |          0.0400 |                     0.0204 |                      0.0769 |
| Ancient Benign Sweep (All)             |  12 |   0.1386 |     0.0650 |      0.2743 | 0.2111 |          0.1667 |                     0.0470 |                      0.4480 |
| └─ Ancient Benign (ancestral->derived) |   7 |   0.1925 |     0.1346 |      0.5680 | 0.2985 |          0.2857 |                     0.0822 |                      0.6411 |
| └─ Ancient Benign (derived->ancestral) |   5 |   0.0563 |     0.0270 |      0.2381 | 0.0887 |          0.0000 |                     0.0000 |                      0.4345 |
| Ancient Trade-off                      |   7 |   0.4927 |     0.2229 |      0.8864 | 0.5597 |          0.4286 |                     0.1582 |                      0.7495 |
| ClinVar Pathogenic                     | 200 |   0.8946 |     0.8565 |      0.9542 | 0.7519 |          0.7500 |                     0.6857 |                      0.8049 |

## Pairwise Mann-Whitney U Tests (Benjamini-Hochberg FDR)
| comparison                                                   |   n_1 |   n_2 |   median_diff |   u_statistic |   rank_biserial_r |   p_value |   q_value_bh | significant_fdr_0.05   |
|:-------------------------------------------------------------|------:|------:|--------------:|--------------:|------------------:|----------:|-------------:|:-----------------------|
| Ancient Benign (All) vs. ClinVar Benign                      |    12 |   200 |       0.04755 |  1396         |            0.1633 | 0.3435    |    0.3435    | False                  |
| Ancient Benign (ancestral->derived) vs. ClinVar Benign       |     7 |   200 |       0.1014  |  1152         |            0.6457 | 0.003751  |    0.007502  | True                   |
| Ancient Benign (ancestral->derived) vs. (derived->ancestral) |     7 |     5 |       0.1362  |    31         |            0.7714 | 0.0303    |    0.04779   | True                   |
| Ancient Trade-off vs. ClinVar Benign                         |     7 |   200 |       0.4016  |  1198         |            0.7114 | 0.001405  |    0.003746  | True                   |
| Ancient Trade-off vs. Ancient Benign (All)                   |     7 |    12 |       0.3541  |    67         |            0.5952 | 0.03584   |    0.04779   | True                   |
| ClinVar Pathogenic vs. ClinVar Benign                        |   200 |   200 |       0.8035  |     3.801e+04 |            0.9004 | 1.075e-54 |    8.599e-54 | True                   |
| ClinVar Pathogenic vs. Ancient Benign (All)                  |   200 |    12 |       0.756   |  2197         |            0.8308 | 1.378e-06 |    5.513e-06 | True                   |
| ClinVar Pathogenic vs. Ancient Trade-off                     |   200 |     7 |       0.4019  |   999         |            0.4271 | 0.05534   |    0.06324   | False                  |

## ROC & 1:1 Prevalence-Standardized Precision-Recall Benchmarks (5,000-Resample Stratified Bootstrap 95% CIs)
| benchmark                                                       |   n_pos |   n_neg |   auroc |   auroc_ci95_low |   auroc_ci95_high |   auprc_balanced_1to1 |   auprc_bal_ci95_low |   auprc_bal_ci95_high |
|:----------------------------------------------------------------|--------:|--------:|--------:|-----------------:|------------------:|----------------------:|---------------------:|----------------------:|
| Baseline: Pathogenic vs. ClinVar Benign                         |     200 |     200 |  0.9502 |           0.9301 |            0.9683 |                0.9531 |               0.9330 |                0.9710 |
| Stress-Test (All): Pathogenic vs. Ancient Benign                |     200 |      12 |  0.9154 |           0.8500 |            0.9679 |                0.9329 |               0.8915 |                0.9754 |
| Stress-Test (anc->der): Pathogenic vs. Ancient Benign (anc REF) |     200 |       7 |  0.8714 |           0.7850 |            0.9443 |                0.9088 |               0.8635 |                0.9651 |
| Trade-off: Pathogenic vs. Ancient Trade-off Alleles             |     200 |       7 |  0.7136 |           0.5636 |            0.8593 |                0.7784 |               0.7004 |                0.8930 |

## Per-Locus Ancient-DNA Missense Scores
| rsid       | gene_symbol   | selection_group   | scored_direction   | vep_aa_change   |   am_score | am_class          | adaptive_trait                                        |
|:-----------|:--------------|:------------------|:-------------------|:----------------|-----------:|:------------------|:------------------------------------------------------|
| rs1800562  | HFE           | adaptive_tradeoff | ancestral->derived | C/Y@282         |     0.9585 | likely_pathogenic | Steppe/European iron absorption vs hemochromatosis    |
| rs671      | ALDH2         | adaptive_tradeoff | ancestral->derived | E/K@504         |     0.8864 | likely_pathogenic | East Asian acetaldehyde metabolism & pathogen defense |
| rs34536443 | TYK2          | adaptive_tradeoff | ancestral->derived | P/A@1104        |     0.8292 | likely_pathogenic | Bronze Age European TB selection vs autoimmunity      |
| rs3827760  | EDAR          | adaptive_benign   | ancestral->derived | V/A@370         |     0.6212 | likely_pathogenic | East Asian & Native American ectodermal sweep         |
| rs16891982 | SLC45A2       | adaptive_benign   | ancestral->derived | L/F@374         |     0.5680 | likely_pathogenic | European pigmentation selective sweep                 |
| rs1050828  | G6PD          | adaptive_tradeoff | ancestral->derived | V/M@68          |     0.4927 | ambiguous         | Malaria resistance vs G6PD deficiency                 |
| rs1799945  | HFE           | adaptive_tradeoff | ancestral->derived | H/D@63          |     0.4550 | ambiguous         | European iron metabolism variation                    |
| rs1800414  | OCA2          | adaptive_benign   | ancestral->derived | H/R@615         |     0.3106 | likely_benign     | East Asian pigmentation sweep                         |
| rs1229984  | ADH1B         | adaptive_benign   | derived->ancestral | H/R@48          |     0.2381 | likely_benign     | Neolithic alcohol metabolism sweep                    |
| rs334      | HBB           | adaptive_tradeoff | ancestral->derived | E/V@7           |     0.2229 | likely_benign     | Malaria resistance vs sickle cell disease             |
| rs1805007  | MC1R          | adaptive_benign   | ancestral->derived | R/C@151         |     0.1925 | likely_benign     | European UV & pigmentation adaptation                 |
| rs1126809  | TYR           | adaptive_benign   | ancestral->derived | R/Q@402         |     0.1427 | likely_benign     | European pigmentation variation                       |
| rs1042602  | TYR           | adaptive_benign   | ancestral->derived | S/Y@192         |     0.1346 | likely_benign     | West Eurasian pigmentation adaptation                 |
| rs2228479  | MC1R          | adaptive_benign   | ancestral->derived | V/M@92          |     0.1201 | likely_benign     | Eurasian pigmentation variation                       |
| rs4833095  | TLR1          | adaptive_benign   | derived->ancestral | N/S@248         |     0.0737 | likely_benign     | Pathogen-driven innate immunity sweep                 |
| rs73885319 | APOL1         | adaptive_tradeoff | ancestral->derived | S/G@342         |     0.0734 | likely_benign     | Trypanosoma resistance vs renal risk                  |
| rs5743618  | TLR1          | adaptive_benign   | derived->ancestral | S/I@602         |     0.0563 | likely_benign     | Eurasian innate immune signaling adaptation           |
| rs3184504  | SH2B3         | adaptive_benign   | derived->ancestral | W/R@262         |     0.0484 | likely_benign     | European bacterial/pathogen immune selection          |
| rs1426654  | SLC24A5       | adaptive_benign   | derived->ancestral | T/A@111         |     0.0270 | likely_benign     | West Eurasian & Steppe skin pigmentation sweep        |

## Exported Artifacts
- `results/ancient_variants_vep_alphamissense.csv`
- `results/clinvar_controls_alphamissense.csv`
- `results/group_summary_stats.csv`
- `results/mannwhitney_bh_fdr.csv`
- `results/roc_pr_benchmarks.csv`
- `results/summary_metrics.md`
- `figures/fig1_score_distributions.png` (300 DPI)
- `figures/fig2_roc_pr_curves.png` (300 DPI)
- `figures/fig3_ancient_variant_lollipop.png` (300 DPI)
