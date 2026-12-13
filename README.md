# Benchmarking `AlphaMissense` on Positively Selected Ancient-DNA Human Variants

**Author:** Keyur Govender — MSci Biological Sciences, University College London (UCL) *(prev. 3 yrs MBBS Medicine, King's College London)*

---

## Scientific Question

Protein pathogenicity foundation models such as Google DeepMind's **`AlphaMissense`** rely heavily on **cross-species evolutionary conservation** and structural priors to score missense substitutions (`0.0` = likely benign → `1.0` = likely pathogenic).

However, human alleles subjected to strong **positive natural selection** during the Holocene and Bronze Age—established via ancient DNA (aDNA) time-transects—also diverge from ancestral mammalian conservation, not because they cause Mendelian disease, but because human populations *adapted* to diet, latitude, and pathogens.

This reproducible benchmark evaluates **`AlphaMissense`** across **29 peer-reviewed ancient-DNA selected human alleles** (19 scored missense alleles stratified by both **selection regime** and **GRCh38 reference polarity**, plus 9 non-coding regulatory sweeps and 1 unscored start-lost variant `rs2228570`) against **400 gene-deduplicated, $\ge$2-star ClinVar missense controls** (200 Benign across 200 unique genes; 200 Pathogenic across 200 unique genes).

---

## Key Methodological Controls

1. **Multi-Allelic Target-Allele Resolution:** Resolves Ensembl VEP GRCh38 annotations strictly for each literature-verified forward-strand `ref_grch38 > target_alt` adaptive allele on the canonical / MANE Select transcript (preventing multi-allelic dbSNP rsIDs from scoring unrelated rare alleles, with allele-specific gnomAD AF extraction).
2. **GRCh38 Reference-Polarity Stratification:** Classifies every locus against the **Ensembl EPO 10-primate ancestral alignment** into:
   - **`ancestral->derived`** ($n=14$ missense: 7 benign sweeps, 7 trade-offs) — GRCh38 REF is ancestral, so VEP/AlphaMissense scores the true evolutionary sweep.
   - **`derived->ancestral` `[rev]`** ($n=5$ benign sweeps: *SLC24A5* `rs1426654`, *ADH1B* `rs1229984`, *TLR1* `rs5743618`, *TLR1* `rs4833095`, *SH2B3* `rs3184504`) — GRCh38 REF already carries the high-frequency derived sweep allele, so VEP scores the *reversion* back toward the conserved ancestral state.
3. **Unbiased $\ge$2-Star, Gene-Deduplicated ClinVar Controls:** Coordinate-stratified sampling across 10 offsets on `hg38` via MyVariant.info requiring $\ge$2-star review status, unanimous RCV clinical consensus (zero conflicting/VUS entries), strictly **1 variant per gene** (eliminating *TTN*/*PTPN11* hotspot clustering), and paired `(score, class)` extraction from the same transcript index.
4. **Prevalence-Invariant & Small-$n$ Rigor:** Reports **1:1 prevalence-standardized Balanced AUPRC** (constant `0.500` random baseline across all cohort sizes), exact **Wilson score 95% CIs** for false-positive rates, **5,000-resample stratified bootstrap 95% CIs**, and **Mann-Whitney U tests with Benjamini-Hochberg FDR**.

---

## Headline Results

### 1. Score Distributions & False-Positive Rates ($\ge 0.564$ *Likely Pathogenic* Threshold)

| Cohort | $n$ | Median `[95% Boot CI]` | Mean | Flagged Pathogenic ($\ge 0.564$) `[Wilson 95% CI]` |
| :--- | :---: | :---: | :---: | :---: |
| **ClinVar Benign (Control)** | 200 | **0.0911** `[0.0846, 0.1004]` | 0.1494 | **4.0%** `[2.0%, 7.7%]` |
| **Ancient Benign Sweep (All)** | 12 | **0.1386** `[0.0650, 0.2743]` | 0.2111 | **16.7%** `[4.7%, 44.8%]` |
| &nbsp;&nbsp;└─ *`ancestral->derived` (true sweep)* | **7** | **0.1925** `[0.1346, 0.5680]` | **0.2985** | **28.6%** `[8.2%, 64.1%]` (**~7.1× baseline**) |
| &nbsp;&nbsp;└─ *`derived->ancestral` (GRCh38 reversion)* | **5** | **0.0563** `[0.0270, 0.2381]` | **0.0887** | **0.0%** `[0.0%, 43.4%]` |
| **Ancient Trade-off / Balancing** | 7 | **0.4927** `[0.2229, 0.8864]` | 0.5597 | **42.9%** `[15.8%, 75.0%]` |
| **ClinVar Pathogenic (Control)** | 200 | **0.8946** `[0.8565, 0.9542]` | 0.7519 | **75.0%** `[68.6%, 80.5%]` |

### 2. Discrimination Benchmarks (5,000-Resample Stratified Bootstrap 95% CIs)

| Benchmark (`ClinVar Pathogenic` $n=200$ vs. Negative Cohort) | $n_{\text{neg}}$ | AUROC `[95% CI]` | Balanced AUPRC (1:1) `[95% CI]` |
| :--- | :---: | :---: | :---: |
| **Baseline:** vs. ClinVar Benign | 200 | **0.9502** `[0.9301, 0.9683]` | **0.9531** `[0.9330, 0.9710]` |
| **Stress-Test (All):** vs. Ancient Benign Sweeps | 12 | **0.9154** `[0.8500, 0.9679]` | **0.9329** `[0.8915, 0.9754]` |
| **Stress-Test (`anc->der`):** vs. Ancient Benign (Ancestral REF) | 7 | **0.8714** `[0.7850, 0.9443]` | **0.9088** `[0.8635, 0.9651]` |
| **Trade-off Regime:** vs. Ancient Trade-off Alleles | 7 | **0.7136** `[0.5636, 0.8593]` | **0.7784** `[0.7004, 0.8930]` |

---

## Core Biological & Statistical Takeaways

1. **GRCh38 Reference-Polarity Masking:**
   - Pooling all 12 ancient benign sweeps yields no significant overall elevation over ClinVar Benign ($q = 0.344$).
   - **Stratifying by GRCh38 reference polarity unmasks a highly significant shift:** true `ancestral->derived` sweeps ($n=7$) score significantly higher than both **ClinVar Benign** (Mann-Whitney $p = 0.0038$, BH-FDR **$q = 0.0075$**, rank-biserial $r = +0.646$) and `derived->ancestral` GRCh38 reversions ($n=5$; $p = 0.0303$, **$q = 0.0478$**, $r = +0.771$).
   - Among true `ancestral->derived` benign adaptations, **28.6% (2/7)** are flagged *Likely Pathogenic*—**`EDAR` (`rs3827760`, p.Val370Ala = `0.6212`)** and **`SLC45A2` (`rs16891982`, p.Leu374Phe = `0.5680`)**—reflecting adaptive divergence at conserved residues, whereas all 5 GRCh38 derived-REF reversions score benign (`0.027–0.238`).
2. **Clinical Trade-Off Regimes Reveal Two Opposite Modes:**
   - Ancient clinical trade-off alleles ($n=7$) score significantly above ClinVar Benign ($q = 0.0037$, $r = +0.711$) and above Ancient Benign All ($q = 0.0478$, $r = +0.595$), dropping discrimination to **AUROC = `0.7136`** (Balanced AUPRC = `0.7784`).
   - `AlphaMissense` accurately flags classical loss-of-function / metabolic risk sweeps: **`HFE` (`rs1800562`, Cys282Tyr = `0.9585`)**, **`ALDH2` (`rs671`, Glu504Lys = `0.8864`)**, and **`TYK2` (`rs34536443`, Pro1104Ala = `0.8292`)**.
   - Conversely, **`HBB` (`rs334`, Sickle Cell HbS = `0.2229`)** and **`APOL1` (`rs73885319`, G1 = `0.0734`)** are classified *Likely Benign*—highlighting how gain-of-toxic-polymerization surface variants under balancing selection evade conservation and monomer-folding predictors.

---

## Figures

![AlphaMissense Score Distributions](figures/fig1_score_distributions.png)
![ROC and 1:1 Balanced Precision-Recall Curves](figures/fig2_roc_pr_curves.png)
![Per-Locus Ancient-DNA AlphaMissense Profile](figures/fig3_ancient_variant_lollipop.png)

---

## Reproducibility

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python3 benchmark_ancient_dna.py
```

- **Outputs generated automatically:** `results/*.csv`, `results/summary_metrics.md`, and 300-DPI plots in `figures/`.
- **Optional Part 2 (`AlphaGenome` Non-Coding Regulatory Sweeps):** Export a free non-commercial academic key (`export ALPHA_GENOME_API_KEY="..."`) and `pip install alphagenome` to score all 9 non-coding regulatory sweeps (including *MCM6/LCT* `rs4988235`, *ACKR1* `rs2814778`, *HERC2* `rs12913832`, and *FADS1/2*) via cross-modality calibrated `quantile_score`.

## Repository Layout

```text
alphamissense-ancient-dna/
├── benchmark_ancient_dna.py   # End-to-end live GRCh38 API pipeline, stats & 300-DPI figures
├── requirements.txt           # Minimal Python dependencies
├── results/                   # Reproducible CSVs & summary_metrics.md
└── figures/                   # 300-DPI PNG publication figures
```

## Key References
- Cheng, J. et al. (2023). *Accurate proteome-wide missense variant effect prediction with AlphaMissense*. **Science**.
- Mathieson, I. et al. (2015). *Genome-wide patterns of selection in 230 ancient Eurasians*. **Nature**.
- Narasimhan, V. M. et al. (2019). *The formation of human populations in South and Central Asia*. **Science**.
- Kerner, G. et al. (2021). *Human ancient DNA analyses reveal the high burden of tuberculosis in Europeans over the last 2,000 years*. **AJHG**.
- Evershed, R. P., Thomas, M. G. et al. (2022). *Dairying, diseases and the evolution of lactase persistence in Europe*. **Nature**.
