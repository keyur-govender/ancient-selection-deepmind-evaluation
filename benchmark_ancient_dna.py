#!/usr/bin/env python3
"""
Track B — Part 1 & 2 Data Acquisition & Benchmarking Pipeline (Corrected)
-------------------------------------------------------------------------
Fetches live, GRCh38-resolved annotations and Google DeepMind AlphaMissense scores
for:
  1. Curated ancient-DNA / human positively selected coding & regulatory variants
     via the Ensembl VEP REST API (AlphaMissense=1 plugin, no API key required),
     with explicit multi-allelic target-allele resolution and Ensembl EPO primate
     ancestral vs. derived GRCh38 reference-polarity tracking.
  2. Unbiased, >=2-star ClinVar Benign and ClinVar Pathogenic human missense
     control panels via MyVariant.info (coordinate-stratified sampling across hg38,
     unanimous RCV consensus, 1 variant per gene, paired transcript score/class).
  3. Optional live AlphaGenome regulatory scoring when ALPHA_GENOME_API_KEY is set,
     using target sweep alleles and cross-modality calibrated quantile_score.

Compatible with both local Python 3 execution and Google Colab / Jupyter notebooks.

Author: Keyur Govender (UCL MSci Biological Sciences)
"""

import io
import os
import sys
import time
from pathlib import Path

import certifi

# Ensure macOS Python.org installs (and gRPC/AlphaGenome) find valid root CA certs
os.environ.setdefault('SSL_CERT_FILE', certifi.where())

import matplotlib

# Use non-interactive Agg backend when running as a standalone CLI script
IN_NOTEBOOK = 'ipykernel' in sys.modules or 'google.colab' in sys.modules
if not IN_NOTEBOOK and not os.environ.get('MPLBACKEND'):
    matplotlib.use('Agg')

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import requests
import seaborn as sns
from scipy import stats
from sklearn.metrics import (
    average_precision_score,
    precision_recall_curve,
    roc_auc_score,
    roc_curve,
)

try:
    if IN_NOTEBOOK:
        from IPython.display import display
    else:
        raise ImportError
except ImportError:
    def display(obj):
        if isinstance(obj, pd.DataFrame):
            print(obj.to_string(index=False))
        else:
            print(obj)


OUT_RESULTS = Path('results')
OUT_FIGURES = Path('figures')
OUT_RESULTS.mkdir(exist_ok=True)
OUT_FIGURES.mkdir(exist_ok=True)

# ---------------------------------------------------------------------------
# 1. Curated Ancient-DNA Panel with Verified GRCh38 Alleles & Ancestral State
# ---------------------------------------------------------------------------
# - ref_grch38 / target_alt: Verified forward-strand GRCh38 reference & alternate
#   bases corresponding specifically to the adaptive / ancestral substitution
#   (prevents multi-allelic dbSNP rsIDs from selecting unrelated rare alleles).
# - grch38_ref_state: Verified against Ensembl EPO 10-primate ancestral alignment:
#     * 'ancestral' -> GRCh38 REF is ancestral; VEP/AlphaMissense scores ancestral -> derived sweep.
#     * 'derived'   -> GRCh38 REF already carries the derived sweep allele; VEP/AlphaMissense
#                      scores derived -> ancestral reversion.
ANCIENT_CSV = """rsid,gene_expected,variant_class,selection_group,ref_grch38,target_alt,grch38_ref_state,aa_or_region,adaptive_trait,key_reference
rs1426654,SLC24A5,missense,adaptive_benign,A,G,derived,p.Ala111Thr,West Eurasian & Steppe skin pigmentation sweep,Mathieson et al. Nature 2015
rs16891982,SLC45A2,missense,adaptive_benign,C,G,ancestral,p.Leu374Phe,European pigmentation selective sweep,Mathieson et al. Nature 2015
rs3827760,EDAR,missense,adaptive_benign,A,G,ancestral,p.Val370Ala,East Asian & Native American ectodermal sweep,Kamberov et al. Cell 2013
rs1229984,ADH1B,missense,adaptive_benign,T,C,derived,p.Arg48His,Neolithic alcohol metabolism sweep,Li et al. AJHG 2008; Mathieson et al. 2015
rs5743618,TLR1,missense,adaptive_benign,C,A,derived,p.Ile602Ser,Eurasian innate immune signaling adaptation,Barreiro et al. PLoS Genet 2009
rs4833095,TLR1,missense,adaptive_benign,T,C,derived,p.Ser248Asn,Pathogen-driven innate immunity sweep,Mathieson et al. Nature 2015
rs1042602,TYR,missense,adaptive_benign,C,A,ancestral,p.Ser192Tyr,West Eurasian pigmentation adaptation,Mathieson et al. Nature 2015
rs1126809,TYR,missense,adaptive_benign,G,A,ancestral,p.Arg402Gln,European pigmentation variation,Sulem et al. Nat Genet 2007
rs1800414,OCA2,missense,adaptive_benign,T,C,ancestral,p.His615Arg,East Asian pigmentation sweep,Edwards et al. MBE 2010
rs1805007,MC1R,missense,adaptive_benign,C,T,ancestral,p.Arg151Cys,European UV & pigmentation adaptation,Harding et al. AJHG 2000
rs2228479,MC1R,missense,adaptive_benign,G,A,ancestral,p.Val92Met,Eurasian pigmentation variation,Harding et al. AJHG 2000
rs2228570,VDR,missense,adaptive_benign,A,G,ancestral,p.Met1Thr (FokI),Vitamin D receptor latitude adaptation,Uitterlinden et al. Gene 2004
rs3184504,SH2B3,missense,adaptive_benign,T,C,derived,p.Arg262Trp,European bacterial/pathogen immune selection,Zhernakova et al. AJHG 2010
rs671,ALDH2,missense,adaptive_tradeoff,G,A,ancestral,p.Glu504Lys,East Asian acetaldehyde metabolism & pathogen defense,Oota et al. AJHG 2004
rs334,HBB,missense,adaptive_tradeoff,T,A,ancestral,p.Glu7Val (HbS),Malaria resistance vs sickle cell disease,Kwiatkowski AJHG 2005
rs1050828,G6PD,missense,adaptive_tradeoff,C,T,ancestral,p.Val68Met (A-),Malaria resistance vs G6PD deficiency,Tishkoff et al. Science 2001
rs73885319,APOL1,missense,adaptive_tradeoff,A,G,ancestral,p.Ser342Gly (G1),Trypanosoma resistance vs renal risk,Genovese et al. Science 2010
rs34536443,TYK2,missense,adaptive_tradeoff,G,C,ancestral,p.Pro1104Ala,Bronze Age European TB selection vs autoimmunity,Kerner et al. AJHG 2021
rs1800562,HFE,missense,adaptive_tradeoff,G,A,ancestral,p.Cys282Tyr,Steppe/European iron absorption vs hemochromatosis,Distante et al. Hum Genet 2004
rs1799945,HFE,missense,adaptive_tradeoff,C,G,ancestral,p.His63Asp,European iron metabolism variation,Distante et al. Hum Genet 2004
rs4988235,MCM6/LCT,regulatory,adaptive_regulatory,G,A,ancestral,MCM6 intron 13 enhancer,European & Steppe lactase persistence,Evershed & Thomas et al. Nature 2022
rs145946881,MCM6/LCT,regulatory,adaptive_regulatory,C,G,ancestral,MCM6 intron 13 enhancer,East African convergent lactase persistence,Tishkoff et al. Nat Genet 2007
rs41380347,MCM6/LCT,regulatory,adaptive_regulatory,A,C,ancestral,MCM6 intron 13 enhancer,Middle Eastern/East African lactase persistence,Tishkoff et al. Nat Genet 2007
rs12913832,HERC2/OCA2,regulatory,adaptive_regulatory,A,G,ancestral,HERC2 intron 86 enhancer,European eye/skin pigmentation regulation,Mathieson et al. Nature 2015
rs2814778,ACKR1,regulatory,adaptive_regulatory,T,C,ancestral,ACKR1 GATA1 promoter,Duffy-null P. vivax malaria resistance,Hamblin & Di Rienzo AJHG 2000
rs174546,FADS1,regulatory,adaptive_regulatory,C,T,derived,FADS1 cis-eQTL,Holocene agricultural fatty acid sweep,Buckley et al. MBE 2017
rs174570,FADS2,regulatory,adaptive_regulatory,C,T,ancestral,FADS2 intronic regulatory,Arctic & Eurasian lipid diet adaptation,Fumagalli et al. Science 2015
rs12821256,KITLG,regulatory,adaptive_regulatory,T,C,ancestral,KITLG upstream enhancer,Northern European hair pigmentation enhancer,Guenther et al. Nat Genet 2014
rs12896399,SLC24A4,regulatory,adaptive_regulatory,G,T,ancestral,SLC24A4 upstream regulatory,West Eurasian pigmentation regulatory shift,Sulem et al. Nat Genet 2007
"""


def _first_non_null(val):
    if isinstance(val, list):
        for v in val:
            if v is not None:
                return v
        return None
    return val


def _to_float(val):
    v = _first_non_null(val)
    return float(v) if v is not None else None


def wilson_ci(k, n, z=1.959963984540054):
    """Exact Wilson score 95% binomial confidence interval for proportions (handles small n & k=0)."""
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    denom = 1.0 + (z ** 2) / n
    center = (p + (z ** 2) / (2.0 * n)) / denom
    half = (z / denom) * np.sqrt((p * (1.0 - p) / n) + (z ** 2) / (4.0 * (n ** 2)))
    return float(max(0.0, center - half)), float(min(1.0, center + half))


def boot_ci(vals, stat_fn=np.median, n_boot=5000, seed=42):
    if len(vals) == 0:
        return (np.nan, np.nan)
    rng = np.random.default_rng(seed)
    boots = [stat_fn(rng.choice(vals, len(vals), replace=True)) for _ in range(n_boot)]
    return float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


def balanced_weights(y_true):
    """Inverse-prevalence weights standardizing positive:negative prior to 1:1 (0.50 random AUPRC)."""
    n_pos = int((y_true == 1).sum())
    n_neg = int((y_true == 0).sum())
    return np.where(y_true == 1, 0.5 / n_pos, 0.5 / n_neg)


def boot_metric_ci(y_true, y_score, metric_fn, weighted=False, n_boot=5000, seed=42):
    rng = np.random.default_rng(seed)
    pos_idx = np.where(y_true == 1)[0]
    neg_idx = np.where(y_true == 0)[0]
    boots = []
    for _ in range(n_boot):
        idx = np.concatenate([
            rng.choice(pos_idx, len(pos_idx), replace=True),
            rng.choice(neg_idx, len(neg_idx), replace=True),
        ])
        yt, ys = y_true[idx], y_score[idx]
        if weighted:
            boots.append(metric_fn(yt, ys, sample_weight=balanced_weights(yt)))
        else:
            boots.append(metric_fn(yt, ys))
    return float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


# ---------------------------------------------------------------------------
# 2. Fetch Live GRCh38 Annotations + AlphaMissense via Ensembl VEP REST API
# ---------------------------------------------------------------------------
def fetch_ancient_panel(panel_df: pd.DataFrame) -> pd.DataFrame:
    session = requests.Session()
    vep_records = []
    rsids = panel_df['rsid'].tolist()
    for i in range(0, len(rsids), 20):
        r = session.post(
            'https://rest.ensembl.org/vep/human/id',
            headers={'Content-Type': 'application/json', 'Accept': 'application/json'},
            json={
                'ids': rsids[i : i + 20],
                'AlphaMissense': 1,
                'canonical': 1,
                'mane': 1,
                'af_gnomade': 1,
                'af_gnomadg': 1,
            },
            timeout=60,
        )
        r.raise_for_status()
        vep_records.extend(r.json())
        time.sleep(0.25)

    primary_chroms = {str(c) for c in range(1, 23)} | {'X', 'Y', 'MT'}
    meta_lookup = panel_df.set_index('rsid').to_dict(orient='index')
    ancient_rows = []
    seen_rsids = set()

    for rec in vep_records:
        chrom = rec.get('seq_region_name')
        if chrom not in primary_chroms:
            continue
        rsid = rec.get('id')
        if rsid in seen_rsids or rsid not in meta_lookup:
            continue
        seen_rsids.add(rsid)

        meta = meta_lookup[rsid]
        target_alt = str(meta['target_alt']).strip()
        expected_genes = {g.strip() for g in str(meta['gene_expected']).split('/') if g.strip()}

        allele_parts = str(rec.get('allele_string', '')).split('/')
        vep_ref = allele_parts[0] if allele_parts else meta['ref_grch38']
        if vep_ref != meta['ref_grch38']:
            print(f"[WARN] {rsid}: VEP REF ({vep_ref}) != expected REF ({meta['ref_grch38']})")

        # Filter consequences strictly to target_alt and expected gene first
        tcs = rec.get('transcript_consequences', [])
        tcs_allele = [tc for tc in tcs if tc.get('variant_allele') == target_alt]
        tcs_gene = [tc for tc in tcs_allele if tc.get('gene_symbol') in expected_genes]
        pool = tcs_gene if tcs_gene else tcs_allele

        scored = [
            tc for tc in pool
            if tc.get('alphamissense') is not None
            or tc.get('am_pathogenicity') is not None
            or tc.get('am_score') is not None
        ]
        chosen = (
            next((tc for tc in scored if tc.get('mane_select')), None)
            or next((tc for tc in scored if tc.get('canonical') == 1), None)
            or (scored[0] if scored else None)
            or next((tc for tc in pool if tc.get('mane_select')), None)
            or next((tc for tc in pool if tc.get('canonical') == 1), None)
            or (pool[0] if pool else None)
        )

        # Extract gnomAD AF strictly for target_alt on the matching dbSNP colocated variant
        gnomad_af = None
        for coloc in rec.get('colocated_variants', []):
            if coloc.get('id') and coloc.get('id') != rsid:
                continue
            af_dict = coloc.get('frequencies', {}).get(target_alt)
            if isinstance(af_dict, dict):
                for k in ('gnomadg', 'gnomade', 'gnomad', 'af'):
                    if af_dict.get(k) is not None:
                        gnomad_af = float(af_dict[k])
                        break
            if gnomad_af is not None:
                break

        am_score, am_class, vep_aa = None, None, None
        gene = meta['gene_expected']
        if chosen:
            if chosen.get('gene_symbol') in expected_genes:
                gene = chosen['gene_symbol']
            if chosen.get('amino_acids') and chosen.get('protein_start'):
                vep_aa = f"{chosen['amino_acids']}@{chosen['protein_start']}"
            am_nested = chosen.get('alphamissense')
            if isinstance(am_nested, dict):
                raw_s = am_nested.get('am_pathogenicity')
                if raw_s is None:
                    raw_s = am_nested.get('am_score')
                am_score = _to_float(raw_s)
                am_class = _first_non_null(am_nested.get('am_class'))
            if am_score is None:
                raw_s = chosen.get('am_pathogenicity')
                if raw_s is None:
                    raw_s = chosen.get('am_score')
                am_score = _to_float(raw_s)
            if am_class is None:
                am_class = _first_non_null(chosen.get('am_class'))

        chrom_ucsc = 'chrM' if chrom == 'MT' else f'chr{chrom}'
        polarity_dir = (
            'ancestral->derived'
            if meta['grch38_ref_state'] == 'ancestral'
            else 'derived->ancestral'
        )
        ancient_rows.append({
            'rsid': rsid,
            'chrom_grch38': chrom_ucsc,
            'pos_grch38': rec.get('start'),
            'ref_grch38': vep_ref,
            'target_alt': target_alt,
            'grch38_ref_state': meta['grch38_ref_state'],
            'scored_direction': polarity_dir,
            'vep_aa_change': vep_aa,
            'aa_or_region': meta['aa_or_region'],
            'gene_symbol': gene,
            'am_score': am_score,
            'am_class': am_class,
            'gnomad_af': gnomad_af,
            'variant_class': meta['variant_class'],
            'selection_group': meta['selection_group'],
            'adaptive_trait': meta['adaptive_trait'],
        })

    return pd.DataFrame(ancient_rows)


# ---------------------------------------------------------------------------
# 3. Fetch Unbiased >=2-Star ClinVar Controls (1 Variant/Gene, Paired Isoform)
# ---------------------------------------------------------------------------
AM_PRED_MAP = {'B': 'likely_benign', 'A': 'ambiguous', 'P': 'likely_pathogenic'}


def _paired_am_score_and_class(am_obj):
    """Extract paired (am_score, am_class) from the same transcript index (never mixing isoforms)."""
    if isinstance(am_obj, list):
        am_obj = next((x for x in am_obj if isinstance(x, dict)), {})
    if not isinstance(am_obj, dict):
        return None, None
    scores = am_obj.get('score')
    preds = am_obj.get('pred')
    s_list = scores if isinstance(scores, list) else [scores]
    p_list = preds if isinstance(preds, list) else [preds]
    for idx, s in enumerate(s_list):
        if s is not None:
            score = float(s)
            pred_raw = p_list[idx] if idx < len(p_list) and p_list[idx] is not None else None
            if pred_raw is not None:
                am_class = AM_PRED_MAP.get(pred_raw, pred_raw)
            else:
                am_class = (
                    'likely_pathogenic'
                    if score >= 0.564
                    else ('likely_benign' if score <= 0.340 else 'ambiguous')
                )
            return score, am_class
    return None, None


def fetch_clinvar_controls(sig: str, exclude_rsids: set, size: int = 200, seed: int = 42) -> pd.DataFrame:
    """
    Coordinate-stratified sampling of >=2-star ClinVar missense controls across hg38:
      - Requires >=2-star ClinVar review status (multiple submitters, no conflicts / expert panel / guideline).
      - Requires unanimous RCV clinical significance (excludes any conflicting or VUS RCV entries).
      - Enforces at most 1 variant per gene across the genome to eliminate hotspot clustering (e.g., TTN/PTPN11).
      - Extracts paired (score, pred) from the same transcript index.
    """
    allowed_sigs = (
        {'Benign', 'Benign/Likely benign'}
        if sig == 'Benign'
        else {'Pathogenic', 'Pathogenic/Likely pathogenic'}
    )
    q = (
        f'clinvar.rcv.clinical_significance:"{sig}" '
        'AND (clinvar.rcv.review_status:"criteria provided, multiple submitters, no conflicts" '
        'OR clinvar.rcv.review_status:"reviewed by expert panel" '
        'OR clinvar.rcv.review_status:"practice guideline") '
        'AND _exists_:dbnsfp.alphamissense.score AND _exists_:dbsnp.rsid'
    )
    session = requests.Session()
    # Probe total hits to space genomic coordinate offsets evenly across the whole genome
    probe = session.get(
        'https://myvariant.info/v1/query',
        params={'q': q, 'assembly': 'hg38', 'fields': 'dbsnp.rsid', 'size': 1},
        timeout=60,
    )
    probe.raise_for_status()
    total_hits = int(probe.json().get('total', 10000))
    page_size = 500
    max_offset = max(0, min(total_hits - page_size, 9500))
    offsets = sorted(set(np.linspace(0, max_offset, 10, dtype=int).tolist()))

    candidates_by_gene = {}
    seen_rsids = set(exclude_rsids)

    for offset in offsets:
        params = {
            'q': q,
            'assembly': 'hg38',
            'fields': (
                'dbsnp.rsid,dbnsfp.genename,dbnsfp.alphamissense,'
                'gnomad_exome.af.af,clinvar.rcv.clinical_significance'
            ),
            'size': page_size,
            'from': int(offset),
            'sort': 'hg38.start',
        }
        r = session.get('https://myvariant.info/v1/query', params=params, timeout=60)
        r.raise_for_status()
        for h in r.json().get('hits', []):
            dbsnp = h.get('dbsnp', {})
            rsid = _first_non_null(dbsnp.get('rsid') if isinstance(dbsnp, dict) else None)
            if not rsid or rsid in seen_rsids:
                continue

            # Require unanimous RCV clinical significance with zero conflicting/VUS records
            rcvs = h.get('clinvar', {}).get('rcv', [])
            if isinstance(rcvs, dict):
                rcvs = [rcvs]
            sigs = {
                x.get('clinical_significance')
                for x in rcvs
                if isinstance(x, dict) and x.get('clinical_significance')
            }
            if not sigs or not sigs.issubset(allowed_sigs) or sig not in sigs:
                continue

            db = h.get('dbnsfp', {})
            if not isinstance(db, dict):
                continue
            gene = _first_non_null(db.get('genename'))
            if not gene or gene in candidates_by_gene:
                continue

            score, am_class = _paired_am_score_and_class(db.get('alphamissense'))
            if score is None:
                continue

            gn = h.get('gnomad_exome', {})
            af = (
                _to_float(gn.get('af', {}).get('af'))
                if isinstance(gn, dict) and isinstance(gn.get('af'), dict)
                else None
            )

            seen_rsids.add(rsid)
            candidates_by_gene[gene] = {
                'rsid': rsid,
                'gene_symbol': gene,
                'am_score': score,
                'am_class': am_class,
                'gnomad_af': af,
                'grch38_ref_state': 'ancestral',
                'scored_direction': 'ref->alt',
                'selection_group': f'clinvar_{sig.lower()}',
            }

    all_rows = list(candidates_by_gene.values())
    rng = np.random.default_rng(seed)
    if len(all_rows) > size:
        chosen_idx = sorted(rng.choice(len(all_rows), size=size, replace=False).tolist())
        all_rows = [all_rows[i] for i in chosen_idx]
    return pd.DataFrame(all_rows)


# ---------------------------------------------------------------------------
# Main Execution Pipeline
# ---------------------------------------------------------------------------
def main():
    panel_df = pd.read_csv(io.StringIO(ANCIENT_CSV.strip()))
    print(f"Loaded {len(panel_df)} curated ancient-DNA selected variants:")
    print(panel_df['selection_group'].value_counts().to_string())
    print()

    # Step 2: Ancient-DNA VEP + AlphaMissense
    print("Fetching GRCh38 VEP annotations & AlphaMissense scores for ancient-DNA panel...")
    ancient_df = fetch_ancient_panel(panel_df)
    ancient_df.to_csv(OUT_RESULTS / 'ancient_variants_vep_alphamissense.csv', index=False)
    display(
        ancient_df[
            [
                'rsid',
                'chrom_grch38',
                'pos_grch38',
                'ref_grch38',
                'target_alt',
                'scored_direction',
                'vep_aa_change',
                'gene_symbol',
                'selection_group',
                'am_score',
                'am_class',
            ]
        ]
    )
    print()

    # Step 3: Unbiased >=2-star ClinVar Benign & Pathogenic controls (1 per gene)
    print("Fetching >=2-star, gene-deduplicated ClinVar Benign & Pathogenic controls...")
    exclude = set(ancient_df['rsid'].dropna().tolist())
    benign_df = fetch_clinvar_controls('Benign', exclude_rsids=exclude, size=200, seed=42)
    exclude |= set(benign_df['rsid'].dropna().tolist())
    path_df = fetch_clinvar_controls('Pathogenic', exclude_rsids=exclude, size=200, seed=43)
    controls_df = pd.concat([benign_df, path_df], ignore_index=True)
    controls_df.to_csv(OUT_RESULTS / 'clinvar_controls_alphamissense.csv', index=False)
    print(
        f"Fetched {len(benign_df)} ClinVar Benign ({benign_df['gene_symbol'].nunique()} unique genes) "
        f"and {len(path_df)} ClinVar Pathogenic ({path_df['gene_symbol'].nunique()} unique genes) controls.\n"
    )

    # Step 4: Statistical Benchmark, Polarity Stratification, Mann-Whitney + BH-FDR, Balanced ROC/PR
    ancient_missense = ancient_df[
        (ancient_df['variant_class'] == 'missense') & ancient_df['am_score'].notna()
    ].copy()
    cols = [
        'rsid',
        'gene_symbol',
        'am_score',
        'am_class',
        'gnomad_af',
        'grch38_ref_state',
        'scored_direction',
        'selection_group',
    ]
    combined = pd.concat([ancient_missense[cols], controls_df[cols]], ignore_index=True)
    combined['am_score'] = combined['am_score'].astype(float)

    order = ['clinvar_benign', 'adaptive_benign', 'adaptive_tradeoff', 'clinvar_pathogenic']
    labels = {
        'clinvar_benign': 'ClinVar Benign',
        'adaptive_benign': 'Ancient Benign Sweep',
        'adaptive_tradeoff': 'Ancient Trade-off',
        'clinvar_pathogenic': 'ClinVar Pathogenic',
    }
    palette = {
        'clinvar_benign': '#2E86AB',
        'adaptive_benign': '#2A9D8F',
        'adaptive_tradeoff': '#E9C46A',
        'clinvar_pathogenic': '#E76F51',
    }

    # 4a. Group summary statistics (including polarity-stratified sub-rows for adaptive_benign)
    summary_specs = [
        ('clinvar_benign', labels['clinvar_benign'], combined['selection_group'] == 'clinvar_benign'),
        ('adaptive_benign', labels['adaptive_benign'] + ' (All)', combined['selection_group'] == 'adaptive_benign'),
        (
            'adaptive_benign_anc_ref',
            '  └─ Ancient Benign (ancestral->derived)',
            (combined['selection_group'] == 'adaptive_benign') & (combined['grch38_ref_state'] == 'ancestral'),
        ),
        (
            'adaptive_benign_der_ref',
            '  └─ Ancient Benign (derived->ancestral)',
            (combined['selection_group'] == 'adaptive_benign') & (combined['grch38_ref_state'] == 'derived'),
        ),
        ('adaptive_tradeoff', labels['adaptive_tradeoff'], combined['selection_group'] == 'adaptive_tradeoff'),
        ('clinvar_pathogenic', labels['clinvar_pathogenic'], combined['selection_group'] == 'clinvar_pathogenic'),
    ]
    summary_rows = []
    for g_key, g_label, mask in summary_specs:
        v = combined.loc[mask, 'am_score'].to_numpy()
        lo, hi = boot_ci(v, np.median)
        k_path = int((v >= 0.564).sum())
        fp_lo, fp_hi = wilson_ci(k_path, len(v))
        summary_rows.append({
            'group': g_key,
            'label': g_label,
            'n': len(v),
            'median': float(np.median(v)) if len(v) else np.nan,
            'ci95_low': lo,
            'ci95_high': hi,
            'mean': float(np.mean(v)) if len(v) else np.nan,
            'frac_ge_0.564': float(k_path / len(v)) if len(v) else np.nan,
            'frac_ge_0.564_wilson_low': fp_lo,
            'frac_ge_0.564_wilson_high': fp_hi,
        })
    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(OUT_RESULTS / 'group_summary_stats.csv', index=False)
    print("Group Summary Statistics:")
    display(summary_df)
    print()

    # 4b. Pairwise Mann-Whitney U tests with Benjamini-Hochberg FDR correction
    comparisons = [
        (
            'Ancient Benign (All) vs. ClinVar Benign',
            combined['selection_group'] == 'adaptive_benign',
            combined['selection_group'] == 'clinvar_benign',
        ),
        (
            'Ancient Benign (ancestral->derived) vs. ClinVar Benign',
            (combined['selection_group'] == 'adaptive_benign') & (combined['grch38_ref_state'] == 'ancestral'),
            combined['selection_group'] == 'clinvar_benign',
        ),
        (
            'Ancient Benign (ancestral->derived) vs. (derived->ancestral)',
            (combined['selection_group'] == 'adaptive_benign') & (combined['grch38_ref_state'] == 'ancestral'),
            (combined['selection_group'] == 'adaptive_benign') & (combined['grch38_ref_state'] == 'derived'),
        ),
        (
            'Ancient Trade-off vs. ClinVar Benign',
            combined['selection_group'] == 'adaptive_tradeoff',
            combined['selection_group'] == 'clinvar_benign',
        ),
        (
            'Ancient Trade-off vs. Ancient Benign (All)',
            combined['selection_group'] == 'adaptive_tradeoff',
            combined['selection_group'] == 'adaptive_benign',
        ),
        (
            'ClinVar Pathogenic vs. ClinVar Benign',
            combined['selection_group'] == 'clinvar_pathogenic',
            combined['selection_group'] == 'clinvar_benign',
        ),
        (
            'ClinVar Pathogenic vs. Ancient Benign (All)',
            combined['selection_group'] == 'clinvar_pathogenic',
            combined['selection_group'] == 'adaptive_benign',
        ),
        (
            'ClinVar Pathogenic vs. Ancient Trade-off',
            combined['selection_group'] == 'clinvar_pathogenic',
            combined['selection_group'] == 'adaptive_tradeoff',
        ),
    ]
    mw_rows = []
    for comp_name, m1, m2 in comparisons:
        v1 = combined.loc[m1, 'am_score'].to_numpy()
        v2 = combined.loc[m2, 'am_score'].to_numpy()
        res = stats.mannwhitneyu(v1, v2, alternative='two-sided')
        r_rb = (2.0 * res.statistic) / (len(v1) * len(v2)) - 1.0
        mw_rows.append({
            'comparison': comp_name,
            'n_1': len(v1),
            'n_2': len(v2),
            'median_diff': float(np.median(v1) - np.median(v2)),
            'u_statistic': float(res.statistic),
            'rank_biserial_r': float(r_rb),
            'p_value': float(res.pvalue),
        })
    mw_df = pd.DataFrame(mw_rows)
    mw_df['q_value_bh'] = stats.false_discovery_control(mw_df['p_value'].to_numpy(), method='bh')
    mw_df['significant_fdr_0.05'] = mw_df['q_value_bh'] < 0.05
    mw_df.to_csv(OUT_RESULTS / 'mannwhitney_bh_fdr.csv', index=False)
    print("Pairwise Mann-Whitney U Tests (BH-FDR):")
    display(mw_df)
    print()

    # 4c. ROC & Prevalence-Calibrated (1:1 Balanced) Precision-Recall Benchmarking
    pos_mask = combined['selection_group'] == 'clinvar_pathogenic'
    benchmarks = [
        (
            'Baseline: Pathogenic vs. ClinVar Benign',
            combined['selection_group'] == 'clinvar_benign',
            '#2E86AB',
        ),
        (
            'Stress-Test (All): Pathogenic vs. Ancient Benign',
            combined['selection_group'] == 'adaptive_benign',
            '#2A9D8F',
        ),
        (
            'Stress-Test (anc->der): Pathogenic vs. Ancient Benign (anc REF)',
            (combined['selection_group'] == 'adaptive_benign') & (combined['grch38_ref_state'] == 'ancestral'),
            '#1B4332',
        ),
        (
            'Trade-off: Pathogenic vs. Ancient Trade-off Alleles',
            combined['selection_group'] == 'adaptive_tradeoff',
            '#E9C46A',
        ),
    ]
    bench_rows = []
    curve_data = []
    for name, neg_mask, color in benchmarks:
        sub = combined[pos_mask | neg_mask]
        y_true = (sub['selection_group'] == 'clinvar_pathogenic').astype(int).to_numpy()
        y_score = sub['am_score'].to_numpy()
        weights = balanced_weights(y_true)

        auroc = float(roc_auc_score(y_true, y_score))
        # 1:1 prevalence-standardized AUPRC (random baseline = 0.500 across all sample sizes)
        auprc_bal = float(average_precision_score(y_true, y_score, sample_weight=weights))
        auroc_lo, auroc_hi = boot_metric_ci(y_true, y_score, roc_auc_score, weighted=False)
        auprc_lo, auprc_hi = boot_metric_ci(y_true, y_score, average_precision_score, weighted=True)

        fpr, tpr, _ = roc_curve(y_true, y_score)
        prec, rec, _ = precision_recall_curve(y_true, y_score, sample_weight=weights)
        bench_rows.append({
            'benchmark': name,
            'n_pos': int(y_true.sum()),
            'n_neg': int((y_true == 0).sum()),
            'auroc': auroc,
            'auroc_ci95_low': auroc_lo,
            'auroc_ci95_high': auroc_hi,
            'auprc_balanced_1to1': auprc_bal,
            'auprc_bal_ci95_low': auprc_lo,
            'auprc_bal_ci95_high': auprc_hi,
        })
        curve_data.append((name, color, fpr, tpr, auroc, rec, prec, auprc_bal))

    bench_df = pd.DataFrame(bench_rows)
    bench_df.to_csv(OUT_RESULTS / 'roc_pr_benchmarks.csv', index=False)
    print("ROC & 1:1 Prevalence-Calibrated PR Benchmarks:")
    display(bench_df)
    print()

    # -----------------------------------------------------------------------
    # Publication Figures (300 DPI)
    # -----------------------------------------------------------------------
    sns.set_theme(style='whitegrid', context='talk')

    # Figure 1: Score distributions across ClinVar controls & ancient-DNA sweeps
    fig, ax = plt.subplots(figsize=(11.8, 6.4))
    sns.violinplot(
        data=combined,
        x='selection_group',
        y='am_score',
        order=order,
        hue='selection_group',
        palette=palette,
        inner=None,
        cut=0,
        alpha=0.35,
        legend=False,
        ax=ax,
    )
    # Distinguish ancestral->derived vs derived->ancestral points
    non_der = combined[combined['grch38_ref_state'] != 'derived']
    der_only = combined[combined['grch38_ref_state'] == 'derived']
    sns.stripplot(
        data=non_der,
        x='selection_group',
        y='am_score',
        order=order,
        hue='selection_group',
        palette=palette,
        size=5.5,
        alpha=0.85,
        jitter=0.20,
        legend=False,
        ax=ax,
    )
    if not der_only.empty:
        sns.stripplot(
            data=der_only,
            x='selection_group',
            y='am_score',
            order=order,
            color='#264653',
            marker='D',
            size=7,
            edgecolor='white',
            linewidth=0.8,
            jitter=0.14,
            legend=False,
            ax=ax,
        )
    ax.axhline(0.564, color='#C1121F', ls='--', lw=1.6, label='Likely Pathogenic (0.564)')
    ax.axhline(0.340, color='#1D3557', ls=':', lw=1.6, label='Likely Benign (0.340)')
    if not der_only.empty:
        ax.scatter([], [], color='#264653', marker='D', s=45, label='GRCh38 Derived REF (reversion scored)')
    ax.set_xticks(range(4))
    ax.set_xticklabels([labels[g] for g in order], fontsize=11)
    ax.set_xlabel('')
    ax.set_ylabel('AlphaMissense Pathogenicity Score')
    ax.set_ylim(-0.03, 1.05)
    ax.set_title(
        'AlphaMissense Calibration: Positively Selected Ancient-DNA Alleles vs. ClinVar Controls',
        fontsize=13.5,
        pad=12,
    )
    ax.legend(loc='upper left', fontsize=9.5)
    plt.tight_layout()
    plt.savefig(OUT_FIGURES / 'fig1_score_distributions.png', dpi=300, bbox_inches='tight')
    if IN_NOTEBOOK:
        plt.show()
    plt.close(fig)

    # Figure 2: ROC & 1:1 Prevalence-Calibrated Precision-Recall curves
    fig, (ax_roc, ax_pr) = plt.subplots(1, 2, figsize=(14.2, 6.0))
    for name, color, fpr, tpr, auroc, rec, prec, auprc_bal in curve_data:
        short = name.split(':')[0]
        ls = '-.' if 'anc->der' in short else '-'
        ax_roc.plot(fpr, tpr, color=color, ls=ls, lw=2.3, label=f'{short} (AUROC = {auroc:.3f})')
        ax_pr.plot(rec, prec, color=color, ls=ls, lw=2.3, label=f'{short} (Bal. AUPRC = {auprc_bal:.3f})')

    ax_roc.plot([0, 1], [0, 1], color='gray', ls='--', lw=1.2, label='Random (0.500)')
    ax_roc.set_xlim(-0.02, 1.02)
    ax_roc.set_ylim(-0.02, 1.04)
    ax_roc.set_xlabel('False Positive Rate')
    ax_roc.set_ylabel('True Positive Rate')
    ax_roc.set_title('ROC Curve: Clinical vs. Evolutionary Stress-Test', fontsize=13.5, pad=10)
    ax_roc.legend(loc='lower right', fontsize=9)

    ax_pr.axhline(0.50, color='gray', ls='--', lw=1.2, label='1:1 Random Baseline (0.500)')
    ax_pr.set_xlim(-0.02, 1.02)
    ax_pr.set_ylim(-0.02, 1.04)
    ax_pr.set_xlabel('Recall')
    ax_pr.set_ylabel('Prevalence-Standardized Precision (1:1)')
    ax_pr.set_title('Balanced Precision-Recall Curve (1:1 Prior)', fontsize=13.5, pad=10)
    ax_pr.legend(loc='lower left', fontsize=9)

    plt.tight_layout()
    plt.savefig(OUT_FIGURES / 'fig2_roc_pr_curves.png', dpi=300, bbox_inches='tight')
    if IN_NOTEBOOK:
        plt.show()
    plt.close(fig)

    # Figure 3: Per-variant lollipop plot (annotating ancestral->derived vs derived->ancestral)
    df_p = ancient_missense.sort_values('am_score', ascending=True).copy()
    pol_suffix = np.where(df_p['grch38_ref_state'] == 'derived', ' [rev]', '')
    df_p['label'] = df_p['gene_symbol'].fillna('?') + ' (' + df_p['rsid'] + ')' + pol_suffix
    fig, ax = plt.subplots(figsize=(11.5, max(5.8, 0.44 * len(df_p))))
    cols_p = [palette[g] for g in df_p['selection_group']]
    ax.hlines(y=df_p['label'], xmin=0, xmax=df_p['am_score'], color=cols_p, lw=2.5, alpha=0.8)
    anc_mask = df_p['grch38_ref_state'] != 'derived'
    ax.scatter(
        df_p.loc[anc_mask, 'am_score'],
        df_p.loc[anc_mask, 'label'],
        color=[palette[g] for g in df_p.loc[anc_mask, 'selection_group']],
        marker='o',
        s=85,
        zorder=3,
    )
    if (~anc_mask).any():
        ax.scatter(
            df_p.loc[~anc_mask, 'am_score'],
            df_p.loc[~anc_mask, 'label'],
            color=[palette[g] for g in df_p.loc[~anc_mask, 'selection_group']],
            marker='D',
            edgecolor='#264653',
            linewidth=1.2,
            s=80,
            zorder=4,
        )
    ax.axvline(0.564, color='#C1121F', ls='--', lw=1.4)
    ax.axvline(0.340, color='#1D3557', ls=':', lw=1.4)
    legend_handles = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor=palette['adaptive_benign'], markersize=9, label='Ancient Benign (ancestral->derived)'),
        Line2D([0], [0], marker='D', color='w', markerfacecolor=palette['adaptive_benign'], markeredgecolor='#264653', markersize=8, label='Ancient Benign [rev] (derived->ancestral)'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=palette['adaptive_tradeoff'], markersize=9, label='Ancient Trade-off (ancestral->derived)'),
        Line2D([0], [0], color='#C1121F', ls='--', lw=1.4, label='Likely Pathogenic (0.564)'),
        Line2D([0], [0], color='#1D3557', ls=':', lw=1.4, label='Likely Benign (0.340)'),
    ]
    ax.set_xlim(0, 1.04)
    ax.set_xlabel('AlphaMissense Score')
    ax.set_ylabel('')
    ax.set_title(
        'Per-Locus AlphaMissense Profile Across Ancient-DNA\nPositively Selected Missense Alleles',
        fontsize=14,
        pad=12,
    )
    ax.legend(handles=legend_handles, loc='lower right', fontsize=9.5)
    plt.tight_layout()
    plt.savefig(OUT_FIGURES / 'fig3_ancient_variant_lollipop.png', dpi=300, bbox_inches='tight')
    if IN_NOTEBOOK:
        plt.show()
    plt.close(fig)

    # 4d. Export summary_metrics.md for GitHub / CV reporting
    top_ancient = (
        ancient_missense[
            [
                'rsid',
                'gene_symbol',
                'selection_group',
                'scored_direction',
                'vep_aa_change',
                'am_score',
                'am_class',
                'adaptive_trait',
            ]
        ]
        .sort_values('am_score', ascending=False)
        .reset_index(drop=True)
    )
    n_unscored_start_lost = int(
        ((ancient_df['variant_class'] == 'missense') & ancient_df['am_score'].isna()).sum()
    )
    md_lines = [
        '# Track B Summary Metrics: AlphaMissense Benchmarking on Ancient-DNA Positively Selected Variants',
        '',
        '## Dataset Overview',
        (
            f"- **Curated ancient-DNA panel:** {len(ancient_df)} primary GRCh38 variants "
            f"({len(ancient_missense)} AlphaMissense-scored missense "
            f"[{(ancient_missense['grch38_ref_state'] == 'ancestral').sum()} `ancestral->derived`, "
            f"{(ancient_missense['grch38_ref_state'] == 'derived').sum()} `derived->ancestral` GRCh38 reference], "
            f"{(ancient_df['variant_class'] == 'regulatory').sum()} non-coding regulatory, "
            f"{n_unscored_start_lost} unscored start-lost variant `rs2228570`)."
        ),
        (
            f"- **ClinVar >=2-star controls (MyVariant.info hg38, 1 variant/gene):** "
            f"{len(benign_df)} Benign ({benign_df['gene_symbol'].nunique()} genes), "
            f"{len(path_df)} Pathogenic ({path_df['gene_symbol'].nunique()} genes)."
        ),
        '',
        '## Group Score Distributions (5,000-Resample Bootstrap 95% CIs & Wilson Binomial CIs)',
        summary_df[
            [
                'label',
                'n',
                'median',
                'ci95_low',
                'ci95_high',
                'mean',
                'frac_ge_0.564',
                'frac_ge_0.564_wilson_low',
                'frac_ge_0.564_wilson_high',
            ]
        ].to_markdown(index=False, floatfmt='.4f'),
        '',
        '## Pairwise Mann-Whitney U Tests (Benjamini-Hochberg FDR)',
        mw_df.to_markdown(index=False, floatfmt='.4g'),
        '',
        '## ROC & 1:1 Prevalence-Standardized Precision-Recall Benchmarks (5,000-Resample Stratified Bootstrap 95% CIs)',
        bench_df.to_markdown(index=False, floatfmt='.4f'),
        '',
        '## Per-Locus Ancient-DNA Missense Scores',
        top_ancient.to_markdown(index=False, floatfmt='.4f'),
        '',
        '## Exported Artifacts',
        '- `results/ancient_variants_vep_alphamissense.csv`',
        '- `results/clinvar_controls_alphamissense.csv`',
        '- `results/group_summary_stats.csv`',
        '- `results/mannwhitney_bh_fdr.csv`',
        '- `results/roc_pr_benchmarks.csv`',
        '- `results/summary_metrics.md`',
        '- `figures/fig1_score_distributions.png` (300 DPI)',
        '- `figures/fig2_roc_pr_curves.png` (300 DPI)',
        '- `figures/fig3_ancient_variant_lollipop.png` (300 DPI)',
        '',
    ]
    (OUT_RESULTS / 'summary_metrics.md').write_text('\n'.join(md_lines), encoding='utf-8')
    print("Saved results/summary_metrics.md and all 3 publication figures (300 DPI).")

    # -----------------------------------------------------------------------
    # 5. Optional Part 2: Live Google DeepMind AlphaGenome Regulatory Scoring
    # -----------------------------------------------------------------------
    api_key = None
    try:
        from google.colab import userdata  # type: ignore

        api_key = userdata.get('ALPHA_GENOME_API_KEY')
    except Exception:
        api_key = os.environ.get('ALPHA_GENOME_API_KEY')

    if api_key:
        try:
            from alphagenome.data import genome
            from alphagenome.models import dna_client, variant_scorers
        except ImportError as exc:
            raise RuntimeError(
                "ALPHA_GENOME_API_KEY is set, but 'alphagenome' is not installed. "
                "Install it via: pip install alphagenome"
            ) from exc

        client = dna_client.create(api_key)
        scorers = list(variant_scorers.RECOMMENDED_VARIANT_SCORERS.values())
        reg_df = ancient_df[ancient_df['variant_class'] == 'regulatory'].copy()
        reg_rows = []
        for _, row in reg_df.iterrows():
            if pd.isna(row['pos_grch38']):
                continue
            v = genome.Variant(
                chromosome=str(row['chrom_grch38']),
                position=int(row['pos_grch38']),
                reference_bases=str(row['ref_grch38']),
                alternate_bases=str(row['target_alt']),
            )
            interval = v.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
            sc = client.score_variant(interval=interval, variant=v, variant_scorers=scorers)
            tidy = variant_scorers.tidy_scores(sc)
            use_quantile = (
                'quantile_score' in tidy.columns and tidy['quantile_score'].notna().any()
            )
            rank_col = 'quantile_score' if use_quantile else 'raw_score'
            valid = tidy.dropna(subset=[rank_col])
            if valid.empty:
                continue
            idx = valid[rank_col].abs().idxmax()
            reg_rows.append({
                'rsid': row['rsid'],
                'gene': row['gene_symbol'],
                'chrom_grch38': row['chrom_grch38'],
                'pos_grch38': int(row['pos_grch38']),
                'ref_grch38': row['ref_grch38'],
                'target_alt': row['target_alt'],
                'scored_direction': row['scored_direction'],
                'ranking_metric': rank_col,
                'top_quantile_score': (
                    float(valid.loc[idx, 'quantile_score'])
                    if 'quantile_score' in valid.columns and pd.notna(valid.loc[idx, 'quantile_score'])
                    else None
                ),
                'raw_score_at_top': (
                    float(valid.loc[idx, 'raw_score'])
                    if 'raw_score' in valid.columns and pd.notna(valid.loc[idx, 'raw_score'])
                    else None
                ),
                'top_track': valid.loc[idx, 'track_name'] if 'track_name' in valid.columns else None,
            })
        ag_df = pd.DataFrame(reg_rows)
        ag_df.to_csv(OUT_RESULTS / 'alphagenome_regulatory_scores.csv', index=False)
        display(ag_df)
    else:
        print(
            "Tip: export ALPHA_GENOME_API_KEY='...' (or set in Colab Secrets) "
            "and `pip install alphagenome` to run Part 2 live regulatory scoring."
        )


if __name__ == '__main__':
    main()
