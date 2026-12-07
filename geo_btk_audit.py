"""Four-cohort (N = 199 samples) human B-cell malignancy bulk RNA-seq audit vs. CellGemma BTK predictions.

Cohorts:
  1. GSE136634 (n = 124): Primary human CLL clinical trial CD19+ PBMC & lymph node core biopsies pre- vs. on-acalabrutinib (paired patients).
  2. GSE312595 (Dec 2026; n = 18): KARPAS 1718 (MZL, #1 DepMap BTK-dep line) & REC-1 (MCL) treated with zanubrutinib vs. BGB-16673 (clinical BTK PROTAC degrader).
  3. GSE344915 (Sep 2026; n = 45): TMD8 ABC-DLBCL in vitro (6h/24h) & in vivo CDX (2h/8h) treated with acalabrutinib, capivasertib, and combo.
  4. GSE326347 (Sep 2026; n = 12): Z-138 MCL WT (Scramble) vs. SMARCA2-shRNA (BTKi-resistant) +/- ibrutinib.
"""

import csv
import gzip
import io
import math
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, wilcoxon

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# 44-gene panel covering CellGemma predictions, canonical BCR/NF-kB targets, survival, interferon, and SMARCA2/TENT5C resistance
GENE_ENSG = {
    "BTK":     "ENSG00000010671",
    "SYK":     "ENSG00000165025",
    "LYN":     "ENSG00000254087",
    "BLK":     "ENSG00000136573",
    "PLCG2":   "ENSG00000197943",
    "CD79A":   "ENSG00000105369",
    "CD79B":   "ENSG00000007312",
    "CXCR4":   "ENSG00000121966",
    "CCL3":    "ENSG00000277632",
    "CCL4":    "ENSG00000275302",
    "CD69":    "ENSG00000110848",
    "CD83":    "ENSG00000112149",
    "EGR1":    "ENSG00000120738",
    "DUSP2":   "ENSG00000158050",
    "NFKBIA":  "ENSG00000100906",
    "NFKB1":   "ENSG00000109320",
    "NFKB2":   "ENSG00000077150",
    "RELB":    "ENSG00000104856",
    "NFKBIZ":  "ENSG00000144802",
    "RELA":    "ENSG00000173039",
    "PAX5":    "ENSG00000196092",
    "POU2AF1": "ENSG00000110777",
    "IRF4":    "ENSG00000137265",
    "IRF8":    "ENSG00000140968",
    "MYC":     "ENSG00000136997",
    "MKI67":   "ENSG00000148773",
    "CCND2":   "ENSG00000118971",
    "BCL2":    "ENSG00000171791",
    "MCL1":    "ENSG00000143384",
    "BCL2L1":  "ENSG00000171552",
    "BBC3":    "ENSG00000105327",
    "ISG15":   "ENSG00000187608",
    "STAT1":   "ENSG00000115415",
    "IFIT1":   "ENSG00000185745",
    "MX1":     "ENSG00000157601",
    "OAS2":    "ENSG00000111335",
    "IFITM1":  "ENSG00000185885",
    "TXNIP":   "ENSG00000265972",
    "DDIT4":   "ENSG00000168209",
    "BTG2":    "ENSG00000159388",
    "LGALS1":  "ENSG00000100097",
    "CXCL13":  "ENSG00000156234",
    "SMARCA2": "ENSG00000080503",
    "TENT5C":  "ENSG00000183508",
}
ENSG_TO_GENE = {v: k for k, v in GENE_ENSG.items()}


def fetch_cached(url: str, filename: str) -> Path:
    p = CACHE_DIR / filename
    if not p.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-btk/1.0"})
        with urllib.request.urlopen(req, timeout=90) as r:
            p.write_bytes(r.read())
    return p


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    order = np.argsort(pvals)
    q = np.empty(n, dtype=float)
    running = 1.0
    for rank_rev in range(n - 1, -1, -1):
        idx = order[rank_rev]
        rank = rank_rev + 1
        val = min(running, pvals[idx] * n / rank)
        q[idx] = min(1.0, val)
        running = q[idx]
    return q.tolist()


def counts_to_log2cpm(df: pd.DataFrame) -> pd.DataFrame:
    # df indexed by gene symbol, numeric sample columns
    totals = df.sum(axis=0).replace(0, np.nan)
    cpm = df.div(totals, axis=1) * 1e6
    return np.log2(cpm + 1.0)


def run_unpaired_contrast(expr: pd.DataFrame, cohort: str, contrast: str, ctrl_cols: list[str], trt_cols: list[str]) -> list[dict]:
    rows = []
    pvals = []
    for gene in GENE_ENSG:
        if gene not in expr.index:
            continue
        x = expr.loc[gene, ctrl_cols].astype(float).values
        y = expr.loc[gene, trt_cols].astype(float).values
        m_ctrl = float(np.mean(x))
        m_trt = float(np.mean(y))
        lfc = m_trt - m_ctrl
        try:
            _, p = mannwhitneyu(y, x, alternative="two-sided", method="exact")
            p = float(p)
        except Exception:
            _, p = mannwhitneyu(y, x, alternative="two-sided")
            p = float(p)
        rows.append({
            "cohort": cohort,
            "contrast": contrast,
            "gene": gene,
            "n_ctrl": len(ctrl_cols),
            "n_trt": len(trt_cols),
            "test_type": "mannwhitneyu",
            "ctrl_mean_log2": round(m_ctrl, 4),
            "trt_mean_log2": round(m_trt, 4),
            "log2fc": round(lfc, 4),
            "p_value": p,
        })
        pvals.append(p)
    qs = bh_fdr(pvals)
    for r, q in zip(rows, qs):
        r["q_value"] = round(q, 6)
        r["p_value"] = round(r["p_value"], 6)
    return rows


def run_paired_contrast(expr: pd.DataFrame, cohort: str, contrast: str, pairs: list[tuple[str, str]]) -> list[dict]:
    rows = []
    pvals = []
    ctrl_cols = [p[0] for p in pairs]
    trt_cols = [p[1] for p in pairs]
    for gene in GENE_ENSG:
        if gene not in expr.index:
            continue
        x = expr.loc[gene, ctrl_cols].astype(float).values
        y = expr.loc[gene, trt_cols].astype(float).values
        diff = y - x
        m_ctrl = float(np.mean(x))
        m_trt = float(np.mean(y))
        lfc = float(np.mean(diff))
        if np.allclose(diff, 0.0):
            p = 1.0
        else:
            try:
                _, p = wilcoxon(diff, alternative="two-sided", zero_method="wilcox")
                p = float(p)
            except Exception:
                p = 1.0
        rows.append({
            "cohort": cohort,
            "contrast": contrast,
            "gene": gene,
            "n_ctrl": len(pairs),
            "n_trt": len(pairs),
            "test_type": "wilcoxon_paired",
            "ctrl_mean_log2": round(m_ctrl, 4),
            "trt_mean_log2": round(m_trt, 4),
            "log2fc": round(lfc, 4),
            "p_value": p,
        })
        pvals.append(p)
    qs = bh_fdr(pvals)
    for r, q in zip(rows, qs):
        r["q_value"] = round(q, 6)
        r["p_value"] = round(r["p_value"], 6)
    return rows


def load_gse136634():
    p = fetch_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136634/suppl/GSE136634_Gene_count_matrix.txt.gz",
        "GSE136634_Gene_count_matrix.txt.gz",
    )
    df = pd.read_csv(io.BytesIO(gzip.decompress(p.read_bytes())), sep="\t")
    ensg_col = df["gene"].astype(str).str.split(".").str[0]
    sample_cols = [c for c in df.columns if c != "gene"]
    # Compute library totals on ALL genes before subsetting to panel
    totals = df[sample_cols].sum(axis=0)
    mask = ensg_col.isin(ENSG_TO_GENE)
    sub = df.loc[mask, sample_cols].copy()
    sub["symbol"] = ensg_col[mask].map(ENSG_TO_GENE).values
    sub = sub.groupby("symbol")[sample_cols].sum()
    cpm = sub.div(totals, axis=1) * 1e6
    expr = np.log2(cpm + 1.0)

    # Parse sample naming: e.g. ACP01-BID-Pre, ACP01-BID-D4, ACP02-QD-Pre-PB, ACP02-QD-C1-PB, ACP02-QD-C6-PB
    ln_pre, ln_on = {}, {}
    pb_pre, pb_c1, pb_c6 = {}, {}, {}
    for col in sample_cols:
        parts = col.split("-")
        pt = parts[0]
        if col.endswith("-PB"):
            tp = parts[2]
            if tp == "Pre":
                pb_pre[pt] = col
            elif tp == "C1":
                pb_c1[pt] = col
            elif tp == "C6":
                pb_c6[pt] = col
        else:
            tp = parts[2]
            if tp == "Pre":
                ln_pre[pt] = col
            elif tp in ("D3", "D4", "D5"):
                ln_on[pt] = col

    ln_pairs = [(ln_pre[pt], ln_on[pt]) for pt in sorted(set(ln_pre) & set(ln_on))]
    pb_c1_pairs = [(pb_pre[pt], pb_c1[pt]) for pt in sorted(set(pb_pre) & set(pb_c1))]
    pb_c6_pairs = [(pb_pre[pt], pb_c6[pt]) for pt in sorted(set(pb_pre) & set(pb_c6))]
    print(f"GSE136634 (Primary human CLL, n={len(sample_cols)}): LN paired={len(ln_pairs)}, PBMC C1 paired={len(pb_c1_pairs)}, PBMC C6 paired={len(pb_c6_pairs)}")

    rows = []
    rows += run_paired_contrast(expr, "GSE136634", "CLL_LN_Acala_D3to5_vs_Pre", ln_pairs)
    rows += run_paired_contrast(expr, "GSE136634", "CLL_PBMC_Acala_C1_vs_Pre", pb_c1_pairs)
    rows += run_paired_contrast(expr, "GSE136634", "CLL_PBMC_Acala_C6_vs_Pre", pb_c6_pairs)
    return rows


def load_gse312595():
    p = fetch_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE312nnn/GSE312595/suppl/GSE312595_rsem.merged.gene_counts.tsv.gz",
        "GSE312595_rsem.merged.gene_counts.tsv.gz",
    )
    df = pd.read_csv(io.BytesIO(gzip.decompress(p.read_bytes())), sep="\t")
    df["ensg"] = df["gene_id"].astype(str).str.split(".").str[0]
    sample_cols = [c for c in df.columns if c not in ("gene_id", "transcript_id(s)", "ensg")]
    totals = df[sample_cols].sum(axis=0)
    sub = df[df["ensg"].isin(ENSG_TO_GENE)].copy()
    sub["symbol"] = sub["ensg"].map(ENSG_TO_GENE)
    sub = sub.groupby("symbol")[sample_cols].sum()
    expr = np.log2(sub.div(totals, axis=1) * 1e6 + 1.0)

    # Verified sample mapping from GSE312595 series matrix:
    # KP1..3 = K1718 DMSO; KB21..23 = K1718 Zanubrutinib; KTK1,KTK23,KTK3 = K1718 BGB-16673
    # RP1..3 = REC1 DMSO;  RB21..23 = REC1 Zanubrutinib;  RTK1..3 = REC1 BGB-16673
    kp = ["KP1", "KP2", "KP3"]
    kb = ["KB21", "KB22", "KB23"]
    ktk = ["KTK1", "KTK23", "KTK3"]
    rp = ["RP1", "RP2", "RP3"]
    rb = ["RB21", "RB22", "RB23"]
    rtk = ["RTK1", "RTK2", "RTK3"]
    print(f"GSE312595 (Dec 2026 MZL K1718 & MCL REC1, n={len(sample_cols)}): Zanu & BGB-16673 PROTAC")

    rows = []
    rows += run_unpaired_contrast(expr, "GSE312595", "K1718_MZL_Zanubrutinib_vs_DMSO", kp, kb)
    rows += run_unpaired_contrast(expr, "GSE312595", "K1718_MZL_BGB16673_PROTAC_vs_DMSO", kp, ktk)
    rows += run_unpaired_contrast(expr, "GSE312595", "K1718_MZL_BGB16673_vs_Zanubrutinib", kb, ktk)
    rows += run_unpaired_contrast(expr, "GSE312595", "REC1_MCL_Zanubrutinib_vs_DMSO", rp, rb)
    rows += run_unpaired_contrast(expr, "GSE312595", "REC1_MCL_BGB16673_PROTAC_vs_DMSO", rp, rtk)
    rows += run_unpaired_contrast(expr, "GSE312595", "REC1_MCL_BGB16673_vs_Zanubrutinib", rb, rtk)
    # Pooled across both lines (n=6 vs 6) for statistical power check
    rows += run_unpaired_contrast(expr, "GSE312595", "Pooled_K1718_REC1_Zanu_vs_DMSO", kp + rp, kb + rb)
    rows += run_unpaired_contrast(expr, "GSE312595", "Pooled_K1718_REC1_BGB16673_vs_DMSO", kp + rp, ktk + rtk)
    return rows


def load_gse344915():
    p_iv = fetch_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE344nnn/GSE344915/suppl/GSE344915_in_vitro_integer_counts.csv.gz",
        "GSE344915_in_vitro_integer_counts.csv.gz",
    )
    p_cdx = fetch_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE344nnn/GSE344915/suppl/GSE344915_in_vivo_integer_counts.csv.gz",
        "GSE344915_in_vivo_integer_counts.csv.gz",
    )
    rows = []

    df_iv = pd.read_csv(io.BytesIO(gzip.decompress(p_iv.read_bytes())))
    gene_col = df_iv.columns[0]
    df_iv = df_iv.rename(columns={gene_col: "symbol"})
    scols_iv = [c for c in df_iv.columns if c != "symbol"]
    totals_iv = df_iv[scols_iv].sum(axis=0)
    sub_iv = df_iv[df_iv["symbol"].isin(GENE_ENSG)].groupby("symbol")[scols_iv].sum()
    expr_iv = np.log2(sub_iv.div(totals_iv, axis=1) * 1e6 + 1.0)

    # AZ9269 = Acalabrutinib, AZ2302 = Capivasertib
    dmso_6 = ["DMSO_6h_a", "DMSO_6h_b", "DMSO_6h_c"]
    acala_6 = ["AZ9269_100nM_6h_a", "AZ9269_100nM_6h_b", "AZ9269_100nM_6h_c"]
    capiva_6 = ["AZ2302_1uM_6h_a", "AZ2302_1uM_6h_b", "AZ2302_1uM_6h_c"]
    combo_6 = ["AZ2302_AZ9269_6h_a", "AZ2302_AZ9269_6h_b", "AZ2302_AZ9269_6h_c"]

    dmso_24 = ["DMSO_24h_a", "DMSO_24h_b", "DMSO_24h_c"]
    acala_24 = ["AZ9269_100nM_24h_a", "AZ9269_100nM_24h_b", "AZ9269_100nM_24h_c"]
    capiva_24 = ["AZ2302_1uM_24h_a", "AZ2302_1uM_24h_b", "AZ2302_1uM_24h_c"]
    combo_24 = ["AZ2302_AZ9269_24h_a", "AZ2302_AZ9269_24h_b", "AZ2302_AZ9269_24h_c"]

    rows += run_unpaired_contrast(expr_iv, "GSE344915", "TMD8_InVitro_Acala_24h_vs_DMSO", dmso_24, acala_24)
    rows += run_unpaired_contrast(expr_iv, "GSE344915", "TMD8_InVitro_Capiva_24h_vs_DMSO", dmso_24, capiva_24)
    rows += run_unpaired_contrast(expr_iv, "GSE344915", "TMD8_InVitro_Combo_24h_vs_DMSO", dmso_24, combo_24)
    rows += run_unpaired_contrast(expr_iv, "GSE344915", "TMD8_InVitro_Acala_6h24h_vs_DMSO", dmso_6 + dmso_24, acala_6 + acala_24)
    rows += run_unpaired_contrast(expr_iv, "GSE344915", "TMD8_InVitro_Capiva_6h24h_vs_DMSO", dmso_6 + dmso_24, capiva_6 + capiva_24)
    rows += run_unpaired_contrast(expr_iv, "GSE344915", "TMD8_InVitro_Combo_6h24h_vs_DMSO", dmso_6 + dmso_24, combo_6 + combo_24)

    df_cdx = pd.read_csv(io.BytesIO(gzip.decompress(p_cdx.read_bytes())))
    gene_col2 = df_cdx.columns[0]
    df_cdx = df_cdx.rename(columns={gene_col2: "symbol"})
    scols_cdx = [c for c in df_cdx.columns if c != "symbol"]
    totals_cdx = df_cdx[scols_cdx].sum(axis=0)
    sub_cdx = df_cdx[df_cdx["symbol"].isin(GENE_ENSG)].groupby("symbol")[scols_cdx].sum()
    expr_cdx = np.log2(sub_cdx.div(totals_cdx, axis=1) * 1e6 + 1.0)

    veh = sorted([c for c in scols_cdx if c.startswith("InVivo_Vehicle_Control_")])
    ac_all = sorted([c for c in scols_cdx if c.startswith("InVivo_Acala_")])
    cp_all = sorted([c for c in scols_cdx if c.startswith("InVivo_Capiva_")])
    cb_all = sorted([c for c in scols_cdx if c.startswith("InVivo_Combo_")])
    cb_8 = sorted([c for c in scols_cdx if c.startswith("InVivo_Combo_8_")])

    print(f"GSE344915 (Sep 2026 TMD8 ABC-DLBCL, in vitro n={len(scols_iv)}, in vivo CDX n={len(scols_cdx)}): veh={len(veh)}, acala={len(ac_all)}, capiva={len(cp_all)}, combo={len(cb_all)}")

    rows += run_unpaired_contrast(expr_cdx, "GSE344915", "TMD8_CDX_Acala_2h8h_vs_Veh", veh, ac_all)
    rows += run_unpaired_contrast(expr_cdx, "GSE344915", "TMD8_CDX_Capiva_2h8h_vs_Veh", veh, cp_all)
    rows += run_unpaired_contrast(expr_cdx, "GSE344915", "TMD8_CDX_Combo_2h8h_vs_Veh", veh, cb_all)
    rows += run_unpaired_contrast(expr_cdx, "GSE344915", "TMD8_CDX_Combo_8h_vs_Veh", veh, cb_8)
    return rows


def load_gse326347():
    p = fetch_cached(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326347/suppl/GSE326347_knockdown_gene_expression_FPKM.csv.gz",
        "GSE326347_knockdown_gene_expression_FPKM.csv.gz",
    )
    df = pd.read_csv(io.BytesIO(gzip.decompress(p.read_bytes())))
    scols = [c for c in df.columns if c != "gene_symbol"]
    sub = df[df["gene_symbol"].isin(GENE_ENSG)].groupby("gene_symbol")[scols].mean()
    expr = np.log2(sub + 1.0)
    print(f"GSE326347 (Sep 2026 Z-138 MCL SMARCA2-KD +/- Ibrutinib, n={len(scols)})")

    scr = ["Z138Scr_r1", "Z138Scr_r2", "Z138Scr_r3"]
    scr_ib = ["Z138Scr_ibru_r1", "Z138Scr_ibru_r2", "Z138Scr_ibru_r3"]
    sh = ["Z138sh_r1", "Z138sh_r2", "Z138sh_r3"]
    sh_ib = ["Z138sh_ibru_r1", "Z138sh_ibru_r2", "Z138sh_ibru_r3"]

    rows = []
    rows += run_unpaired_contrast(expr, "GSE326347", "Z138_MCL_WT_Ibrutinib_vs_DMSO", scr, scr_ib)
    rows += run_unpaired_contrast(expr, "GSE326347", "Z138_MCL_shSMARCA2_Ibrutinib_vs_DMSO", sh, sh_ib)
    rows += run_unpaired_contrast(expr, "GSE326347", "Z138_MCL_shSMARCA2_vs_WT_Baseline", scr, sh)
    return rows


def main():
    all_rows = []
    all_rows += load_gse136634()
    all_rows += load_gse312595()
    all_rows += load_gse344915()
    all_rows += load_gse326347()

    out_csv = BASE_DIR / "geo_btk_audit_results.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nSaved {out_csv} ({len(all_rows)} rows)")

    # Print key audit table across primary contrasts
    key_contrasts = [
        "CLL_LN_Acala_D3to5_vs_Pre",
        "CLL_PBMC_Acala_C1_vs_Pre",
        "CLL_PBMC_Acala_C6_vs_Pre",
        "K1718_MZL_Zanubrutinib_vs_DMSO",
        "K1718_MZL_BGB16673_PROTAC_vs_DMSO",
        "REC1_MCL_Zanubrutinib_vs_DMSO",
        "REC1_MCL_BGB16673_PROTAC_vs_DMSO",
        "TMD8_InVitro_Acala_6h24h_vs_DMSO",
        "TMD8_InVitro_Capiva_6h24h_vs_DMSO",
        "TMD8_InVitro_Combo_6h24h_vs_DMSO",
        "TMD8_CDX_Combo_2h8h_vs_Veh",
        "Z138_MCL_WT_Ibrutinib_vs_DMSO",
        "Z138_MCL_shSMARCA2_Ibrutinib_vs_DMSO",
    ]
    key_genes = [
        "CCL3", "CCL4", "CD69", "CD83", "EGR1", "DUSP2",
        "CXCR4", "NFKBIA", "NFKB1", "NFKB2", "RELB", "NFKBIZ",
        "PAX5", "POU2AF1", "IRF4", "IRF8", "MYC", "MKI67",
        "BTK", "SYK", "BLK", "PLCG2",
        "BCL2", "MCL1", "BCL2L1", "BBC3",
        "ISG15", "STAT1", "IFIT1", "MX1", "OAS2", "IFITM1",
        "TXNIP", "DDIT4", "BTG2", "SMARCA2", "TENT5C",
    ]
    lookup = {(r["contrast"], r["gene"]): r for r in all_rows}
    short = {
        "CLL_LN_Acala_D3to5_vs_Pre": "CLL_LN",
        "CLL_PBMC_Acala_C1_vs_Pre": "CLL_C1",
        "CLL_PBMC_Acala_C6_vs_Pre": "CLL_C6",
        "K1718_MZL_Zanubrutinib_vs_DMSO": "K17_Zan",
        "K1718_MZL_BGB16673_PROTAC_vs_DMSO": "K17_BGB",
        "REC1_MCL_Zanubrutinib_vs_DMSO": "REC_Zan",
        "REC1_MCL_BGB16673_PROTAC_vs_DMSO": "REC_BGB",
        "TMD8_InVitro_Acala_6h24h_vs_DMSO": "TMD_Aca",
        "TMD8_InVitro_Capiva_6h24h_vs_DMSO": "TMD_Cap",
        "TMD8_InVitro_Combo_6h24h_vs_DMSO": "TMD_Cmb",
        "TMD8_CDX_Combo_2h8h_vs_Veh": "CDX_Cmb",
        "Z138_MCL_WT_Ibrutinib_vs_DMSO": "Z138_WT",
        "Z138_MCL_shSMARCA2_Ibrutinib_vs_DMSO": "Z138_sh",
    }
    hdr = f"{'Gene':8s} | " + " | ".join(f"{short[c]:8s}" for c in key_contrasts)
    print("\n" + hdr)
    print("-" * len(hdr))
    for g in key_genes:
        cells = []
        for c in key_contrasts:
            r = lookup.get((c, g))
            if not r:
                cells.append("    NA  ")
            else:
                q = r["q_value"]
                st = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
                cells.append(f"{r['log2fc']:+5.2f}{st:3s}")
        print(f"{g:8s} | " + " | ".join(cells))


if __name__ == "__main__":
    main()
