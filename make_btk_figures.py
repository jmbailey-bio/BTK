"""Generate 300-DPI publication Figures 1-3 dynamically from tracked CSV datasets for the BTK Verified AI Target-Triage preprint."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.facecolor": "white",
})

# =====================================================================
# FIGURE 1: Broad DepMap Mature B-Cell BTK Co-Dependencies + 4-Cohort GEO Audit
# =====================================================================
with open(BASE_DIR / "depmap_btk_codependencies.csv", encoding="utf-8") as f:
    dep_map = {r["gene"]: r for r in csv.DictReader(f)}

with open(BASE_DIR / "geo_btk_audit_results.csv", encoding="utf-8") as f:
    geo_map = {(r["cohort"], r["contrast"], r["gene"]): r for r in csv.DictReader(f)}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.7), gridspec_kw={"width_ratios": [1.02, 1.52]})

dep_order = [
    "BTK", "MYC", "SYK", "PAX5", "POU2AF1", "IRF4", "MCL1",
    "CD79B", "PIK3CD", "BCL2L1", "CD79A", "CARD11", "BCL10", "PLCG2",
    "BCL2", "CXCR4",
]
dep_pcts = [float(dep_map[g]["pct_dep_essential"]) for g in dep_order]
dep_meds = [float(dep_map[g]["median_dep_gene_effect"]) for g in dep_order]
dep_rs   = [float(dep_map[g]["r_mature_bcell"]) for g in dep_order]
cols_a = [
    "#1e3a8a" if g == "BTK" else (
        "#1d4ed8" if p >= 85 else ("#0f766e" if p >= 55 else ("#d97706" if p >= 25 else "#94a3b8"))
    )
    for g, p in zip(dep_order, dep_pcts)
]

y = np.arange(len(dep_order))[::-1]
ax1.barh(y, dep_pcts, color=cols_a, height=0.68)
ax1.set_yticks(y)
ylabels_a = [f"{g}*" if (g != "BTK" and r >= 0.35) else g for g, r in zip(dep_order, dep_rs)]
ax1.set_yticklabels(ylabels_a, fontweight="bold", fontsize=8.0)
ax1.set_xlim(0, 174)
ax1.set_xticks([0, 20, 40, 60, 80, 100])
ax1.spines["bottom"].set_bounds(0, 100)
ax1.set_xlabel("% Dependent in BTK-Addicted Mature B-Cell Lines (geneEffect < −0.5)")
ax1.set_title("A. Broad DepMap Mature B-Cell BTK-Dep (N = 8/56; *r ≥ 0.35)")
for yi, g, pct, med, r in zip(y, dep_order, dep_pcts, dep_meds, dep_rs):
    r_txt = f" r={r:+.2f}" if (g != "BTK" and r >= 0.30) else ""
    ax1.text(pct + 2.2, yi, f"{pct:.1f}% ({med:+.2f}){r_txt}", va="center", fontsize=6.9, color="#1e293b")

# Panel B: 4-Cohort Human B-Cell Malignancy RNA-seq Audit (199 profiles loaded)
hm_genes = [
    "CXCR4", "CCL3", "CCL4", "SYK", "BTG2",
    "CD83", "DUSP2", "NFKBIA", "RELB", "IRF4", "MYC", "MKI67",
    "BCL2", "MCL1", "BCL2L1", "TXNIP",
    "ISG15", "IFIT1",
]
hm_specs = [
    ("GSE136634", "CLL_LN_Acala_D3to5_vs_Pre",         "CLL LN\nAcala\n(n=28p)"),
    ("GSE136634", "CLL_PBMC_Acala_C1_vs_Pre",          "CLL PB\nAcala C1\n(n=20p)"),
    ("GSE136634", "CLL_PBMC_Acala_C6_vs_Pre",          "CLL PB\nAcala C6\n(n=20p)"),
    ("GSE312595", "K1718_MZL_Zanubrutinib_vs_DMSO",    "K1718\nZanu\n(n=3)"),
    ("GSE312595", "K1718_MZL_BGB16673_PROTAC_vs_DMSO", "K1718\nBGB-16673\n(PROTAC)"),
    ("GSE312595", "REC1_MCL_BGB16673_PROTAC_vs_DMSO",  "REC-1\nBGB-16673\n(PROTAC)"),
    ("GSE344915", "TMD8_InVitro_Acala_6h24h_vs_DMSO",  "TMD8\nAcala\n(n=6)"),
    ("GSE344915", "TMD8_CDX_Combo_2h8h_vs_Veh",        "TMD8 CDX\nAca+Cap\n(n=6)"),
    ("GSE326347", "Z138_MCL_WT_Ibrutinib_vs_DMSO",     "Z-138\nIbrut\n(n=3)"),
]

hm_data = np.full((len(hm_genes), len(hm_specs)), np.nan)
hm_q = np.ones((len(hm_genes), len(hm_specs)))
for i, g in enumerate(hm_genes):
    for j, (coh, con, _) in enumerate(hm_specs):
        rec = geo_map.get((coh, con, g))
        if rec is not None:
            hm_data[i, j] = float(rec["log2fc"])
            hm_q[i, j] = float(rec["q_value"])

cmap = plt.get_cmap("RdBu_r").copy()
cmap.set_bad(color="#e2e8f0")
im = ax2.imshow(np.ma.masked_invalid(hm_data), cmap=cmap, vmin=-2.5, vmax=2.5, aspect="auto")
ax2.set_xticks(range(len(hm_specs)))
ax2.set_xticklabels([x[2] for x in hm_specs], fontsize=6.7, fontweight="bold")
ax2.set_yticks(range(len(hm_genes)))
ax2.set_yticklabels(hm_genes, fontweight="bold", fontsize=7.8)
ax2.set_title("B. Human CLL/MZL/MCL/DLBCL BTKi & PROTAC Audit (4 GEO Cohorts; N = 199)")

for i in range(hm_data.shape[0]):
    for j in range(hm_data.shape[1]):
        v = hm_data[i, j]
        if np.isnan(v):
            ax2.text(j, i, "n/d", ha="center", va="center", fontsize=6.2, color="#64748b", style="italic")
            continue
        q = hm_q[i, j]
        star = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
        tc = "white" if abs(v) > 1.4 else "#0f172a"
        val_txt = "0.00" if abs(v) < 0.005 else f"{v:+.2f}"
        ax2.text(
            j, i, f"{val_txt}{star}", ha="center", va="center",
            fontsize=6.0, color=tc, fontweight="bold" if (star or abs(v) >= 0.6) else "normal",
        )

# Cohort vertical dividers
for vx in (2.5, 5.5, 7.5):
    ax2.axvline(vx, color="#0f172a", lw=1.2, ls="--")
# Functional group horizontal dividers
for hy in (4.5, 11.5, 15.5):
    ax2.axhline(hy, color="#0f172a", lw=0.9, ls=":")

cbar = fig.colorbar(im, ax=ax2, fraction=0.032, pad=0.02)
cbar.set_label("Log2 Fold-Change vs. Baseline/Control (* q<0.05, ** q<0.01, *** q<0.001)", fontsize=7.1)

plt.tight_layout()
fig1_p = FIG_DIR / "Figure1_BTK_DepMap_and_GEO_Audit.png"
plt.savefig(fig1_p)
plt.close()
print(f"Saved {fig1_p}")

# =====================================================================
# FIGURE 2: Strictly CLL/MCL-Stratified FAERS Forest Plot + Real-World DDIs
# =====================================================================
with open(BASE_DIR / "faers_btk_results.csv", encoding="utf-8") as f:
    faers_rows = list(csv.DictReader(f))

dis_map = {
    (r["cohort"], r["drug"], r["ae"]): r
    for r in faers_rows if r["section"] == "disproportionality"
}
ddi_map = {
    (r["cohort"], r["drug"], r["comparator"], r["ae"]): r
    for r in faers_rows if r["section"] != "disproportionality"
}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.9), gridspec_kw={"width_ratios": [1.05, 1.22]})

# Panel A: Strictly CLL/MCL/SLL/WM-Stratified ROR (95% CI) across 5 AE clusters & 5 agents
ae_order = [
    ("Atrial_Fibrillation",       "Atrial Fibrillation\n/ Flutter"),
    ("Hypertension",              "Hypertension"),
    ("Intracranial_Hemorrhage",   "Pure Intracranial\nHemorrhage"),
    ("Broad_Hemorrhage",          "Broad Major\nHemorrhage"),
    ("Ventricular_Arrhythmia_SCD","Ventricular Arrh.\n/ Cardiac Arrest*"),
]
drug_specs = [
    ("ibrutinib",     "Ibrutinib (n=54,828)",     "#dc2626", "o"),
    ("zanubrutinib",  "Zanubrutinib (n=2,514)",   "#d97706", "s"),
    ("acalabrutinib", "Acalabrutinib (n=7,899)",  "#2563eb", "^"),
    ("pirtobrutinib", "Pirtobrutinib (n=592)",    "#0f766e", "D"),
    ("venetoclax",    "Venetoclax (n=18,825)",    "#64748b", "v"),
]

offsets = np.linspace(0.28, -0.28, len(drug_specs))
y_centers = np.arange(len(ae_order))[::-1]

for di, (dkey, dlab, col, mk) in enumerate(drug_specs):
    for ai, (aekey, _) in enumerate(ae_order):
        r = dis_map[("CLL_MCL_SLL_WM_Only", dkey, aekey)]
        ror = float(r["ror_or_or"])
        lo = float(r["ci_lo"])
        hi = float(r["ci_hi"])
        yi = y_centers[ai] + offsets[di]
        ax1.errorbar(
            ror, yi, xerr=[[max(1e-6, ror - lo)], [max(1e-6, hi - ror)]],
            fmt=mk, color=col, markersize=5.2, elinewidth=1.35, capsize=2.2,
            label=dlab if ai == 0 else None, zorder=3,
        )
        if (dkey == "ibrutinib" and aekey in ("Atrial_Fibrillation", "Intracranial_Hemorrhage", "Broad_Hemorrhage", "Hypertension")) or \
           (dkey == "zanubrutinib" and aekey in ("Hypertension", "Broad_Hemorrhage")) or \
           (dkey == "pirtobrutinib" and aekey == "Ventricular_Arrhythmia_SCD"):
            suf = "†" if (dkey == "pirtobrutinib" and aekey == "Ventricular_Arrhythmia_SCD") else ""
            ax1.text(hi * 1.07, yi, f"{ror:.2f}{suf}", va="center", ha="left", fontsize=6.8, color=col, fontweight="bold")

ax1.axvline(1.0, color="#334155", ls="--", lw=1.0, zorder=1)
for ai in range(len(ae_order) - 1):
    ax1.axhline(ai + 0.5, color="#e2e8f0", lw=0.8)
ax1.set_xscale("log")
ax1.set_xlim(0.06, 9.8)
ax1.set_ylim(-0.55, 5.25)
ax1.set_xticks([0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0])
ax1.set_xticklabels(["0.1", "0.25", "0.5", "1", "2", "4", "8"])
ax1.set_yticks(y_centers)
ax1.set_yticklabels([x[1] for x in ae_order], fontweight="bold", fontsize=7.9)
ax1.set_xlabel("Reporting Odds Ratio (ROR, 95% CI, log scale)")
ax1.set_title("A. Strictly CLL/MCL/SLL/WM FAERS (N = 115,551)")
ax1.legend(loc="upper center", ncol=2, fontsize=6.4, frameon=True, framealpha=0.96, edgecolor="#cbd5e1")
ax1.text(
    0.0, -0.155,
    "*†Pirtobrutinib raw VA/SCD ROR 2.74 (13 reports) includes 8 probable duplicate filings of 1 Polish sepsis/COVID-19 patient (6 presumed unique; dedup ROR 1.27, p=0.486).",
    transform=ax1.transAxes, fontsize=6.0, color="#475569", style="italic",
)

# Panel B: Exact Two-Sided Fisher Real-World DDIs (explicitly showing both Global & CLL/MCL AC-excluded CYP3A4 strata)
ddi_specs = [
    ("CLL_MCL_Only", "All_BTKi+DOAC",             "All_BTKi_No_AC",           "Intracranial_Hemorrhage", "All BTKi + DOAC vs. No AC (ICH, CLL/MCL)",         "#b91c1c"),
    ("CLL_MCL_Only", "All_BTKi+DOAC",             "All_BTKi_No_AC",           "Broad_Hemorrhage",        "All BTKi + DOAC vs. No AC (Broad Hem, CLL/MCL)",   "#dc2626"),
    ("CLL_MCL_Only", "All_BTKi+Warfarin",         "All_BTKi+DOAC",            "Intracranial_Hemorrhage", "All BTKi + Warfarin vs. +DOAC (ICH, CLL/MCL)",     "#991b1b"),
    ("CLL_MCL_Only", "zanubrutinib+DOAC",         "zanubrutinib_No_AC",       "Intracranial_Hemorrhage", "Zanubrutinib + DOAC vs. No AC (ICH, CLL/MCL)",     "#d97706"),
    ("CLL_MCL_Only", "ibrutinib+DOAC",            "ibrutinib_No_AC",          "Intracranial_Hemorrhage", "Ibrutinib + DOAC vs. No AC (ICH, CLL/MCL)",        "#ea580c"),
    ("CLL_MCL_Only", "acalabrutinib+DOAC",        "acalabrutinib_No_AC",      "Intracranial_Hemorrhage", "Acalabrutinib + DOAC vs. No AC (ICH, CLL/MCL)",    "#2563eb"),
    ("Global",       "All_BTKi+CYP3A4_AFib_NoAC", "All_BTKi+NonCYP_BB_NoAC",  "Broad_Hemorrhage",        "All BTKi + CYP3A4 vs. Non-CYP BB (No AC, Global)", "#7c3aed"),
    ("CLL_MCL_Only", "All_BTKi+CYP3A4_AFib_NoAC", "All_BTKi+NonCYP_BB_NoAC",  "Broad_Hemorrhage",        "All BTKi + CYP3A4 vs. Non-CYP BB (No AC, CLL/MCL)","#8b5cf6"),
    ("CLL_MCL_Only", "ibrutinib+CYP3A4_AFib",     "ibrutinib+NonCYP_BB",      "Broad_Hemorrhage",        "Ibrutinib + CYP3A4 vs. Non-CYP BB (All, CLL/MCL)", "#6d28d9"),
    ("CLL_MCL_Only", "BTKi+Venetoclax",           "Venetoclax_No_BTKi",       "Neutropenia_FN",          "BTKi + Venetoclax vs. Ven Alone (Neutrop., CLL)",  "#0f766e"),
    ("CLL_MCL_Only", "BTKi+Venetoclax",           "Venetoclax_No_BTKi",       "Tumor_Lysis_Syndrome",    "BTKi + Venetoclax vs. Ven Alone (TLS, CLL/MCL)",   "#0d9488"),
]

yb = np.arange(len(ddi_specs))[::-1]
for idx, (coh, d1, d2, ae, lab, col) in enumerate(ddi_specs):
    r = ddi_map[(coh, d1, d2, ae)]
    orr = float(r["ror_or_or"])
    lo = float(r["ci_lo"])
    hi = float(r["ci_hi"])
    pv = float(r["fisher_p"])
    yi = yb[idx]
    ax2.errorbar(
        orr, yi, xerr=[[max(1e-6, orr - lo)], [max(1e-6, hi - orr)]],
        fmt="o" if pv < 0.05 else "s", color=col,
        mfc=col if pv < 0.05 else "white", markersize=5.4, elinewidth=1.45, capsize=2.4, zorder=3,
    )
    p_txt = f"p={pv:.1e}" if pv < 0.001 else (f"p={pv:.3f}" if pv < 0.05 else f"p={pv:.2f} NS")
    ax2.text(hi * 1.09, yi, f"OR {orr:.2f} ({p_txt})", va="center", ha="left", fontsize=6.6, color="#1e293b", fontweight="bold" if pv < 0.05 else "normal")

ax2.axvline(1.0, color="#334155", ls="--", lw=1.0, zorder=1)
ax2.axhline(4.5, color="#cbd5e1", lw=0.9, ls=":")
ax2.axhline(1.5, color="#cbd5e1", lw=0.9, ls=":")
ax2.set_xscale("log")
ax2.set_xlim(0.15, 165.0)
ax2.set_xticks([0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0])
ax2.set_xticklabels(["0.25", "0.5", "1", "2", "4", "8", "16", "32"])
ax2.set_yticks(yb)
ax2.set_yticklabels([x[4] for x in ddi_specs], fontsize=7.0, fontweight="bold")
ax2.set_xlabel("Two-Sided Fisher's Exact Odds Ratio (OR, 95% CI, log scale)")
ax2.set_title("B. Real-World Cardio-Oncology, DOAC, CYP3A4 & Venetoclax DDIs")

plt.tight_layout()
fig2_p = FIG_DIR / "Figure2_BTK_Stratified_FAERS_Forest_Plot.png"
plt.savefig(fig2_p)
plt.close()
print(f"Saved {fig2_p}")

# =====================================================================
# FIGURE 3: 3D PH-Domain vs. Kinase-Domain Lysine Geometry + RDKit Space
# =====================================================================
with open(BASE_DIR / "btk_pdb_lysines.csv", encoding="utf-8") as f:
    lys_rows = list(csv.DictReader(f))
with open(BASE_DIR / "btk_protac_candidates.csv", encoding="utf-8") as f:
    protac_rows = list(csv.DictReader(f))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.4), gridspec_kw={"width_ratios": [1.08, 1.08]})

# Panel A: Exit-atom distance vs side-chain SASA from tracked btk_pdb_lysines.csv
pdb_styles = [
    ("9T1T", "9T1T PH-Domain (A1JS0 C4; 19.4% SASA; Orthog.)", "#1d4ed8", "o", 56),
    ("9RN5", "9RN5 PH-Domain (A1JR3 C3; 20.6% SASA; Orthog.)", "#0f766e", "D", 50),
    ("8FLL", "8FLL Kinase WT + Pirto (Y7W C28; A428D clash 2.16 Å)", "#dc2626", "^", 56),
    ("6E4F", "6E4F Kinase WT + Nemta (HRA O; A428D clash 2.57 Å)",   "#d97706", "s", 46),
]

ax1.axvspan(4.0, 15.0, color="#eff6ff", alpha=0.85, zorder=0)
ax1.axhline(40.0, color="#64748b", ls="--", lw=1.0, zorder=1)
ax1.axvline(15.0, color="#2563eb", ls=":", lw=1.1, zorder=1)
ax1.text(4.4, 193.0, "Ultra-Proximal Ubiquitination\nZone (≤15 Å; SASA ≥40 Å²)", fontsize=7.0, color="#1e3a8a", fontweight="bold", va="top")

for pid, lab, col, mk, sz in pdb_styles:
    pts = [
        (float(r["dist_exit_to_NZ_A"]), float(r["sc_sasa_A2"]), r["residue"])
        for r in lys_rows
        if r["pdb_id"] == pid and r["available_ub_acceptor"] == "True"
    ]
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    ax1.scatter(xs, ys, c=col, marker=mk, s=sz, alpha=0.88, edgecolors="white", linewidths=0.6, label=lab, zorder=4)

# Clean non-overlapping callouts completely clear of the 15 A line and neighboring markers
callouts = [
    ("9RN5", "K26",  (4.5,  76.0), "left",  "#0f766e"),
    ("9RN5", "K53",  (4.6,  32.5), "left",  "#0f766e"),
    ("9T1T", "K53",  (7.8,  56.5), "left",  "#1d4ed8"),
    ("9T1T", "K26",  (6.2,  95.0), "left",  "#1d4ed8"),
    ("9T1T", "K160", (9.6,  33.0), "left",  "#1d4ed8"),
    ("9RN5", "K52",  (14.1, 69.5), "right", "#0f766e"),
    ("6E4F", "K406", (10.3, 122.0),"center","#b45309"),
    ("6E4F", "K558", (16.4, 122.0),"left",  "#b45309"),
    ("8FLL", "K417", (16.2, 32.5), "left",  "#dc2626"),
    ("9T1T", "K71",  (24.0, 143.0),"left",  "#1d4ed8"),
]
for pid, res, (tx, ty), ha, col in callouts:
    match = [r for r in lys_rows if r["pdb_id"] == pid and r["residue"] == res and r["available_ub_acceptor"] == "True"]
    if not match:
        continue
    x0, y0 = float(match[0]["dist_exit_to_NZ_A"]), float(match[0]["sc_sasa_A2"])
    ax1.annotate(
        f"{res} ({pid})", xy=(x0, y0), xytext=(tx, ty), ha=ha,
        fontsize=6.5, fontweight="bold", color=col,
        arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.8),
        zorder=5,
    )

ax1.set_xlim(3.5, 31.2)
ax1.set_ylim(28, 200)
ax1.set_xlabel("Distance from Verified Exit Atom to Surface Lysine NZ (Å)")
ax1.set_ylabel("Lysine Side-Chain SASA (160-pt Shrake–Rupley, Å²)")
ax1.set_title("A. Isolated PH-Domain vs. Kinase-Domain Lysines (1.15–1.96 Å)")
ax1.legend(loc="upper right", fontsize=6.2, frameon=True, framealpha=0.96, edgecolor="#cbd5e1")

# Panel B: RDKit Exact TPSA vs. Crippen cLogP Physicochemical Space (in-silico prioritization only; no oral-efficacy claim)
rect = mpatches.FancyBboxPatch(
    (2.0, 134.0), 3.0, 62.0, boxstyle="round,pad=0.08",
    facecolor="#ecfdf5", edgecolor="#10b981", lw=1.2, ls="--", zorder=0,
)
ax2.add_patch(rect)
ax2.text(2.12, 138.0, "Compact Lower-cLogP bRo5\nIn-Silico Priority Zone", fontsize=6.8, color="#047857", fontweight="bold", va="bottom")

series_style = {
    "Ref Crystal (PH-Domain)":          ("#0f766e", "s", 60, "2026 PH-Domain 4-Oxo Leads"),
    "Ref Clinical (FDA)":               ("#64748b", "o", 54, "Clinical BTK Inhibitors (FDA/Ph3)"),
    "Ref Clinical (Ph3)":               ("#64748b", "o", 54, None),
    "Series 1 (PH-Domain Orthogonal)":  ("#1d4ed8", "*", 155, "Series 1: 4-Oxo PH-Domain PROTACs"),
    "Series 2 (Pirtobrutinib Kinase)":  ("#dc2626", "^", 76, "Series 2: Pirtobrutinib Kinase Controls"),
    "Series 3 (Nemtabrutinib Kinase)":  ("#d97706", "D", 66, "Series 3: Nemtabrutinib Kinase Controls"),
}
seen_leg = set()
label_pos = {
    "PH Lead 9T1T (4-oxo, A1JS0)":    (4.55, 67.0, "left"),
    "PH Lead 9RN5 (4-oxo, A1JR3)":    (3.38, 63.0, "right"),
    "Pirtobrutinib (Ref, 8FLL)":      (3.62, 124.0, "left"),
    "Nemtabrutinib (Ref, 6E4F)":      (4.82, 111.5, "left"),
    "Zanubrutinib (Oral Ref)":        (4.62, 98.5, "left"),
    "Acalabrutinib (Oral Ref)":       (2.20, 114.0, "left"),
    "Ibrutinib (Oral Ref)":           (3.15, 92.5, "left"),
    "BTK-PROTAC-1 (PH-9T1T-CRBN)":    (2.12, 174.5, "left"),
    "BTK-PROTAC-2 (PH-9RN5-VHL)":     (5.32, 166.5, "left"),
    "BTK-PROTAC-3 (Pirto-CRBN)":      (2.72, 226.0, "left"),
    "BTK-PROTAC-4 (Pirto-VHL)":       (4.85, 248.0, "left"),
    "BTK-PROTAC-5 (Nemta-CRBN)":      (4.65, 206.0, "center"),
    "BTK-PROTAC-6 (Nemta-VHL)":       (6.30, 224.0, "right"),
}
short_names = {
    "PH Lead 9T1T (4-oxo, A1JS0)":  "9T1T (4-oxo)",
    "PH Lead 9RN5 (4-oxo, A1JR3)":  "9RN5 (4-oxo)",
    "Pirtobrutinib (Ref, 8FLL)":    "Pirtobrutinib",
    "Nemtabrutinib (Ref, 6E4F)":    "Nemtabrutinib",
    "Zanubrutinib (Oral Ref)":      "Zanubrutinib",
    "Acalabrutinib (Oral Ref)":     "Acalabrutinib",
    "Ibrutinib (Oral Ref)":         "Ibrutinib",
    "BTK-PROTAC-1 (PH-9T1T-CRBN)":  "PROTAC-1 (PH-CRBN, 768 Da)",
    "BTK-PROTAC-2 (PH-9RN5-VHL)":   "PROTAC-2 (PH-VHL, 842 Da)",
    "BTK-PROTAC-3 (Pirto-CRBN)":    "PROTAC-3 (Pirto-CRBN)",
    "BTK-PROTAC-4 (Pirto-VHL)":     "PROTAC-4 (Pirto-VHL)",
    "BTK-PROTAC-5 (Nemta-CRBN)":    "PROTAC-5 (Nemta-CRBN)",
    "BTK-PROTAC-6 (Nemta-VHL)":     "PROTAC-6 (Nemta-VHL)",
}

for r in protac_rows:
    ser = r["series"]
    col, mk, sz, leg = series_style[ser]
    x = float(r["clogp"])
    y_val = float(r["tpsa_a2"])
    use_leg = leg if (leg and leg not in seen_leg) else None
    if use_leg:
        seen_leg.add(use_leg)
    ax2.scatter(x, y_val, c=col, marker=mk, s=sz, edgecolors="white", linewidths=0.6, label=use_leg, zorder=4)
    nm = r["name"]
    tx, ty, ha = label_pos[nm]
    dist_l = ((tx - x) ** 2 + ((ty - y_val) / 40.0) ** 2) ** 0.5
    ax2.annotate(
        short_names[nm], xy=(x, y_val), xytext=(tx, ty), ha=ha,
        fontsize=6.4 if "PROTAC" in nm else 6.2,
        fontweight="bold" if "Series 1" in ser else "normal",
        color="#1e3a8a" if "Series 1" in ser else "#1e293b",
        arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.6) if dist_l > 0.25 else None,
        zorder=5,
    )

ax2.set_xlim(1.8, 7.35)
ax2.set_ylim(32, 266)
ax2.set_xlabel("Crippen cLogP (RDKit)")
ax2.set_ylabel("Topological Polar Surface Area (TPSA, Å²)")
ax2.set_title("B. RDKit In-Silico Physicochemical Space (All 6 PROTACs BasN = 0)")
ax2.legend(loc="lower right", fontsize=6.3, frameon=True, framealpha=0.95, edgecolor="#cbd5e1")

plt.tight_layout()
fig3_p = FIG_DIR / "Figure3_BTK_3D_PH_Domain_and_Degrader_Map.png"
plt.savefig(fig3_p)
plt.close()
print(f"Saved {fig3_p}")
