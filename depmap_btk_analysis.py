"""Reproducible Broad DepMap CRISPR essentiality co-dependency audit for BTK via Open Targets GraphQL v4."""

import csv
import json
import math
import statistics
import urllib.request
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# Verified Ensembl IDs via Open Targets Platform GraphQL v4 mapIds
GENES = {
    "BTK":     "ENSG00000010671",
    "PLCG2":   "ENSG00000197943",
    "SYK":     "ENSG00000165025",
    "LYN":     "ENSG00000254087",
    "BLK":     "ENSG00000136573",
    "HCK":     "ENSG00000101336",
    "PRKCB":   "ENSG00000166501",
    "CARD11":  "ENSG00000198286",
    "BCL10":   "ENSG00000142867",
    "MALT1":   "ENSG00000172175",
    "NFKB1":   "ENSG00000109320",
    "RELB":    "ENSG00000104856",
    "RELA":    "ENSG00000173039",
    "PAX5":    "ENSG00000196092",
    "POU2AF1": "ENSG00000110777",
    "IRF4":    "ENSG00000137265",
    "BCL2":    "ENSG00000171791",
    "MCL1":    "ENSG00000143384",
    "BCL2L1":  "ENSG00000171552",
    "MYC":     "ENSG00000136997",
    "CXCR4":   "ENSG00000121966",
    "CD79A":   "ENSG00000105369",
    "CD79B":   "ENSG00000007312",
    "CD19":    "ENSG00000177455",
    "MYD88":   "ENSG00000172936",
    "SMARCA2": "ENSG00000080503",
    "PIK3CD":  "ENSG00000171608",
}

QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    approvedSymbol
    depMapEssentiality {
      tissueName
      screens {
        depmapId
        cellLineName
        diseaseFromSource
        geneEffect
      }
    }
  }
}
"""


def ot_query(sym: str, ensg: str):
    cache_p = CACHE_DIR / f"{sym}_{ensg}.json"
    if cache_p.exists():
        return json.loads(cache_p.read_text(encoding="utf-8"))
    payload = json.dumps({"query": QUERY, "variables": {"id": ensg}}).encode()
    req = urllib.request.Request(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "jmbailey-bio-btk/1.0"},
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        data = json.loads(r.read().decode())["data"]["target"]["depMapEssentiality"] or []
    cache_p.write_text(json.dumps(data), encoding="utf-8")
    return data


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return 0.0
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den else 0.0


def main():
    gene_scores, cell_meta = {}, {}
    for sym, ensg in GENES.items():
        smap = {}
        for t in ot_query(sym, ensg):
            tname = t.get("tissueName") or ""
            for sc in t.get("screens") or []:
                ge = sc.get("geneEffect")
                if ge is None:
                    continue
                cid = sc["depmapId"]
                smap[cid] = float(ge)
                if cid not in cell_meta:
                    cell_meta[cid] = (
                        sc.get("cellLineName") or "",
                        tname,
                        sc.get("diseaseFromSource") or "",
                    )
        gene_scores[sym] = smap

    btk = gene_scores["BTK"]
    btk_dep_pan = [c for c, v in btk.items() if v < -0.5]
    lymphoid_lines = [c for c in btk if "lymphoid" in cell_meta[c][1].lower()]
    mature_b_lines = [c for c in lymphoid_lines if cell_meta[c][2] == "Mature B-Cell Neoplasms"]
    all_b_lines = [
        c for c in lymphoid_lines
        if cell_meta[c][2] in ("Mature B-Cell Neoplasms", "B-Cell Acute Lymphoblastic Leukemia")
    ]
    mature_b_dep = [c for c in mature_b_lines if btk[c] < -0.5]

    print(f"Total DepMap lines with BTK score: {len(btk)}")
    print(f"Pan-cancer BTK-dependent (geneEffect < -0.5): {len(btk_dep_pan)}")
    print(f"Total Lymphoid tissue lines: {len(lymphoid_lines)}")
    print(f"Mature B-Cell Neoplasms lines: {len(mature_b_lines)} (BTK-dep: {len(mature_b_dep)})")
    print(f"All B-cell lines (Mature B + B-ALL): {len(all_b_lines)}")

    rows = []
    for sym in GENES:
        smap = gene_scores[sym]
        c_mb = [c for c in mature_b_lines if c in smap]
        r_mb = pearson([btk[c] for c in c_mb], [smap[c] for c in c_mb])
        c_ab = [c for c in all_b_lines if c in smap]
        r_ab = pearson([btk[c] for c in c_ab], [smap[c] for c in c_ab])
        c_pan = [c for c in btk if c in smap]
        r_pan = pearson([btk[c] for c in c_pan], [smap[c] for c in c_pan])

        dep_vals = [smap[c] for c in mature_b_dep if c in smap]
        n_dep = len(dep_vals)
        n_ess = sum(1 for v in dep_vals if v < -0.5)
        pct_ess = 100.0 * n_ess / n_dep if n_dep else 0.0
        med_dep = statistics.median(dep_vals) if dep_vals else 0.0

        nondep_vals = [smap[c] for c in mature_b_lines if c in smap and btk[c] >= -0.5]
        med_nondep = statistics.median(nondep_vals) if nondep_vals else 0.0

        all_mb_vals = [smap[c] for c in c_mb]
        med_mb = statistics.median(all_mb_vals) if all_mb_vals else 0.0

        rows.append({
            "gene": sym,
            "ensembl_id": GENES[sym],
            "n_mature_b_btk_dep": n_dep,
            "n_dep_essential": n_ess,
            "pct_dep_essential": round(pct_ess, 1),
            "median_dep_gene_effect": round(med_dep, 3),
            "median_nondep_mature_b_gene_effect": round(med_nondep, 3),
            "median_all_mature_b_gene_effect": round(med_mb, 3),
            "r_mature_bcell": round(r_mb, 3),
            "n_mature_bcell": len(c_mb),
            "r_all_bcell": round(r_ab, 3),
            "n_all_bcell": len(c_ab),
            "r_pancancer": round(r_pan, 3),
            "n_pancancer": len(c_pan),
        })

    rows.sort(key=lambda r: (r["gene"] != "BTK", -r["r_mature_bcell"]))

    out_csv = BASE_DIR / "depmap_btk_codependencies.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    (CACHE_DIR / "mature_b_btk_dep_lines.json").write_text(
        json.dumps([
            {
                "depmapId": c,
                "cellLineName": cell_meta[c][0],
                "tissue": cell_meta[c][1],
                "disease": cell_meta[c][2],
                "BTK": round(btk[c], 4),
                "PLCG2": round(gene_scores["PLCG2"].get(c, 0.0), 4),
                "SYK": round(gene_scores["SYK"].get(c, 0.0), 4),
                "CARD11": round(gene_scores["CARD11"].get(c, 0.0), 4),
                "BCL10": round(gene_scores["BCL10"].get(c, 0.0), 4),
                "MALT1": round(gene_scores["MALT1"].get(c, 0.0), 4),
                "BCL2": round(gene_scores["BCL2"].get(c, 0.0), 4),
                "MCL1": round(gene_scores["MCL1"].get(c, 0.0), 4),
                "BCL2L1": round(gene_scores["BCL2L1"].get(c, 0.0), 4),
                "CD79A": round(gene_scores["CD79A"].get(c, 0.0), 4),
                "CD79B": round(gene_scores["CD79B"].get(c, 0.0), 4),
                "PIK3CD": round(gene_scores["PIK3CD"].get(c, 0.0), 4),
            }
            for c in sorted(mature_b_dep, key=lambda x: btk[x])
        ], indent=2),
        encoding="utf-8",
    )

    print(f"\nSaved {out_csv} ({len(rows)} genes)")
    print(f"{'Gene':9s} | {'Ess% (dep)':12s} | {'Med(dep)':9s} | {'Med(non)':9s} | {'r(MatB=56)':10s} | {'r(AllB=69)':10s} | {'r(Pan)':7s}")
    print("-" * 82)
    for r in rows:
        print(
            f"{r['gene']:9s} | {r['pct_dep_essential']:5.1f}% ({r['n_dep_essential']:2d}/{r['n_mature_b_btk_dep']:2d}) | "
            f"{r['median_dep_gene_effect']:+9.3f} | {r['median_nondep_mature_b_gene_effect']:+9.3f} | "
            f"{r['r_mature_bcell']:+10.3f} | {r['r_all_bcell']:+10.3f} | {r['r_pancancer']:+7.3f}"
        )


if __name__ == "__main__":
    main()
