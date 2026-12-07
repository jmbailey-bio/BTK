"""3D atomic-contact, A428D/L528W/T474I/C481S resistance-clash superposition, PH-domain dimer coordinate-ablation, and 160-pt Shrake-Rupley SASA audit across 11 human BTK (Q06187) PDB structures."""

import csv
import json
import math
import shlex
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47, "CL": 1.75, "BR": 1.85}
PROBE = 1.40


def fib_sphere(n: int = 160):
    pts = []
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (i / float(n - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        th = phi * i
        pts.append((math.cos(th) * r, y, math.sin(th) * r))
    return pts


SPHERE = fib_sphere(160)


def download_cif(pid: str) -> Path:
    p = CACHE_DIR / f"{pid}.cif"
    if not p.exists():
        req = urllib.request.Request(
            f"https://files.rcsb.org/download/{pid}.cif",
            headers={"User-Agent": "jmbailey-bio-btk/1.0"},
        )
        with urllib.request.urlopen(req, timeout=60) as r:
            p.write_bytes(r.read())
    return p


def parse_cif_complex(path: Path, target_comp: str | None, primary_chain: str, extra_chains: list[str] | None = None):
    cols = []
    prot = []
    lig = []
    in_atom = False
    lig_inst = None
    allowed_chains = {primary_chain} | set(extra_chains or [])

    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".")[1])
                in_atom = True
            elif in_atom and (s.startswith("#") or s.startswith("_") or s.startswith("loop_")):
                if prot or lig:
                    break
                in_atom = False
            elif in_atom and s:
                parts = shlex.split(s)
                if len(parts) < len(cols):
                    continue
                r = dict(zip(cols, parts))
                if r.get("label_alt_id", ".") not in (".", "?", "A"):
                    continue
                el = r["type_symbol"].upper()
                if el == "H":
                    continue
                ch = r["auth_asym_id"]
                xyz = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
                if r["group_PDB"] == "ATOM" and ch in allowed_chains:
                    try:
                        seq_id = int(r["auth_seq_id"])
                    except ValueError:
                        continue
                    prot.append((ch, r["label_comp_id"], seq_id, r["label_atom_id"], el, xyz))
                elif target_comp and r["group_PDB"] == "HETATM" and r["label_comp_id"] == target_comp and ch == primary_chain:
                    inst = (ch, r["auth_seq_id"])
                    if lig_inst is None:
                        lig_inst = inst
                    if inst == lig_inst:
                        lig.append((r["label_atom_id"], el, xyz))
    return prot, lig


def dist(a, b) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def sasa_atom(xyz, el: str, pool, skip=None) -> float:
    ri = VDW.get(el, 1.70) + PROBE
    tx, ty, tz = xyz
    nbrs = []
    for i, (nxyz, nr) in enumerate(pool):
        if i == skip:
            continue
        dx, dy, dz = nxyz[0] - tx, nxyz[1] - ty, nxyz[2] - tz
        md = ri + nr
        if dx * dx + dy * dy + dz * dz < md * md:
            nbrs.append((nxyz[0], nxyz[1], nxyz[2], nr * nr))
    exp = 0
    for ux, uy, uz in SPHERE:
        px, py, pz = tx + ri * ux, ty + ri * uy, tz + ri * uz
        occ = False
        for nx, ny, nz, nr2 in nbrs:
            if (px - nx) ** 2 + (py - ny) ** 2 + (pz - nz) ** 2 < nr2:
                occ = True
                break
        if not occ:
            exp += 1
    return 4.0 * math.pi * ri * ri * (exp / len(SPHERE))


def kabsch_align(P: np.ndarray, Q: np.ndarray):
    cp, cq = P.mean(axis=0), Q.mean(axis=0)
    P0, Q0 = P - cp, Q - cq
    H = P0.T @ Q0
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T
    P_al = P0 @ R.T + cq
    rmsd = float(np.sqrt(np.mean(np.sum((P_al - Q) ** 2, axis=1))))
    return R, cp, cq, rmsd


# Curated 11-entry human BTK (UniProt Q06187) structural suite spanning:
#   - 4 clinical kinase-domain scaffolds (WT & C481S pirtobrutinib, zanubrutinib, acalabrutinib, ibrutinib, nemtabrutinib)
#   - 2 clinical resistance-mutant kinase crystals (L528W 8GC8; Jul 2026 A428D 9YT9)
#   - 3 brand-new Jul-Nov 2026 PH-TH domain crystals (9T1T, 9RN5, 9T3G) — 100% domain-orthogonal to all kinase mutations
# Tuple: (pdb_id, res_A, method, rel_date, complex_desc, domain_class, lig_ccd, primary_ch, extra_chs, exit_atom, exit_moiety)
STRUCTURES = [
    ("8FLL", 1.50, "X-ray", "2023-03-01", "WT BTK KD + Pirtobrutinib (Y7W; non-covalent)",          "Kinase_ATP", "Y7W",   "A", [],              "C28", "Trifluoropropyl terminal methyl (C28)"),
    ("8FLN", 1.33, "X-ray", "2023-03-01", "C481S BTK KD + Pirtobrutinib (Y7W; non-covalent)",       "Kinase_ATP", "Y7W",   "A", [],              "C28", "Trifluoropropyl terminal methyl (C28)"),
    ("6E4F", 1.15, "X-ray", "2018-09-05", "WT BTK KD + Nemtabrutinib / ARQ-531 (HRA; non-cov)",     "Kinase_ATP", "HRA",   "A", [],              "O",   "Tetrahydropyran hydroxymethyl OH (O; adj C 23.1%)"),
    ("6J6M", 1.25, "X-ray", "2019-10-23", "WT BTK KD + Zanubrutinib (BA0; covalent C481)",          "Kinase_ATP", "BA0",   "A", [],              "C11", "Piperidine/acyl solvent-front edge (C11)"),
    ("8FD9", 1.70, "X-ray", "2023-07-05", "WT BTK KD + Acalabrutinib (XQQ; covalent C481)",         "Kinase_ATP", "XQQ",   "A", [],              "C4",  "Pyrrolidine/enoyl solvent-front edge (C4)"),
    ("5P9J", 1.08, "X-ray", "2017-05-24", "WT BTK KD + Ibrutinib (8E8; covalent C481)",             "Kinase_ATP", "8E8",   "A", [],              "CAQ", "Piperidine C5 solvent-front edge (CAQ)"),
    ("8GC8", 1.75, "X-ray", "2024-01-31", "L528W Kinase-Dead BTK KD + Pyrazine-amide (YXJ)",        "Kinase_ATP", "YXJ",   "A", [],              "C14", "Solvent-front piperidine C4 (C14)"),
    ("9YT9", 1.80, "X-ray", "2026-07-15", "A428D Pan-Resistant BTK KD (apo; degrader-resistant)",   "Kinase_Apo", None,    "A", [],              None,  "Apo A428D mutant (Asp428 steric clash ref)"),
    ("9T1T", 1.96, "X-ray", "2026-11-04", "BTK PH-TH Domain + 2-Br-6-Cl-Ph-THBF (A1JS0; PIP3)",     "PH_Domain",  "A1JS0", "C", ["A", "G", "J"], "C4",  "Furan C2 solvent-front methine (C4)"),
    ("9RN5", 1.83, "X-ray", "2026-08-12", "BTK PH-TH Domain + Br-Thiophene-THBF (A1JR3; K12 cov)",  "PH_Domain",  "A1JR3", "A", ["B", "C", "D"], "C3",  "Furan C2 solvent-front methine (C3)"),
    ("9T3G", 1.95, "X-ray", "2026-07-08", "BTK PH-TH Domain + Pyridinyl-THBF (A1JTA; K12 cov)",     "PH_Domain",  "A1JTA", "A", ["B", "C", "D"], "C3",  "Furan C2 solvent-front methine (C3)"),
]


def main():
    # Preload 9YT9 (A428D) CA coordinates & Asp428 heavy atoms for exact 3D steric-clash superposition
    cif_9yt9 = download_cif("9YT9")
    prot_9yt9, _ = parse_cif_complex(cif_9yt9, None, "A", [])
    ca_9yt9 = {sq: np.array(xyz) for _, _, sq, an, _, xyz in prot_9yt9 if an == "CA"}
    asp428_atoms = [(an, np.array(xyz)) for _, _, sq, an, _, xyz in prot_9yt9 if sq == 428]
    assert asp428_atoms, "Asp428 not found in 9YT9"

    summary_rows = []
    lysine_csv_rows = []
    lysine_json = {}

    for pid, res_a, method, rel_dt, desc, dclass, ccd, pch, ex_chs, exit_nm, exit_desc in STRUCTURES:
        cif_p = download_cif(pid)
        prot_full, lig = parse_cif_complex(cif_p, ccd, pch, ex_chs)
        prot_mono = [a for a in prot_full if a[0] == pch]
        res_nums = sorted({a[2] for a in prot_mono})

        if dclass == "Kinase_Apo":
            # Compute Asp428 OD1/OD2 exposure & residue range for reference row
            asp_od2 = next(a[5] for a in prot_mono if a[2] == 428 and a[3] == "OD2")
            c481_sg = [a[5] for a in prot_mono if a[2] == 481 and a[3] in ("SG", "CA")]
            d_428_481 = round(dist(asp_od2, c481_sg[0]), 2) if c481_sg else ""
            summary_rows.append({
                "pdb_id": pid,
                "resolution_A": res_a,
                "method": method,
                "release_date": rel_dt,
                "domain_class": dclass,
                "complex": desc,
                "ligand_ccd": "APO",
                "primary_chain": pch,
                "n_asu_chains": 1,
                "residue_span": f"{min(res_nums)}-{max(res_nums)}",
                "n_lig_heavy_atoms": 0,
                "d_A428_or_D428_A": "0.00 (D428)",
                "d_T474_A": "",
                "d_C481_or_S481_A": f"{d_428_481} (D428-C481)",
                "d_L528_or_W528_A": "",
                "d_9YT9_Asp428_clash_A": "REF (A428D)",
                "d_9YT9_CA_RMSD_A": 0.0,
                "d_PH_K12_NZ_A": "",
                "d_PH_R28_A": "",
                "d_PH_Y39_A": "",
                "exit_atom": "",
                "exit_moiety": exit_desc,
                "exit_sasa_A2": "",
                "exit_sasa_pct": "",
                "exit_sasa_mono_pct": "",
                "exit_sasa_asu_delta_pct": "",
                "n_exposed_lys_30A": "",
                "n_exposed_lys_15A": "",
                "nearest_exposed_lys": "",
            })
            print(f"{pid} ({res_a:.2f} A, {dclass:10s}) | APO A428D reference | span={min(res_nums)}-{max(res_nums)}")
            continue

        assert lig, f"Ligand {ccd} not found in {pid}"
        pool_full = [(a[5], VDW.get(a[4], 1.70) + PROBE) for a in prot_full] + [(l[2], VDW.get(l[1], 1.70) + PROBE) for l in lig]
        pool_mono = [(a[5], VDW.get(a[4], 1.70) + PROBE) for a in prot_mono] + [(l[2], VDW.get(l[1], 1.70) + PROBE) for l in lig]

        exit_idx = next(i for i, l in enumerate(lig) if l[0] == exit_nm)
        exit_el, exit_xyz = lig[exit_idx][1], lig[exit_idx][2]
        max_exit = 4.0 * math.pi * (VDW.get(exit_el, 1.70) + PROBE) ** 2

        exit_sasa_full = sasa_atom(exit_xyz, exit_el, pool_full, skip=len(prot_full) + exit_idx)
        exit_pct_full = 100.0 * exit_sasa_full / max_exit
        exit_sasa_mono = sasa_atom(exit_xyz, exit_el, pool_mono, skip=len(prot_mono) + exit_idx)
        exit_pct_mono = 100.0 * exit_sasa_mono / max_exit
        delta_asu = exit_pct_full - exit_pct_mono

        # Residue distances (Kinase hotspots vs PH-domain PIP3 pocket)
        def min_res_dist(res_id: int, atom_filter: str | None = None):
            ratoms = [a[5] for a in prot_mono if a[2] == res_id and (atom_filter is None or a[3] == atom_filter)]
            if not ratoms:
                return ""
            return round(min(dist(p, l[2]) for p in ratoms for l in lig), 2)

        d_428 = min_res_dist(428) if dclass == "Kinase_ATP" else "ORTHOGONAL"
        d_474 = min_res_dist(474) if dclass == "Kinase_ATP" else "ORTHOGONAL"
        d_481 = min_res_dist(481) if dclass == "Kinase_ATP" else "ORTHOGONAL"
        d_528 = min_res_dist(528) if dclass == "Kinase_ATP" else "ORTHOGONAL"

        d_k12 = min_res_dist(12, "NZ") if dclass == "PH_Domain" else ""
        d_r28 = min_res_dist(28) if dclass == "PH_Domain" else ""
        d_y39 = min_res_dist(39) if dclass == "PH_Domain" else ""

        # Direct 3D Kabsch superposition of 9YT9 (A428D) onto kinase complexes
        clash_d = "ORTHOGONAL"
        clash_rmsd = ""
        if dclass == "Kinase_ATP":
            ca_t = {sq: np.array(xyz) for _, _, sq, an, _, xyz in prot_mono if an == "CA"}
            common = sorted(set(ca_9yt9) & set(ca_t))
            P = np.array([ca_9yt9[s] for s in common])
            Q = np.array([ca_t[s] for s in common])
            R, cp, cq, rmsd = kabsch_align(P, Q)
            clash_rmsd = round(rmsd, 2)
            md_c = min(
                float(np.linalg.norm(((xyz - cp) @ R.T + cq) - np.array(l[2])))
                for _, xyz in asp428_atoms for l in lig
            )
            clash_d = round(md_c, 2)

        # Exposed surface lysines (SC SASA >= 40 A^2, NZ within 30 A of exit atom)
        # Exclude Lys12 ONLY for counting non-occupied ubiquitination lysines in covalent PH adducts?
        # Keep ALL lysines in CSV with explicit covalent/occupied annotation so downstream analysis is 100% transparent!
        lys_groups = defaultdict(list)
        for idx_p, a in enumerate(prot_full):
            if a[1] == "LYS" and a[0] == pch:
                lys_groups[(a[0], a[2])].append((idx_p, a))

        lys_records = []
        for (ch, sq), items in sorted(lys_groups.items()):
            nz = [it[1][5] for it in items if it[1][3] == "NZ"]
            if not nz:
                continue
            d_nz = dist(exit_xyz, nz[0])
            if d_nz > 30.0:
                continue
            sc_sasa = 0.0
            for idx_p, a in items:
                if a[3] not in ("N", "CA", "C", "O"):
                    sc_sasa += sasa_atom(a[5], a[4], pool_full, skip=idx_p)
            is_k12_occupied = (dclass == "PH_Domain" and sq == 12)
            rec = {
                "pdb_id": pid,
                "domain_class": dclass,
                "ligand_ccd": ccd,
                "exit_atom": exit_nm,
                "chain": ch,
                "residue": f"K{sq}",
                "res_num": sq,
                "dist_exit_to_NZ_A": round(d_nz, 2),
                "sc_sasa_A2": round(sc_sasa, 1),
                "exposed_ge40": sc_sasa >= 40.0,
                "pocket_occupied_k12": is_k12_occupied,
                "available_ub_acceptor": (sc_sasa >= 40.0 and not is_k12_occupied),
            }
            lys_records.append(rec)
            lysine_csv_rows.append(rec)

        avail_30 = [r for r in lys_records if r["available_ub_acceptor"]]
        avail_15 = [r for r in avail_30 if r["dist_exit_to_NZ_A"] <= 15.0]
        avail_30.sort(key=lambda r: r["dist_exit_to_NZ_A"])
        nearest_str = (
            f"{avail_30[0]['residue']} ({avail_30[0]['dist_exit_to_NZ_A']:.1f} A, {avail_30[0]['sc_sasa_A2']:.0f} A^2)"
            if avail_30 else "None"
        )
        lysine_json[f"{pid}_{ccd}"] = lys_records

        summary_rows.append({
            "pdb_id": pid,
            "resolution_A": res_a,
            "method": method,
            "release_date": rel_dt,
            "domain_class": dclass,
            "complex": desc,
            "ligand_ccd": ccd,
            "primary_chain": pch,
            "n_asu_chains": 1 + len(ex_chs),
            "residue_span": f"{min(res_nums)}-{max(res_nums)}",
            "n_lig_heavy_atoms": len(lig),
            "d_A428_or_D428_A": d_428,
            "d_T474_A": d_474,
            "d_C481_or_S481_A": d_481,
            "d_L528_or_W528_A": d_528,
            "d_9YT9_Asp428_clash_A": clash_d,
            "d_9YT9_CA_RMSD_A": clash_rmsd,
            "d_PH_K12_NZ_A": d_k12,
            "d_PH_R28_A": d_r28,
            "d_PH_Y39_A": d_y39,
            "exit_atom": exit_nm,
            "exit_moiety": exit_desc,
            "exit_sasa_A2": round(exit_sasa_full, 1),
            "exit_sasa_pct": round(exit_pct_full, 1),
            "exit_sasa_mono_pct": round(exit_pct_mono, 1),
            "exit_sasa_asu_delta_pct": round(delta_asu, 1),
            "n_exposed_lys_30A": len(avail_30),
            "n_exposed_lys_15A": len(avail_15),
            "nearest_exposed_lys": nearest_str,
        })
        print(
            f"{pid} ({res_a:.2f} A, {dclass:10s}, {ccd:5s}) | exit {exit_nm:3s}={exit_pct_full:4.1f}% (mono {exit_pct_mono:4.1f}%, dASU={delta_asu:+.1f}%) | "
            f"Asp428_clash={str(clash_d):10s} | availLys<=30A={len(avail_30):2d} (<=15A:{len(avail_15):2d}) | nearest={nearest_str}"
        )

    out_sum = BASE_DIR / "btk_pdb_sasa_summary.csv"
    with open(out_sum, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    out_lys = BASE_DIR / "btk_pdb_lysines.csv"
    with open(out_lys, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(lysine_csv_rows[0].keys()))
        w.writeheader()
        w.writerows(lysine_csv_rows)

    (CACHE_DIR / "btk_pdb_lysines.json").write_text(json.dumps(lysine_json, indent=2), encoding="utf-8")
    print(f"\nSaved {out_sum} ({len(summary_rows)} structures) and {out_lys} ({len(lysine_csv_rows)} lysine records)")


if __name__ == "__main__":
    main()
