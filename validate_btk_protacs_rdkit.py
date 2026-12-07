"""RDKit physicochemical validation, programmatic CCD exit-atom & stereochemical verification, and 300-DPI 2D structure rendering for BTK clinical/PH scaffolds and 6 PROTACs."""

import csv
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdCoordGen, rdDepictor, rdMolDescriptors

import pdb_btk_structure_sasa as sasa_mod

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact RCSB CCD canonical SMILES verified verbatim from RCSB chemcomp API:
#   - 8FLL/8FLN (Y7W): pirtobrutinib — (S) stereocenter
#   - 6E4F (HRA): nemtabrutinib / ARQ-531 — (R, S) tetrahydropyran stereocenters
#   - 9T1T (A1JS0): (6R)-6-(2-bromo-6-chlorophenyl)-4,5,6,7-tetrahydro-1-benzofuran-3-carboxylic acid — (R) stereocenter
#   - 9RN5 (A1JR3): (6S)-6-(4-bromothiophen-2-yl)-4,5,6,7-tetrahydro-1-benzofuran-3-carboxylic acid — (S) stereocenter
PIRTO_SMI = "COc1ccc(F)cc1C(=O)NCc1ccc(-c2nn([C@@H](C)C(F)(F)F)c(N)c2C(N)=O)cc1"
NEMTA_SMI = "O=C(c1ccc(Oc2ccccc2)cc1Cl)c1c[nH]c2ncnc(N[C@@H]3CC[C@@H](CO)OC3)c12"
PH9T1T_SMI = "O=C(O)c1coc2c1CC[C@@H](c1c(Cl)cccc1Br)C2"
PH9RN5_SMI = "O=C(O)c1coc2c1CC[C@H](c1cc(Br)cs1)C2"

# Intact FDA clinical covalent references (open-warhead oral drugs; crystal structures 6J6M/8FD9/5P9J contain reduced C481 covalent adducts):
ZANU_ORAL_SMI = "C=CC(=O)N1CCC([C@@H]2CCNc3n2nc(-c2ccc(Oc4ccccc4)cc2)c3C(N)=O)CC1"
ACALA_ORAL_SMI = "CC#CC(=O)N1CCC[C@H]1c1nc(-c2ccc(C(=O)Nc3ccccn3)cc2)c2c(N)nccn12"
IBRU_ORAL_SMI = "C=CC(=O)N1CCC[C@@H](n2nc(-c3ccc(Oc4ccccc4)cc3)c3c(N)ncnc32)C1"

# Standard E3 ligase recruiter building blocks (BasN = 0 via amide-capped piperazine / VHL amide):
#  - Lenalidomide C5-piperazine (intentionally racemic glutarimide stereocenter reflecting rapid in vivo epimerization)
#  - VHL VH032 hydroxyproline amide (defined (S,R,S) stereocenters)
CRBN_PIP = "N5CCN(c6ccc7c(c6)CN(C6CCC(=O)NC6=O)C7=O)CC5"
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6"

# Anchored directly onto 160-point Shrake-Rupley SASA-verified solvent-front CCD exit atoms, preserving EXACT CCD stereochemistry:
#  - Series 1 (Novel PH-Domain Pan-Mutant Degraders; completely orthogonal to kinase C481S/T474I/L528W/A428D):
#      * 9T1T (A1JS0) C4 furan C2 methine (19.4% SASA; d(K12.NZ)=5.13 A; 0.0% dimer occlusion; (6R) preserved)
#      * 9RN5 (A1JR3) C3 furan C2 methine (20.6% SASA; d(K12.NZ)=4.44 A; 0.0% dimer occlusion; (6S) preserved)
PROTAC_1_SMI = f"O=C(O)c1c(COCC(=O){CRBN_PIP})oc2c1CC[C@@H](c1c(Cl)cccc1Br)C2"
PROTAC_2_SMI = f"O=C(O)c1c(COC{VHL_AMIDE})oc2c1CC[C@H](c1cc(Br)cs1)C2"

#  - Series 2 (Pirtobrutinib 8FLL/8FLN Non-Covalent Kinase-Domain Controls; C481S-active, A428D-clashing; (S) preserved):
#      * 8FLL/8FLN (Y7W) C28 trifluoropropyl terminal methyl (17.5% WT / 18.8% C481S SASA)
PROTAC_3_SMI = f"COc1ccc(F)cc1C(=O)NCc1ccc(-c2nn([C@@H](COCC(=O){CRBN_PIP})C(F)(F)F)c(N)c2C(N)=O)cc1"
PROTAC_4_SMI = f"COc1ccc(F)cc1C(=O)NCc1ccc(-c2nn([C@@H](COC{VHL_AMIDE})C(F)(F)F)c(N)c2C(N)=O)cc1"

#  - Series 3 (Nemtabrutinib 6E4F Non-Covalent Kinase-Domain Controls; C481S-active, A428D-clashing; (R, S) preserved):
#      * 6E4F (HRA) O tetrahydropyran hydroxymethyl OH (17.5% SASA; adjacent C 23.1% SASA)
PROTAC_5_SMI = f"O=C(c1ccc(Oc2ccccc2)cc1Cl)c1c[nH]c2ncnc(N[C@@H]3CC[C@@H](COCC(=O){CRBN_PIP})OC3)c12"
PROTAC_6_SMI = f"O=C(c1ccc(Oc2ccccc2)cc1Cl)c1c[nH]c2ncnc(N[C@@H]3CC[C@@H](COC{VHL_AMIDE})OC3)c12"

# Tuple: (name, smiles, series, warhead, e3_ligase, ref_pdb, ref_ccd, pri_ch, ex_chs, expected_exit_atom, expected_chiral_tags, show_panel_a, design_note)
CANDIDATES = [
    ("PH Lead 9T1T (Ref, A1JS0)", PH9T1T_SMI, "Ref Crystal (PH-Domain)", "9T1T A1JS0 (PH)", "None",
     None, None, None, None, None, ["R"], True,
     "Nov 2026 (6R) PH-domain PIP3-pocket lead (1.96 A); domain-orthogonal to A428D/L528W/T474I/C481S"),
    ("PH Lead 9RN5 (Ref, A1JR3)", PH9RN5_SMI, "Ref Crystal (PH-Domain)", "9RN5 A1JR3 (PH)", "None",
     None, None, None, None, None, ["S"], True,
     "Aug 2026 (6S) PH-domain bromothiophene lead (1.83 A); K12-site core with open C3 exit (20.6%)"),
    ("Pirtobrutinib (Ref, 8FLL)", PIRTO_SMI, "Ref Clinical (FDA)", "Pirtobrutinib (Y7W)", "None",
     None, None, None, None, None, ["S"], True,
     "FDA (S) non-covalent BTKi (C481S-active; 2.16 A Asp428 clash in 9YT9); C28 exit 17.5%"),
    ("Nemtabrutinib (Ref, 6E4F)", NEMTA_SMI, "Ref Clinical (Ph3)", "Nemtabrutinib (HRA)", "None",
     None, None, None, None, None, ["R", "S"], True,
     "Phase 3 (R,S) non-covalent BTKi (C481S-active; 2.57 A Asp428 clash in 9YT9); O exit 17.5%"),
    ("Zanubrutinib (Oral Ref)", ZANU_ORAL_SMI, "Ref Clinical (FDA)", "Zanubrutinib (Oral)", "None",
     None, None, None, None, None, ["S"], False,
     "FDA 2nd-gen covalent BTKi (intact oral acrylamide; 6J6M contains C481 covalent adduct)"),
    ("Acalabrutinib (Oral Ref)", ACALA_ORAL_SMI, "Ref Clinical (FDA)", "Acalabrutinib (Oral)", "None",
     None, None, None, None, None, ["S"], False,
     "FDA 2nd-gen covalent BTKi (intact oral butynamide; 8FD9 contains C481 covalent adduct)"),
    ("Ibrutinib (Oral Ref)", IBRU_ORAL_SMI, "Ref Clinical (FDA)", "Ibrutinib (Oral)", "None",
     None, None, None, None, None, ["R"], False,
     "FDA 1st-gen covalent BTKi (intact oral acrylamide; 5P9J contains C481 covalent adduct)"),
    ("BTK-PROTAC-1 (PH-9T1T-CRBN)", PROTAC_1_SMI,
     "Series 1 (PH-Domain Pan-Mutant)", "9T1T A1JS0 (C4)", "CRBN (Lenalidomide C5)",
     "9T1T", "A1JS0", "C", ["A", "G", "J"], "C4", ["?", "R"], False,
     "Domain-orthogonal (6R) PH-domain CRBN degrader at furan C4 (19.4% SASA, dASU=0%); lowest MW (754.0 Da); racemic glutarimide; BasN=0"),
    ("BTK-PROTAC-2 (PH-9RN5-VHL)", PROTAC_2_SMI,
     "Series 1 (PH-Domain Pan-Mutant)", "9RN5 A1JR3 (C3)", "VHL (VH032)",
     "9RN5", "A1JR3", "A", ["B", "C", "D"], "C3", ["S", "R", "S", "S"], False,
     "Domain-orthogonal (6S) PH-domain non-IMiD VHL degrader at furan C3 (20.6% SASA, dASU=0%); compact MW (827.8 Da); BasN=0"),
    ("BTK-PROTAC-3 (Pirto-CRBN)", PROTAC_3_SMI,
     "Series 2 (Pirtobrutinib Kinase)", "Pirtobrutinib (8FLL C28)", "CRBN (Lenalidomide C5)",
     "8FLL", "Y7W", "A", [], "C28", ["S", "?"], False,
     "Kinase-domain (S) control at Y7W C28 (17.5% WT / 18.8% C481S); A428D-clashing (2.16 A); racemic glutarimide; BasN=0"),
    ("BTK-PROTAC-4 (Pirto-VHL)", PROTAC_4_SMI,
     "Series 2 (Pirtobrutinib Kinase)", "Pirtobrutinib (8FLL C28)", "VHL (VH032)",
     "8FLL", "Y7W", "A", [], "C28", ["S", "S", "R", "S"], False,
     "Kinase-domain (S) non-IMiD VHL control at Y7W C28 (17.5% WT); A428D-clashing (2.16 A); BasN=0"),
    ("BTK-PROTAC-5 (Nemta-CRBN)", PROTAC_5_SMI,
     "Series 3 (Nemtabrutinib Kinase)", "Nemtabrutinib (6E4F O)", "CRBN (Lenalidomide C5)",
     "6E4F", "HRA", "A", [], "O", ["R", "S", "?"], False,
     "Kinase-domain (R,S) control at HRA hydroxymethyl O (17.5% SASA; adj C 23.1%); A428D-clashing (2.57 A); BasN=0"),
    ("BTK-PROTAC-6 (Nemta-VHL)", PROTAC_6_SMI,
     "Series 3 (Nemtabrutinib Kinase)", "Nemtabrutinib (6E4F O)", "VHL (VH032)",
     "6E4F", "HRA", "A", [], "O", ["R", "S", "S", "R", "S"], False,
     "Kinase-domain (R,S) non-IMiD VHL control at HRA hydroxymethyl O (17.5% SASA); A428D-clashing (2.57 A); BasN=0"),
]

# Rule-based aliphatic basic-amine filter (sp3 N excluding amides, sulfonamides, aryl-bound N, imides, ureas)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")


def in_silico_physchem_tier(mw, clogp, tpsa, series, e3_ligase):
    if "Ref" in series:
        if clogp >= 5.0 or mw > 500:
            return "Lipophilic Ro5-Borderline Reference"
        return "Ro5 Reference"
    if "PH-Domain" in series:
        if "CRBN" in e3_ligase and mw <= 800 and clogp <= 4.5:
            return "Low-MW bRo5 PH-Domain CRBN (BasN=0)"
        return "Compact bRo5 PH-Domain VHL (Non-IMiD)"
    if "CRBN" in e3_ligase:
        return "bRo5 Kinase-Domain CRBN Control"
    return "High-MW Lipophilic bRo5 Kinase VHL Control"


def cif_ligand_graph(pid: str, ccd: str, pri_ch: str, ex_chs: list[str] | None):
    """Build an RDKit heavy-atom connectivity graph from PDB mmCIF coordinates with exact CCD atom names."""
    cif_p = BASE_DIR / ".cache" / "pdb" / f"{pid}.cif"
    _, lig = sasa_mod.parse_cif_complex(cif_p, ccd, pri_ch, ex_chs)
    rw = Chem.RWMol()
    for anm, el, _ in lig:
        atom = Chem.Atom(el.capitalize())
        atom.SetProp("ccd_name", anm)
        rw.AddAtom(atom)
    for i in range(len(lig)):
        for j in range(i + 1, len(lig)):
            d = sasa_mod.dist(lig[i][2], lig[j][2])
            if lig[i][1] == "BR" or lig[j][1] == "BR":
                max_b = 2.08
            elif lig[i][1] in ("S", "CL") or lig[j][1] in ("S", "CL"):
                max_b = 1.95
            else:
                max_b = 1.72
            if d < max_b:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
    return rw.GetMol()


def verify_protac_exit_atom(mol, pid: str, ccd: str, pri_ch: str, ex_chs: list[str] | None, expected_exit: str) -> str:
    """Assert that the PROTAC linker attaches strictly at the exact CCD exit atom reported in btk_pdb_sasa_summary.csv."""
    ref_g = cif_ligand_graph(pid, ccd, pri_ch, ex_chs)
    pmol_single = Chem.RWMol(mol)
    for b in pmol_single.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in pmol_single.GetAtoms():
        a.SetIsAromatic(False)
    pmol_single = pmol_single.GetMol()

    matches = pmol_single.GetSubstructMatches(ref_g)
    assert matches, f"CCD heavy-atom graph for {pid}/{ccd} not embedded in PROTAC"
    best_attached = None
    for match in matches:
        mset = set(match)
        attached = set()
        for ref_i, p_i in enumerate(match):
            for nb in pmol_single.GetAtomWithIdx(p_i).GetNeighbors():
                if nb.GetIdx() not in mset:
                    attached.add(ref_g.GetAtomWithIdx(ref_i).GetProp("ccd_name"))
        if best_attached is None or len(attached) < len(best_attached):
            best_attached = attached
    assert best_attached == {expected_exit}, (
        f"Exit-atom mismatch for {pid}/{ccd}: PROTAC attaches at {best_attached}, expected {{{expected_exit}}}"
    )
    return next(iter(best_attached))


def verify_ref_ccd_match(mol, pid: str, ccd: str, pri_ch: str, ex_chs: list[str] | None):
    """Verify exact heavy-atom graph isomorphism between reference SMILES and crystal CCD coordinates."""
    ref_g = cif_ligand_graph(pid, ccd, pri_ch, ex_chs)
    m_single = Chem.RWMol(mol)
    for b in m_single.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in m_single.GetAtoms():
        a.SetIsAromatic(False)
    m_single = m_single.GetMol()
    assert m_single.GetNumHeavyAtoms() == ref_g.GetNumHeavyAtoms(), f"{pid}/{ccd} atom count mismatch"
    assert m_single.HasSubstructMatch(ref_g), f"{pid}/{ccd} heavy-atom graph mismatch"


def load_font(size: int, bold: bool = False):
    cands = (
        [
            "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
            "/Library/Fonts/Arial Bold.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        ]
        if bold
        else [
            "/System/Library/Fonts/Supplemental/Arial.ttf",
            "/Library/Fonts/Arial.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        ]
    )
    for fp in cands:
        if Path(fp).exists():
            try:
                return ImageFont.truetype(fp, size)
            except Exception:
                pass
    return ImageFont.load_default()


def render_mol_card(mol, line1: str, line2: str, width: int, height: int) -> Image.Image:
    footer_h = 74
    mol_h = height - footer_h
    m2 = Chem.Mol(mol)
    try:
        rdCoordGen.AddCoords(m2)
    except Exception:
        rdDepictor.Compute2DCoords(m2)
    dopts = Draw.MolDrawOptions()
    dopts.bondLineWidth = 2.4
    dopts.padding = 0.11
    dopts.addStereoAnnotation = True
    mol_img = Draw.MolToImage(m2, size=(width, mol_h), legend="", options=dopts)

    card = Image.new("RGB", (width, height), (255, 255, 255))
    card.paste(mol_img, (0, 0))
    draw = ImageDraw.Draw(card)
    draw.line([(16, mol_h + 2), (width - 16, mol_h + 2)], fill=(226, 232, 240), width=1)
    f1 = load_font(23, bold=True)
    f2 = load_font(20, bold=False)

    b1 = draw.textbbox((0, 0), line1, font=f1)
    w1 = b1[2] - b1[0]
    draw.text(((width - w1) // 2, mol_h + 10), line1, fill=(15, 23, 42), font=f1)

    b2 = draw.textbbox((0, 0), line2, font=f2)
    w2 = b2[2] - b2[0]
    draw.text(((width - w2) // 2, mol_h + 41), line2, fill=(51, 65, 85), font=f2)
    return card


def main():
    for smi, pid, ccd, pch, ex in [
        (PH9T1T_SMI, "9T1T", "A1JS0", "C", ["A", "G", "J"]),
        (PH9RN5_SMI, "9RN5", "A1JR3", "A", ["B", "C", "D"]),
        (PIRTO_SMI,  "8FLL", "Y7W",   "A", []),
        (NEMTA_SMI,  "6E4F", "HRA",   "A", []),
    ]:
        verify_ref_ccd_match(Chem.MolFromSmiles(smi), pid, ccd, pch, ex)
    print("Verified exact heavy-atom isomorphism for all 4 crystal reference warheads (9T1T, 9RN5, 8FLL, 6E4F).")

    rows = []
    panel_a_mols, panel_b_mols = [], []

    for name, smi, series, warhead, e3, ref_pdb, ref_ccd, pch, ex_chs, exp_exit, exp_chiral, show_a, note in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Invalid SMILES for {name}"
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True)

        # Verify exact (R)/(S)/? stereocenter multiset matches CCD + E3 stereochemistry
        got_chiral = sorted(tag for _, tag in Chem.FindMolChiralCenters(mol, includeUnassigned=True))
        assert got_chiral == sorted(exp_chiral), f"Chiral mismatch for {name}: got {got_chiral}, expected {sorted(exp_chiral)}"

        verified_exit = ""
        if ref_pdb is not None:
            verified_exit = verify_protac_exit_atom(mol, ref_pdb, ref_ccd, pch, ex_chs, exp_exit)

        mw = Descriptors.MolWt(mol)
        clogp = Crippen.MolLogP(mol)
        tpsa = rdMolDescriptors.CalcTPSA(mol)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
        fsp3 = rdMolDescriptors.CalcFractionCSP3(mol)
        bas_n = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        tier = in_silico_physchem_tier(mw, clogp, tpsa, series, e3)

        rows.append({
            "name": name,
            "series": series,
            "warhead": warhead,
            "e3_ligase": e3,
            "verified_ccd_exit": f"{ref_pdb}/{ref_ccd} {verified_exit}" if verified_exit else "",
            "canonical_smiles": can_smi,
            "mw_da": round(mw, 2),
            "clogp": round(clogp, 2),
            "tpsa_a2": round(tpsa, 1),
            "hbd": hbd,
            "hba": hba,
            "rot_bonds": rot,
            "fsp3": round(fsp3, 3),
            "basic_aliphatic_n": bas_n,
            "physchem_tier": tier,
            "design_note": note,
        })
        print(
            f"{name:30s} | MW={mw:6.1f} | cLogP={clogp:5.2f} | TPSA={tpsa:5.1f} | "
            f"HBD={hbd:2d} HBA={hba:2d} Rot={rot:2d} BasN={bas_n} | chiral={''.join(got_chiral):5s} | exit={verified_exit or '-':4s}"
        )

        if show_a:
            l2 = f"MW {mw:.1f} Da  |  cLogP {clogp:.2f}  |  TPSA {tpsa:.0f} Å²"
            panel_a_mols.append((mol, name, l2))
        elif ref_pdb is not None:
            l2 = f"MW {mw:.1f} Da  |  cLogP {clogp:.2f}  |  TPSA {tpsa:.0f} Å²  |  Exit {ref_pdb} {verified_exit}  |  BasN={bas_n}"
            panel_b_mols.append((mol, name, l2))

    out_csv = BASE_DIR / "btk_protac_candidates.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {out_csv} ({len(rows)} molecules; all 6 PROTAC exit atoms & stereocenters verified)")

    # Render wide 2-panel 300-DPI Figure 4 (Panel A: 4 warhead references; Panel B: 2x3 PROTAC grid)
    W_CANVAS = 2400
    HDR_H = 74
    CARD_A_W, CARD_A_H = 580, 450
    CARD_B_W, CARD_B_H = 1170, 470
    PAD_Y = 20

    total_h = HDR_H + CARD_A_H + PAD_Y + HDR_H + 3 * CARD_B_H + 4 * PAD_Y
    canvas = Image.new("RGB", (W_CANVAS, total_h), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    f_hdr = load_font(33, bold=True)

    draw.rectangle([(0, 0), (W_CANVAS, HDR_H)], fill=(241, 245, 249))
    draw.text(
        (24, 18),
        "A. RCSB CCD-Verified BTK Warhead References (2026 PH-Domain Allosteric Leads & Non-Covalent Kinase Scaffolds)",
        fill=(15, 23, 42),
        font=f_hdr,
    )
    y = HDR_H + PAD_Y // 2
    for idx, (mol, l1, l2) in enumerate(panel_a_mols):
        card = render_mol_card(mol, l1, l2, CARD_A_W, CARD_A_H)
        x = 20 + idx * (CARD_A_W + 13)
        canvas.paste(card, (x, y))
        draw.rectangle([(x, y), (x + CARD_A_W, y + CARD_A_H)], outline=(203, 213, 225), width=2)

    y_b = y + CARD_A_H + PAD_Y
    draw.rectangle([(0, y_b), (W_CANVAS, y_b + HDR_H)], fill=(241, 245, 249))
    draw.text(
        (24, y_b + 18),
        "B. Six CCD-Verified BTK PROTACs: Novel PH-Domain Pan-Mutant (Series 1) vs. Pirtobrutinib & Nemtabrutinib Controls (Series 2–3)",
        fill=(15, 23, 42),
        font=f_hdr,
    )
    y_grid = y_b + HDR_H + PAD_Y // 2
    for idx, (mol, l1, l2) in enumerate(panel_b_mols):
        row_i, col_i = divmod(idx, 2)
        card = render_mol_card(mol, l1, l2, CARD_B_W, CARD_B_H)
        x = 20 + col_i * (CARD_B_W + 20)
        yc = y_grid + row_i * (CARD_B_H + PAD_Y)
        canvas.paste(card, (x, yc))
        outline = (29, 78, 216) if row_i == 0 else (203, 213, 225)
        w_out = 3 if row_i == 0 else 2
        draw.rectangle([(x, yc), (x + CARD_B_W, yc + CARD_B_H)], outline=outline, width=w_out)

    fig4_p = FIG_DIR / "Figure4_BTK_PROTAC_2D_Structures.png"
    canvas.save(fig4_p, dpi=(300, 300))
    print(f"Saved {fig4_p} ({canvas.size[0]}x{canvas.size[1]} px @ 300 DPI)")


if __name__ == "__main__":
    main()
