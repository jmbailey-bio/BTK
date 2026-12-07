"""RDKit physicochemical validation, programmatic CCD exit-atom & C4=O ketone verification, and 300-DPI 2D structure rendering for BTK clinical/PH scaffolds and 6 PROTACs."""

import csv
import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdCoordGen, rdDepictor, rdMolDescriptors

import pdb_btk_structure_sasa as sasa_mod

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact free-drug canonical SMILES:
#   - 8FLL/8FLN (Y7W): pirtobrutinib — (S) stereocenter (non-covalent; matches crystal CCD verbatim)
#   - 6E4F (HRA): nemtabrutinib / ARQ-531 — (R, S) tetrahydropyran stereocenters (non-covalent; matches crystal CCD verbatim)
#   - 9T1T (A1JS0) & 9RN5 (A1JR3): West et al. (J. Med. Chem. 2026; PMID 42130460) reversible-covalent Lys12-targeting
#       4-oxo-4,5,6,7-tetrahydro-1-benzofuran-3-carboxylic acids. Bound crystal CCD entries (A1JS0/A1JR3) omit the C4=O
#       carbonyl oxygen lost as H2O upon Schiff-base/imine condensation with Lys12 NZ (9T1T C8; 9RN5 C6). Restoring the
#       intact free-drug C4=O ketone preserves the exact 3D crystal C6 enantiomer across both 9T1T (chain C) and 9RN5
#       (chains A-D), which assigns (6R) under CIP priority once C5-C4(=O) outranks C7-C7a(O).
PIRTO_SMI = "COc1ccc(F)cc1C(=O)NCc1ccc(-c2nn([C@@H](C)C(F)(F)F)c(N)c2C(N)=O)cc1"
NEMTA_SMI = "O=C(c1ccc(Oc2ccccc2)cc1Cl)c1c[nH]c2ncnc(N[C@@H]3CC[C@@H](CO)OC3)c12"
PH9T1T_SMI = "O=C(O)c1coc2c1C(=O)C[C@H](c1c(Cl)cccc1Br)C2"
PH9RN5_SMI = "O=C(O)c1coc2c1C(=O)C[C@H](c1cc(Br)cs1)C2"

# Intact FDA clinical covalent references (open-warhead oral drugs; crystal structures 6J6M/8FD9/5P9J contain reduced C481 covalent adducts):
ZANU_ORAL_SMI = "C=CC(=O)N1CCC([C@@H]2CCNc3n2nc(-c2ccc(Oc4ccccc4)cc2)c3C(N)=O)CC1"
ACALA_ORAL_SMI = "CC#CC(=O)N1CCC[C@H]1c1nc(-c2ccc(C(=O)Nc3ccccn3)cc2)c2c(N)nccn12"
IBRU_ORAL_SMI = "C=CC(=O)N1CCC[C@@H](n2nc(-c3ccc(Oc4ccccc4)cc3)c3c(N)ncnc32)C1"

# Standard E3 ligase recruiter building blocks (BasN = 0 via amide-capped piperazine / VHL amide):
#  - Lenalidomide C5-piperazine (intentionally racemic glutarimide stereocenter reflecting rapid in vivo epimerization)
#  - VHL VH032 hydroxyproline amide (defined (S,R,S) stereocenters)
CRBN_PIP = "N5CCN(c6ccc7c(c6)CN(C6CCC(=O)NC6=O)C7=O)CC5"
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6"

# Anchored directly onto 160-point Shrake-Rupley SASA-verified solvent-front CCD exit atoms, preserving exact 3D crystal stereochemistry:
#  - Series 1 (Novel PH-Domain Domain-Orthogonal Prototypes; intact reversible-covalent C4=O warhead; decoupled from kinase A428D/L528W/T474I/C481S):
#      * 9T1T (A1JS0) C4 furan C2 methine (19.4% SASA; d(K12.NZ)=5.13 A; 0.0% dimer occlusion; intact C8=O ketone; (6R))
#      * 9RN5 (A1JR3) C3 furan C2 methine (20.6% SASA; d(K12.NZ)=4.44 A; 0.0% dimer occlusion; intact C6=O ketone; (6R))
PROTAC_1_SMI = f"O=C(O)c1c(COCC(=O){CRBN_PIP})oc2c1C(=O)C[C@H](c1c(Cl)cccc1Br)C2"
PROTAC_2_SMI = f"O=C(O)c1c(COC{VHL_AMIDE})oc2c1C(=O)C[C@H](c1cc(Br)cs1)C2"

#  - Series 2 (Pirtobrutinib 8FLL/8FLN Non-Covalent Kinase-Domain Controls; C481S-active, A428D-clashing; (S) preserved):
#      * 8FLL/8FLN (Y7W) C28 trifluoropropyl terminal methyl (17.5% WT / 18.8% C481S SASA)
PROTAC_3_SMI = f"COc1ccc(F)cc1C(=O)NCc1ccc(-c2nn([C@@H](COCC(=O){CRBN_PIP})C(F)(F)F)c(N)c2C(N)=O)cc1"
PROTAC_4_SMI = f"COc1ccc(F)cc1C(=O)NCc1ccc(-c2nn([C@@H](COC{VHL_AMIDE})C(F)(F)F)c(N)c2C(N)=O)cc1"

#  - Series 3 (Nemtabrutinib 6E4F Non-Covalent Kinase-Domain Controls; C481S-active, A428D-clashing; (R, S) preserved):
#      * 6E4F (HRA) O tetrahydropyran hydroxymethyl OH (17.5% SASA; adjacent C 23.1% SASA)
PROTAC_5_SMI = f"O=C(c1ccc(Oc2ccccc2)cc1Cl)c1c[nH]c2ncnc(N[C@@H]3CC[C@@H](COCC(=O){CRBN_PIP})OC3)c12"
PROTAC_6_SMI = f"O=C(c1ccc(Oc2ccccc2)cc1Cl)c1c[nH]c2ncnc(N[C@@H]3CC[C@@H](COC{VHL_AMIDE})OC3)c12"

# Tuple: (name, smiles, series, warhead, e3_ligase, ref_pdb, ref_ccd, pri_ch, ex_chs, expected_exit_atom, ketone_ccd_atom, expected_chiral_tags, show_panel_a, design_note)
CANDIDATES = [
    ("PH Lead 9T1T (4-oxo, A1JS0)", PH9T1T_SMI, "Ref Crystal (PH-Domain)", "9T1T A1JS0 (4-oxo PH)", "None",
     None, None, None, None, None, "C8", ["R"], True,
     "Nov 2026 (6R) intact 4-oxo-THBF PH-domain lead (1.96 A; C8=O restored from post-condensation CCD); orthogonal to kinase domain"),
    ("PH Lead 9RN5 (4-oxo, A1JR3)", PH9RN5_SMI, "Ref Crystal (PH-Domain)", "9RN5 A1JR3 (4-oxo PH)", "None",
     None, None, None, None, None, "C6", ["R"], True,
     "Aug 2026 (6R) intact 4-oxo-THBF bromothiophene PH lead (1.83 A; C6=O restored from K12 imine CCD; PMID 42130460); open C3 exit (20.6%)"),
    ("Pirtobrutinib (Ref, 8FLL)", PIRTO_SMI, "Ref Clinical (FDA)", "Pirtobrutinib (Y7W)", "None",
     None, None, None, None, None, None, ["S"], True,
     "FDA (S) non-covalent BTKi (C481S-active; 2.16 A Asp428 clash in 9YT9); C28 exit 17.5%"),
    ("Nemtabrutinib (Ref, 6E4F)", NEMTA_SMI, "Ref Clinical (Ph3)", "Nemtabrutinib (HRA)", "None",
     None, None, None, None, None, None, ["R", "S"], True,
     "Phase 3 (R,S) non-covalent BTKi (C481S-active; 2.57 A Asp428 clash in 9YT9); O exit 17.5%"),
    ("Zanubrutinib (Oral Ref)", ZANU_ORAL_SMI, "Ref Clinical (FDA)", "Zanubrutinib (Oral)", "None",
     None, None, None, None, None, None, ["S"], False,
     "FDA 2nd-gen covalent BTKi (intact oral acrylamide; 6J6M contains C481 covalent adduct)"),
    ("Acalabrutinib (Oral Ref)", ACALA_ORAL_SMI, "Ref Clinical (FDA)", "Acalabrutinib (Oral)", "None",
     None, None, None, None, None, None, ["S"], False,
     "FDA 2nd-gen covalent BTKi (intact oral butynamide; 8FD9 contains C481 covalent adduct)"),
    ("Ibrutinib (Oral Ref)", IBRU_ORAL_SMI, "Ref Clinical (FDA)", "Ibrutinib (Oral)", "None",
     None, None, None, None, None, None, ["R"], False,
     "FDA 1st-gen covalent BTKi (intact oral acrylamide; 5P9J contains C481 covalent adduct)"),
    ("BTK-PROTAC-1 (PH-9T1T-CRBN)", PROTAC_1_SMI,
     "Series 1 (PH-Domain Orthogonal)", "9T1T A1JS0 (4-oxo, C4)", "CRBN (Lenalidomide C5)",
     "9T1T", "A1JS0", "C", ["A", "G", "J"], "C4", "C8", ["?", "R"], False,
     "Domain-orthogonal (6R) intact C4=O PH-domain CRBN prototype at furan C4 (19.4% SASA, dASU=0%); MW 768.0 Da, cLogP 3.93, TPSA 166.8 A^2; BasN=0"),
    ("BTK-PROTAC-2 (PH-9RN5-VHL)", PROTAC_2_SMI,
     "Series 1 (PH-Domain Orthogonal)", "9RN5 A1JR3 (4-oxo, C3)", "VHL (VH032)",
     "9RN5", "A1JR3", "A", ["B", "C", "D"], "C3", "C6", ["R", "R", "S", "S"], False,
     "Domain-orthogonal (6R) intact C4=O PH-domain non-IMiD VHL prototype at furan C3 (20.6% SASA, dASU=0%); MW 841.8 Da, TPSA 188.4 A^2; BasN=0"),
    ("BTK-PROTAC-3 (Pirto-CRBN)", PROTAC_3_SMI,
     "Series 2 (Pirtobrutinib Kinase)", "Pirtobrutinib (8FLL C28)", "CRBN (Lenalidomide C5)",
     "8FLL", "Y7W", "A", [], "C28", None, ["S", "?"], False,
     "Kinase-domain (S) control at Y7W C28 (17.5% WT / 18.8% C481S); A428D-clashing (2.16 A); racemic glutarimide; BasN=0"),
    ("BTK-PROTAC-4 (Pirto-VHL)", PROTAC_4_SMI,
     "Series 2 (Pirtobrutinib Kinase)", "Pirtobrutinib (8FLL C28)", "VHL (VH032)",
     "8FLL", "Y7W", "A", [], "C28", None, ["S", "S", "R", "S"], False,
     "Kinase-domain (S) non-IMiD VHL control at Y7W C28 (17.5% WT); A428D-clashing (2.16 A); BasN=0"),
    ("BTK-PROTAC-5 (Nemta-CRBN)", PROTAC_5_SMI,
     "Series 3 (Nemtabrutinib Kinase)", "Nemtabrutinib (6E4F O)", "CRBN (Lenalidomide C5)",
     "6E4F", "HRA", "A", [], "O", None, ["R", "S", "?"], False,
     "Kinase-domain (R,S) control at HRA hydroxymethyl O (17.5% SASA; adj C 23.1%); A428D-clashing (2.57 A); BasN=0"),
    ("BTK-PROTAC-6 (Nemta-VHL)", PROTAC_6_SMI,
     "Series 3 (Nemtabrutinib Kinase)", "Nemtabrutinib (6E4F O)", "VHL (VH032)",
     "6E4F", "HRA", "A", [], "O", None, ["R", "S", "S", "R", "S"], False,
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
            return "Compact bRo5 PH-Domain CRBN (BasN=0)"
        return "Compact bRo5 PH-Domain VHL (Non-IMiD)"
    if "CRBN" in e3_ligase:
        return "bRo5 Kinase-Domain CRBN Control"
    return "High-MW Lipophilic bRo5 Kinase VHL Control"


def load_tracked_sasa_exits() -> dict[tuple[str, str], str]:
    """Load verified (pdb_id, ligand_ccd) -> exit_atom map from tracked btk_pdb_sasa_summary.csv."""
    sasa_csv = BASE_DIR / "btk_pdb_sasa_summary.csv"
    out = {}
    if sasa_csv.exists():
        with open(sasa_csv, encoding="utf-8") as f:
            for r in csv.DictReader(f):
                if r.get("ligand_ccd") and r.get("exit_atom"):
                    out[(r["pdb_id"], r["ligand_ccd"])] = r["exit_atom"]
    return out


def cif_ligand_graph(pid: str, ccd: str, pri_ch: str, ex_chs: list[str] | None):
    """Build an RDKit heavy-atom connectivity graph from PDB mmCIF coordinates with exact CCD atom names."""
    cif_p = BASE_DIR / ".cache" / "pdb" / f"{pid}.cif"
    if not cif_p.exists():
        return None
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


def _to_single_bond_graph(mol):
    m = Chem.RWMol(mol)
    for b in m.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in m.GetAtoms():
        a.SetIsAromatic(False)
    return m.GetMol()


def verify_protac_exit_atom(
    mol,
    pid: str,
    ccd: str,
    pri_ch: str,
    ex_chs: list[str] | None,
    expected_exit: str,
    ketone_ccd_atom: str | None,
    tracked_exits: dict[tuple[str, str], str],
    ref_warhead_smi: str,
) -> str:
    """Assert PROTAC linker attaches strictly at expected_exit (and intact C4=O ketone at ketone_ccd_atom when applicable)."""
    if (pid, ccd) in tracked_exits:
        assert tracked_exits[(pid, ccd)] == expected_exit, (
            f"Tracked SASA CSV exit mismatch for {pid}/{ccd}: CSV={tracked_exits[(pid, ccd)]}, expected={expected_exit}"
        )

    ref_g = cif_ligand_graph(pid, ccd, pri_ch, ex_chs)
    if ref_g is None:
        # Clean-checkout regioisomer-strict fallback when ignored .cache/pdb/ is absent:
        # verify the embedded free-drug warhead's ONLY external heavy-atom attachment is strictly at the mapped exit atom.
        mapped_warheads = {
            ("9T1T", "C4"): "O=C(O)c1[cH:1]oc2c1C(=O)C[C@H](c1c(Cl)cccc1Br)C2",
            ("9RN5", "C3"): "O=C(O)c1[cH:1]oc2c1C(=O)C[C@H](c1cc(Br)cs1)C2",
            ("8FLL", "C28"): "COc1ccc(F)cc1C(=O)NCc1ccc(-c2nn([C@@H]([CH3:1])C(F)(F)F)c(N)c2C(N)=O)cc1",
            ("6E4F", "O"): "O=C(c1ccc(Oc2ccccc2)cc1Cl)c1c[nH]c2ncnc(N[C@@H]3CC[C@@H](C[OH:1])OC3)c12",
        }
        mapped_smi = mapped_warheads.get((pid, expected_exit))
        assert mapped_smi is not None, f"Missing fallback exit mapping for {pid}/{expected_exit}"
        rw_q = Chem.RWMol(Chem.MolFromSmiles(mapped_smi))
        exit_q_idx = None
        for a in rw_q.GetAtoms():
            if a.GetAtomMapNum() == 1:
                exit_q_idx = a.GetIdx()
                a.SetAtomMapNum(0)
                a.SetNoImplicit(False)
                a.SetNumExplicitHs(0)
                a.SetNumRadicalElectrons(0)
        assert exit_q_idx is not None, f"Exit atom map missing in fallback query for {pid}/{expected_exit}"
        warhead_q = rw_q.GetMol()
        warhead_q.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(warhead_q)
        matches = mol.GetSubstructMatches(warhead_q)
        assert matches, f"Warhead {pid}/{ccd} not embedded in PROTAC (fallback check)"
        valid = False
        best_ext = None
        for match in matches:
            mset = set(match)
            ext_q_indices = set()
            for q_i, p_i in enumerate(match):
                for nb in mol.GetAtomWithIdx(p_i).GetNeighbors():
                    if nb.GetIdx() not in mset:
                        ext_q_indices.add(q_i)
            if best_ext is None or len(ext_q_indices) < len(best_ext):
                best_ext = ext_q_indices
            if ext_q_indices == {exit_q_idx}:
                valid = True
                break
        assert valid, (
            f"Regioisomer/exit-atom mismatch for {pid}/{ccd} (fallback check): "
            f"linker attaches at warhead atom indices {best_ext}, expected {{{exit_q_idx}}} ({expected_exit})"
        )
        return expected_exit

    pmol_single = _to_single_bond_graph(mol)
    matches = pmol_single.GetSubstructMatches(ref_g)
    assert matches, f"CCD heavy-atom graph for {pid}/{ccd} not embedded in PROTAC"

    expected_attachments = {expected_exit} | ({ketone_ccd_atom} if ketone_ccd_atom else set())
    verified_match = None
    best_attached = None
    for match in matches:
        mset = set(match)
        attached = {}
        for ref_i, p_i in enumerate(match):
            ccd_nm = ref_g.GetAtomWithIdx(ref_i).GetProp("ccd_name")
            for nb in pmol_single.GetAtomWithIdx(p_i).GetNeighbors():
                if nb.GetIdx() not in mset:
                    bond = mol.GetBondBetweenAtoms(p_i, nb.GetIdx())
                    attached.setdefault(ccd_nm, []).append((mol.GetAtomWithIdx(nb.GetIdx()).GetSymbol(), bond.GetBondType()))
        if best_attached is None or len(attached) < len(best_attached):
            best_attached = set(attached.keys())
        if set(attached.keys()) == expected_attachments:
            if ketone_ccd_atom:
                ket_bonds = attached[ketone_ccd_atom]
                assert ket_bonds == [("O", Chem.BondType.DOUBLE)], (
                    f"Expected intact C4=O double-bonded O at {pid}/{ccd} {ketone_ccd_atom}, got {ket_bonds}"
                )
            verified_match = attached
            break

    assert verified_match is not None, (
        f"Exit/ketone mismatch for {pid}/{ccd}: PROTAC attaches at {best_attached}, expected {expected_attachments}"
    )
    return expected_exit


def verify_ref_ccd_match(mol, pid: str, ccd: str, pri_ch: str, ex_chs: list[str] | None, ketone_ccd_atom: str | None) -> bool:
    """Verify exact heavy-atom graph isomorphism (plus restored C4=O oxygen at ketone_ccd_atom for reversible-covalent PH adducts)."""
    ref_g = cif_ligand_graph(pid, ccd, pri_ch, ex_chs)
    if ref_g is None:
        return False
    m_single = _to_single_bond_graph(mol)
    expected_extra = 1 if ketone_ccd_atom else 0
    assert m_single.GetNumHeavyAtoms() == ref_g.GetNumHeavyAtoms() + expected_extra, (
        f"{pid}/{ccd} heavy-atom count mismatch: {m_single.GetNumHeavyAtoms()} vs {ref_g.GetNumHeavyAtoms() + expected_extra}"
    )
    matches = m_single.GetSubstructMatches(ref_g)
    assert matches, f"{pid}/{ccd} heavy-atom graph mismatch"
    if ketone_ccd_atom:
        ok = False
        for match in matches:
            mset = set(match)
            extra = {}
            for ref_i, p_i in enumerate(match):
                ccd_nm = ref_g.GetAtomWithIdx(ref_i).GetProp("ccd_name")
                for nb in m_single.GetAtomWithIdx(p_i).GetNeighbors():
                    if nb.GetIdx() not in mset:
                        bond = mol.GetBondBetweenAtoms(p_i, nb.GetIdx())
                        extra.setdefault(ccd_nm, []).append((mol.GetAtomWithIdx(nb.GetIdx()).GetSymbol(), bond.GetBondType()))
            if extra == {ketone_ccd_atom: [("O", Chem.BondType.DOUBLE)]}:
                ok = True
                break
        assert ok, f"{pid}/{ccd} missing restored C4=O carbonyl oxygen at {ketone_ccd_atom}"
    return True


def align_2d_horizontal(mol) -> None:
    """Rotate 2D conformer so its longest principal axis lies horizontally, maximizing visual uniformity on wide cards."""
    conf = mol.GetConformer()
    n = mol.GetNumAtoms()
    if n < 3:
        return
    xs = [conf.GetAtomPosition(i).x for i in range(n)]
    ys = [conf.GetAtomPosition(i).y for i in range(n)]
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    theta = 0.5 * math.atan2(2.0 * sxy, sxx - syy)
    cos_t = math.cos(-theta)
    sin_t = math.sin(-theta)
    for i in range(n):
        dx = xs[i] - mx
        dy = ys[i] - my
        conf.SetAtomPosition(i, (dx * cos_t - dy * sin_t, dx * sin_t + dy * cos_t, 0.0))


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


def render_mol_card(mol, line1: str, line2: str, width: int, height: int, horizontal_align: bool = False) -> Image.Image:
    footer_h = 74
    mol_h = height - footer_h
    m2 = Chem.Mol(mol)
    try:
        rdCoordGen.AddCoords(m2)
    except Exception:
        rdDepictor.Compute2DCoords(m2)
    if horizontal_align:
        align_2d_horizontal(m2)
    dopts = Draw.MolDrawOptions()
    dopts.bondLineWidth = 2.4
    dopts.padding = 0.10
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
    tracked_exits = load_tracked_sasa_exits()
    warhead_smi_by_pdb = {
        "9T1T": PH9T1T_SMI,
        "9RN5": PH9RN5_SMI,
        "8FLL": PIRTO_SMI,
        "6E4F": NEMTA_SMI,
    }
    cif_checks = []
    for smi, pid, ccd, pch, ex, ket in [
        (PH9T1T_SMI, "9T1T", "A1JS0", "C", ["A", "G", "J"], "C8"),
        (PH9RN5_SMI, "9RN5", "A1JR3", "A", ["B", "C", "D"], "C6"),
        (PIRTO_SMI,  "8FLL", "Y7W",   "A", [], None),
        (NEMTA_SMI,  "6E4F", "HRA",   "A", [], None),
    ]:
        ok = verify_ref_ccd_match(Chem.MolFromSmiles(smi), pid, ccd, pch, ex, ket)
        cif_checks.append((pid, ok))
    if all(ok for _, ok in cif_checks):
        print("Verified exact mmCIF heavy-atom graphs (including intact C4=O restoration on 9T1T C8 & 9RN5 C6) for all 4 crystal warheads.")
    else:
        print("Local .cache/pdb/*.cif absent; validated exit atoms against tracked btk_pdb_sasa_summary.csv and warhead SMILES.")

    rows = []
    panel_a_mols, panel_b_mols = [], []

    for name, smi, series, warhead, e3, ref_pdb, ref_ccd, pch, ex_chs, exp_exit, ket_atom, exp_chiral, show_a, note in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Invalid SMILES for {name}"
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True)

        # Verify exact (R)/(S)/? stereocenter multiset matches 3D crystal + E3 stereochemistry
        got_chiral = sorted(tag for _, tag in Chem.FindMolChiralCenters(mol, includeUnassigned=True))
        assert got_chiral == sorted(exp_chiral), f"Chiral mismatch for {name}: got {got_chiral}, expected {sorted(exp_chiral)}"

        verified_exit = ""
        if ref_pdb is not None:
            verified_exit = verify_protac_exit_atom(
                mol, ref_pdb, ref_ccd, pch, ex_chs, exp_exit, ket_atom,
                tracked_exits, warhead_smi_by_pdb[ref_pdb],
            )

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
            f"{name:30s} | MW={mw:6.2f} | cLogP={clogp:5.2f} | TPSA={tpsa:5.1f} | "
            f"HBD={hbd:2d} HBA={hba:2d} Rot={rot:2d} BasN={bas_n} | chiral={''.join(got_chiral):5s} | exit={verified_exit or '-':4s}"
        )

        if show_a:
            l2 = f"MW {mw:.1f} Da  |  cLogP {clogp:.2f}  |  TPSA {tpsa:.1f} Å²"
            panel_a_mols.append((mol, name, l2))
        elif ref_pdb is not None:
            l2 = f"MW {mw:.1f} Da  |  cLogP {clogp:.2f}  |  TPSA {tpsa:.1f} Å²  |  Exit {ref_pdb} {verified_exit}  |  BasN={bas_n}"
            panel_b_mols.append((mol, name, l2))

    out_csv = BASE_DIR / "btk_protac_candidates.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {out_csv} ({len(rows)} molecules; all 6 PROTAC exit atoms, intact C4=O ketones & stereocenters verified)")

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
        "A. Free-Drug BTK Warheads (Intact 4-Oxo Reversible-Covalent PH Leads & Non-Covalent Kinase Scaffolds)",
        fill=(15, 23, 42),
        font=f_hdr,
    )
    y = HDR_H + PAD_Y // 2
    for idx, (mol, l1, l2) in enumerate(panel_a_mols):
        card = render_mol_card(mol, l1, l2, CARD_A_W, CARD_A_H, horizontal_align=False)
        x = 20 + idx * (CARD_A_W + 13)
        canvas.paste(card, (x, y))
        draw.rectangle([(x, y), (x + CARD_A_W, y + CARD_A_H)], outline=(203, 213, 225), width=2)

    y_b = y + CARD_A_H + PAD_Y
    draw.rectangle([(0, y_b), (W_CANVAS, y_b + HDR_H)], fill=(241, 245, 249))
    draw.text(
        (24, y_b + 18),
        "B. Six Anchored BTK PROTACs: Intact 4-Oxo PH-Domain Prototypes (Series 1) vs. Kinase-Domain Controls (Series 2–3)",
        fill=(15, 23, 42),
        font=f_hdr,
    )
    y_grid = y_b + HDR_H + PAD_Y // 2
    for idx, (mol, l1, l2) in enumerate(panel_b_mols):
        row_i, col_i = divmod(idx, 2)
        card = render_mol_card(mol, l1, l2, CARD_B_W, CARD_B_H, horizontal_align=True)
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
