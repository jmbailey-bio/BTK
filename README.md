# BTK Verified AI Target-Triage

Not yet passed internal AI review.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24913422.svg)](https://doi.org/10.5281/zenodo.24913422)

**Author:** Jacob M. Bailey, Independent Researcher (`jacob.michael.bailey@gmail.com`)  
**ORCID:** [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)  
**Preprint DOI:** [10.5281/zenodo.24913422](https://doi.org/10.5281/zenodo.24913422)  
**Preprint PDF:** [`BTK_Verified_AI_Target_Triage_Preprint.pdf`](BTK_Verified_AI_Target_Triage_Preprint.pdf)  
**Preprint Markdown:** [`BTK_Verified_AI_Target_Triage_Preprint.md`](BTK_Verified_AI_Target_Triage_Preprint.md)

## Overview

End-to-end, fully reproducible multi-modal translational oncology audit of **Bruton's Tyrosine Kinase (`BTK`, `ENSG00000010671`, UniProt `Q06187`)** spanning CLL, MCL, MZL, and ABC-DLBCL across five empirical pillars:

1. **Broad DepMap CRISPR Essentiality (`depmap_btk_analysis.py` → `depmap_btk_codependencies.csv`):** Across `N = 1,208` pan-cancer lines (`N = 56` Mature B-Cell Neoplasms; `N = 8` BTK-dependent led by `KARPAS 1718` `-1.616`), BTK tracks proximal BCR-signalosome co-dependencies (`CD79B` `r = +0.552`, `CD79A` `+0.547`, `SYK` `+0.462`, `PAX5` `+0.447`, `PLCG2` `+0.425`), while lineage and outlier sensitivity audits disclose `≥17/56` multiple myeloma lines, `0/8` CLL BTK-dependent lines, and 2-line outlier leverage (`KARPAS 1718`/`RI-1`) behind `CARD11` (`+0.552 → -0.006`) and `BCL10` (`+0.549 → -0.023`).
2. **Four-Cohort Human B-Cell Malignancy RNA-Seq Audit (`geo_btk_audit.py` → `geo_btk_audit_results.csv`, `N = 199`):** Audits all nine `CellGemma` (`cellgemma-e4b-MLX-8bit`) perturbation runs against primary human CLL in vivo LN & PBMC (`GSE136634`, `n = 124`), Dec 2026 MZL/MCL zanubrutinib vs. `BGB-16673` (`tacabrutideg`) PROTAC (`GSE312595`, `n = 18`), Sep 2026 `TMD8` ABC-DLBCL acalabrutinib + capivasertib (`GSE344915`, `n = 45`), and Sep 2026 MCL `SMARCA2`-knockdown (`GSE326347`, `n = 12`). Exposes `-CXCR4` (`8/9` runs; `8/8` BTK/BCL2-axis runs), `+CCL3`, and `-SYK`/`-BTG2` sign inversions while confirming primary CLL NF-κB/`MYC` collapse and `MCL1` erosion alongside unchanged `BCL2` (`-0.04` to `+0.02`).
3. **Global & Strictly CLL/MCL/SLL/WM-Stratified OpenFDA FAERS + Real-World DDIs + 2025–2026 FDA Labels (`faers_btk_analysis.py` → `faers_btk_results.csv`):** Quantifies Global (`N = 21,054,159`) and CLL/MCL/SLL/WM (`N = 115,551`) active comparators across pirtobrutinib, zanubrutinib, acalabrutinib, ibrutinib, venetoclax, and obinutuzumab alongside full-text FDA labels (`Sections 4, 5, 6.1, 7`). Highlights zanubrutinib's ibrutinib-level CLL/MCL hypertension signal (`2.98%`, ROR `1.39`, explicitly tabulated in Sep 2026 `Brukinsa` §6.1 `ALPINE` Table 13 [`19%`/`13%`] and listed as an arrhythmia risk factor in §5.5, without a standalone §5 Hypertension Warning matching `Imbruvica` §5.4), DOAC/warfarin pure ICH associations (DOAC vs. no AC `OR 2.21`, `p = 7.18e-09`; warfarin vs. DOAC `OR 2.40`, proportion ratio `2.31`, `p = 5.78e-04`; hypothesis-generating agent divergence `zanubrutinib + DOAC` `6/98` `OR 7.78` vs. underpowered `acalabrutinib + DOAC` `2/384` `OR 0.83` [`0.20–3.41`], NS), CYP3A4 AFib vs. non-CYP3A4 beta-blocker broad hemorrhage (Global AC-excluded `OR 1.72`, `p = 0.024`; pooled CLL/MCL AC-excluded `OR 1.45`, `p = 0.195` NS; ibrutinib CLL/MCL all-AC `OR 1.62`, `p = 0.022`, with `39/40` Global / `30/31` CLL/MCL events on ibrutinib), and an 8-report probable Polish duplicate cluster explaining pirtobrutinib's raw `Ventricular_Arrhythmia_SCD` signal (`13` reports → `6` presumed unique cases; deduplicated CLL/MCL ROR `1.27`, `p = 0.486`).
4. **11-Structure 3D Atomic-Contact, `9YT9` (`A428D`) Superposition & 160-Point Shrake–Rupley SASA (`pdb_btk_structure_sasa.py` → `btk_pdb_sasa_summary.csv`, `btk_pdb_lysines.csv`):** Quantifies `2.13–2.62 Å` `Asp428` steric clashes across all five clinical kinase-domain scaffolds (`8FLL`/`8FLN`, `6E4F`, `6J6M`, `8FD9`, `5P9J`; `2.04 Å` in research pyrazine-amide `8GC8`), whereas 2026 isolated PH-domain crystals (`9T1T` `1.96 Å`, `9RN5` `1.83 Å`, `9T3G` `1.95 Å`) occupy the N-terminal PIP3 pocket structurally orthogonal to `A428D`/`L528W`/`T474I`/`C481S`, show `0.0%` dimer occlusion (`ΔASU = 0.0%`), and present `7–9` available surface lysines `≤ 30 Å` (`3–5 ≤ 15 Å`, led by `K26` `5.12 Å` and `K53` `6.51–6.91 Å`; vs. `4–6` in non-covalent kinase controls and `11` in covalent `6J6M`).
5. **RDKit In-Silico Validation & Intact-`4-Oxo` Anchored PROTACs (`validate_btk_protacs_rdkit.py` → `btk_protac_candidates.csv`, `Figure4_BTK_PROTAC_2D_Structures.png`):** Restores the active free-drug `C4=O` reversible-covalent ketone (`PMID 42130460`) onto the deoxygenated PDB CCD records (`9RN5` covalent `C6–Lys12` imine adduct → restored `C6=O`; `9T1T` `2.47 Å` non-bonded `C8···Lys12` contact → restored `C8=O`) and programmatically verifies exit-atom attachment and stereochemistry for six `BasN = 0` PROTACs, led by computational blueprints `BTK-PROTAC-1` (`9T1T C4`–CRBN: `MW 768.0 Da`, `cLogP 3.93`, `TPSA 166.8 Å²`) and non-IMiD `BTK-PROTAC-2` (`9RN5 C3`–VHL: `MW 841.8 Da`, `TPSA 188.4 Å²`).

## Reproducibility

All scripts use relative paths (`Path(__file__).resolve().parent`), cache external downloads under `.cache/`, and require no hardcoded local paths (`validate_btk_protacs_rdkit.py` also falls back gracefully to tracked `btk_pdb_sasa_summary.csv` if `.cache/pdb/` is absent):

```bash
python3 depmap_btk_analysis.py
python3 geo_btk_audit.py
python3 faers_btk_analysis.py
python3 pdb_btk_structure_sasa.py
python3 validate_btk_protacs_rdkit.py
python3 make_btk_figures.py
python3 build_pdf.py
```

## Figures

* [`figures/Figure1_BTK_DepMap_and_GEO_Audit.png`](figures/Figure1_BTK_DepMap_and_GEO_Audit.png)
* [`figures/Figure2_BTK_Stratified_FAERS_Forest_Plot.png`](figures/Figure2_BTK_Stratified_FAERS_Forest_Plot.png)
* [`figures/Figure3_BTK_3D_PH_Domain_and_Degrader_Map.png`](figures/Figure3_BTK_3D_PH_Domain_and_Degrader_Map.png)
* [`figures/Figure4_BTK_PROTAC_2D_Structures.png`](figures/Figure4_BTK_PROTAC_2D_Structures.png)

## License

MIT License (see [`LICENSE`](LICENSE)).
