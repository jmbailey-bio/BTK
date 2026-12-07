# BTK Verified AI Target-Triage

**Author:** Jacob M. Bailey, Independent Researcher (`jacob.michael.bailey@gmail.com`)  
**ORCID:** [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)  
**Preprint PDF:** [`BTK_Verified_AI_Target_Triage_Preprint.pdf`](BTK_Verified_AI_Target_Triage_Preprint.pdf)  
**Preprint Markdown:** [`BTK_Verified_AI_Target_Triage_Preprint.md`](BTK_Verified_AI_Target_Triage_Preprint.md)

## Overview

End-to-end, fully reproducible multi-modal translational oncology audit of **Bruton's Tyrosine Kinase (`BTK`, `ENSG00000010671`, UniProt `Q06187`)** spanning CLL, MCL, MZL, and ABC-DLBCL across five empirical pillars:

1. **Broad DepMap CRISPR Essentiality (`depmap_btk_analysis.py` → `depmap_btk_codependencies.csv`):** Across `N = 1,208` pan-cancer lines (`N = 56` Mature B-Cell Neoplasms; `N = 8` BTK-dependent led by `KARPAS 1718` `-1.616`), BTK tracks the canonical BCR-to-CBM signalosome (`CARD11` `r = +0.552`, `CD79B` `+0.552`, `BCL10` `+0.549`, `CD79A` `+0.547`, `SYK` `+0.462`, `PAX5` `+0.447`, `PLCG2` `+0.425`, `PIK3CD` `+0.375`), with `MCL1` (`75.0%`, median `-1.205`) and `BCL2L1` (`62.5%`, `-0.647`) outweighing static `BCL2` (`25.0%`, `-0.238`).
2. **Four-Cohort Human B-Cell Malignancy RNA-Seq Audit (`geo_btk_audit.py` → `geo_btk_audit_results.csv`, `N = 199`):** Audits nine `CellGemma` (`cellgemma-e4b-MLX-8bit`) perturbation runs against primary human CLL in vivo LN & PBMC (`GSE136634`, `n = 124`), Dec 2026 MZL/MCL zanubrutinib vs. `BGB-16673` PROTAC (`GSE312595`, `n = 18`), Sep 2026 `TMD8` ABC-DLBCL acalabrutinib + capivasertib (`GSE344915`, `n = 45`), and Sep 2026 MCL `SMARCA2`-knockdown (`GSE326347`, `n = 12`). Refutes universal `-CXCR4` (`9/9` runs), `+CCL3`, and `-SYK`/`-BTG2` sign inversions while validating NF-κB/`MYC` collapse and primary CLL `MCL1` erosion alongside unchanged `BCL2`.
3. **Global & Strictly CLL/MCL/SLL/WM-Stratified OpenFDA FAERS + Real-World DDIs + 2026 FDA Labels (`faers_btk_analysis.py` → `faers_btk_results.csv`):** Quantifies Global (`N = 21,054,159`) and CLL/MCL/SLL/WM (`N = 115,551`) active comparators across pirtobrutinib, zanubrutinib, acalabrutinib, ibrutinib, venetoclax, and obinutuzumab. Identifies zanubrutinib's unlabeled CLL/MCL hypertension signal (`2.98%`, ROR `1.39`, absent from Sep 2026 `Brukinsa` Sec 5), steep DOAC pure ICH elevation (`OR 2.21`, `p = 7.18e-09`; zanubrutinib `OR 7.78` vs. acalabrutinib `OR 0.83`, NS; warfarin vs. DOAC `OR 2.40`, `p = 5.78e-04`), anticoagulant-free CYP3A4 AFib vs. non-CYP3A4 beta-blocker hemorrhage excess (`OR 1.72`, `p = 0.024`), and an 8-report Polish duplicate-patient cluster explaining pirtobrutinib's raw `Ventricular_Arrhythmia_SCD` signal (`13` reports → `6` unique patients).
4. **11-Structure 3D Atomic-Contact, `9YT9` (`A428D`) Superposition & 160-Point Shrake–Rupley SASA (`pdb_btk_structure_sasa.py` → `btk_pdb_sasa_summary.csv`, `btk_pdb_lysines.csv`):** Proves `2.04–2.62 Å` `Asp428` steric clashes across every clinical kinase-domain scaffold (`8FLL`, `8FLN`, `6E4F`, `6J6M`, `8FD9`, `5P9J`, `8GC8`), whereas 2026 PH-domain crystals (`9T1T` `1.96 Å`, `9RN5` `1.83 Å`, `9T3G` `1.95 Å`) are 100% domain-orthogonal to `A428D`/`L528W`/`T474I`/`C481S`, show `0.0%` dimer occlusion (`ΔASU = 0.0%`), and present `7–9` available surface lysines `≤ 30 Å` (`3–5 ≤ 15 Å`, led by `K26` `5.12 Å` and `K53` `6.91 Å`).
5. **RDKit Chemical Validation & CCD-Verified PROTACs (`validate_btk_protacs_rdkit.py` → `btk_protac_candidates.csv`, `Figure4_BTK_PROTAC_2D_Structures.png`):** Programmatically verifies exact PDB mmCIF heavy-atom exit-atom attachment and stereochemistry for six `BasN = 0` PROTACs, led by domain-orthogonal `BTK-PROTAC-1` (`9T1T C4`–CRBN: `MW 754.0 Da`, `cLogP 4.29`, `TPSA 149.7 Å²`) and non-IMiD `BTK-PROTAC-2` (`9RN5 C3`–VHL: `MW 827.8 Da`, `TPSA 171.3 Å²`).

## Reproducibility

All scripts use relative paths (`Path(__file__).resolve().parent`), cache external downloads under `.cache/`, and require no hardcoded local paths:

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
