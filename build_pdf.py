"""Compile BTK_Verified_AI_Target_Triage_Preprint.md into a typeset 300-DPI preprint PDF."""

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "BTK_Verified_AI_Target_Triage_Preprint.md"
PDF_PATH = BASE_DIR / "BTK_Verified_AI_Target_Triage_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_BTK_DepMap_and_GEO_Audit.png": (
        "Figure 1. Broad DepMap Mature B-Cell BTK Co-Dependencies and Four-Cohort Human B-Cell Malignancy RNA-Seq Audit. "
        "(A) Broad DepMap CRISPR essentiality rates (geneEffect < −0.5) and medians across N = 8 BTK-dependent Mature B-Cell "
        "Neoplasm lines (Pearson r across N = 56 Mature B-Cell lines, including ≥17 myeloma lines and 0 CLL BTK-dependent lines; "
        "1,208 pan-cancer lines total), highlighting proximal BCR-signalosome co-dependencies CD79B (r = +0.552), CD79A (+0.547), "
        "SYK (+0.462), PAX5 (+0.447), and PLCG2 (+0.425) alongside 2-line-leveraged CARD11 (+0.552) and BCL10 (+0.549) and pan-2D "
        "survival essentials MCL1 (75.0%, median −1.21) and BCL2L1 (62.5%, −0.65). (B) Empirical log2FC heatmap across four human "
        "cohorts (N = 199 profiles: primary human CLL in vivo LN/PBMC GSE136634, Dec 2026 MZL/MCL zanubrutinib vs. BGB-16673 "
        "PROTAC GSE312595, Sep 2026 TMD8 ABC-DLBCL acalabrutinib + capivasertib GSE344915, and Sep 2026 Z-138 MCL GSE326347), "
        "exposing CellGemma's −CXCR4 (8/9 runs), +CCL3, −SYK, and −BTG2 sign inversions while confirming primary CLL NF-κB/MYC "
        "collapse and MCL1 erosion alongside intact BCL2 (−0.04 to +0.02)."
    ),
    "figures/Figure2_BTK_Stratified_FAERS_Forest_Plot.png": (
        "Figure 2. Strictly CLL/MCL/SLL/WM-Stratified OpenFDA FAERS Active Comparators and Real-World Cardio-Oncology DDIs. "
        "(A) Strictly CLL/MCL/SLL/WM-stratified (N = 115,551) report-level suspect ROR (95% CI, log scale) showing ibrutinib "
        "leading atrial fibrillation (5.59%, ROR 3.85), hypertension (3.12%, ROR 2.37), pure ICH (8-term CNS composite: 1.45%, "
        "ROR 3.42), and broad hemorrhage (19-term composite: 7.48%, ROR 3.66); zanubrutinib matching ibrutinib's hypertension "
        "signal (2.98%, ROR 1.39; tabulated in Sep 2026 Brukinsa §6.1 ALPINE Table 13 [19%/13%] and listed as an arrhythmia risk factor in §5.5, without a standalone "
        "§5 Hypertension Warning); and pirtobrutinib's raw VA/SCD ROR 2.74† driven by 8 probable duplicate filings of 1 Polish "
        "COVID-19/sepsis patient (6 presumed unique cases; deduplicated ROR 1.27, p = 0.486). (B) Exact two-sided Fisher DDIs "
        "(10 strictly CLL/MCL/SLL/WM bars plus the Global AC-excluded CYP3A4 AFib vs. Non-CYP BB bar [OR 1.72, p = 0.024] shown "
        "explicitly beside the strictly CLL/MCL AC-excluded bar [OR 1.45, p = 0.20 NS] and CLL/MCL all-AC ibrutinib bar [OR 1.62, "
        "p = 0.022]), alongside DOAC vs. no AC (ICH OR 2.21, p = 7.2e-09; zanubrutinib OR 7.78; ibrutinib OR 2.15; underpowered "
        "acalabrutinib 2/384 OR 0.83 NS), warfarin vs. DOAC (ICH OR 2.40, p = 5.8e-04), and BTKi + venetoclax neutropenia (OR 1.98)."
    ),
    "figures/Figure3_BTK_3D_PH_Domain_and_Degrader_Map.png": (
        "Figure 3. 1.15–1.96 Å Isolated PH-Domain vs. Kinase-Domain Lysine Geometry and RDKit In-Silico Physicochemical Space. "
        "(A) 160-point Shrake–Rupley side-chain SASA vs. exit-atom distance to available surface lysine NZ amines (≤ 30 Å, "
        "loaded dynamically from tracked btk_pdb_lysines.csv, excluding pocket-occupied K12) contrasting isolated 2026 PH-domain "
        "crystals 9T1T (A1JS0 C4, 19.4% SASA, ΔASU = 0%) and 9RN5 (A1JR3 C3, 20.6% SASA, ΔASU = 0%)—which bypass "
        "A428D/L528W/T474I/C481S and access 7–8 available lysines led by K26 (5.12 Å) and K53 (6.51–6.91 Å; note covalent kinase "
        "6J6M has 11 ≤ 30 Å)—against non-covalent kinase controls pirtobrutinib (8FLL C28) and nemtabrutinib (6E4F O), both "
        "clashing with Asp428 in 9YT9 (2.16–2.57 Å). (B) RDKit exact TPSA vs. Crippen cLogP in-silico prioritization map for "
        "intact 4-oxo free-drug PH leads, clinical BTKis, and six anchored PROTACs (BasN = 0), placing BTK-PROTAC-1 (PH-9T1T-CRBN; "
        "MW 768.0 Da, cLogP 3.93, TPSA 166.8 Å²) inside the compact lower-cLogP bRo5 computational priority zone."
    ),
    "figures/Figure4_BTK_PROTAC_2D_Structures.png": (
        "Figure 4. RDKit-Validated 2D Chemical Structures of Intact 4-Oxo 2026 PH-Domain Leads, Clinical BTK Inhibitors, and Six "
        "Anchored BTK PROTACs. (A) Top row shows intact free-drug warheads: reversible-covalent 4-oxo-4,5,6,7-tetrahydro-1-"
        "benzofuran-3-carboxylic acids with restored C4=O ketones matching 3D crystal stereochemistry in 9T1T (A1JS0, C8=O, 6R) "
        "and 9RN5 (A1JR3, C6=O, 6R), plus non-covalent pirtobrutinib (8FLL Y7W, S) and nemtabrutinib (6E4F HRA, R,S). (B) Bottom "
        "three rows show Series 1 domain-orthogonal intact-4-oxo PH-domain prototypes (BTK-PROTAC-1 at 9T1T C4–CRBN and non-IMiD "
        "BTK-PROTAC-2 at 9RN5 C3–VHL, blue border) versus kinase-domain controls programmatically verified at 8FLL Y7W C28 "
        "(BTK-PROTAC-3/4) and 6E4F HRA O (BTK-PROTAC-5/6), all aligned horizontally with BasN = 0."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_BTK_DepMap_and_GEO_Audit\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_BTK_DepMap_and_GEO_Audit.png", 3.55),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_BTK_Stratified_FAERS_Forest_Plot\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_BTK_Stratified_FAERS_Forest_Plot.png", 3.65),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_BTK_3D_PH_Domain_and_Degrader_Map\.png</a>, and <strong>Figure 4</strong>, <a[^>]*>Figure4_BTK_PROTAC_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_BTK_3D_PH_Domain_and_Degrader_Map.png", 3.55),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"

    marker = "<h3>4.2 Immediate Clinical Cardio-Oncology"
    assert marker in html, "Missing Section 4.2 marker for Figure 4 placement"
    fig4_html = make_figure_html("figures/Figure4_BTK_PROTAC_2D_Structures.png", 5.85)
    html = html.replace(marker, fig4_html + "\n" + marker, 1)
    return html


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)

    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>\*(Strict|BH-FDR)", r'<p class="table-footnote"><em>*\1', html)
    # Give References <ol> compact publication styling so all 26 refs fit cleanly without a sparse trailing page
    html = re.sub(r"(<h2>5\. Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="left-p">', html, count=1)
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html, count=1)

    idx = [0]
    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)

    # Prevent mid-CI wrapping inside Table 3 by wrapping every (lo–hi) CI in white-space:nowrap
    def fix_tbl3(m):
        block = m.group(0)
        block = re.sub(
            r"\((\d+\.\d+–\d+\.\d+)\)",
            r'<span class="ci-nowrap">(\1)</span>',
            block,
        )
        return block

    html = re.sub(r'<table class="tbl tbl-3">.*?</table>', fix_tbl3, html, flags=re.DOTALL)

    # Prevent awkward unit/metric line breaks (e.g., 60.7 Å², ROR 1.39, OR 2.40, 768.0 Da, BasN = 0)
    html = re.sub(r"(\d)\s+(Å²|Å|Da|nM|µM)", r"\1&nbsp;\2", html)
    html = re.sub(r"\b(ROR|OR)\s+(<strong>)?(\d)", r"\1&nbsp;\2\3", html)
    html = html.replace("BasN = 0", "BasN&nbsp;=&nbsp;0")

    # Keep short <code> pills, p-values, PMIDs, and signed tokens non-wrapping so exponents & minus signs never split
    def wrap_short_code(m):
        inner = m.group(1)
        if len(inner) <= 24 and (
            " " not in inner.replace("\u00a0", "").replace("&nbsp;", "")
            or re.match(r"^(p\s*=|q\s*=|r\s*=|N\s*=|n\s*=|OR[\s&]|ROR[\s&]|IC025|PMID:|MW\s|cLogP|TPSA|BasN|HBD|HBA|Rot|medDur)", inner)
        ):
            return f'<code class="nowrap">{inner}</code>'
        if ", " in inner and len(inner) <= 90:
            parts = [f'<span class="ci-nowrap">{p.strip()}</span>' for p in inner.split(",")]
            return "<code>" + ", ".join(parts) + "</code>"
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.54in 0.54in 0.60in 0.54in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.85pt;
  line-height: 1.40;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 13.0pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 8pt 0;
  padding-bottom: 6pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.7pt;
  color: #0f172a;
  margin: 10.5pt 0 4.5pt 0;
  padding-bottom: 2.5pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.4pt;
  color: #1e3a8a;
  margin: 8.5pt 0 3.5pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
h3.sec-break { break-before: page; page-break-before: always; margin-top: 0; }
p { margin: 0 0 5.6pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.44; }
p.left-p { text-align: left; hyphens: none; }
p.table-title { margin: 8pt 0 3pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-title-break { break-before: page; page-break-before: always; margin-top: 0; }
p.table-footnote { font-size: 7.25pt; line-height: 1.32; color: #334155; text-align: left; hyphens: none; margin: -5pt 0 8pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 8pt 0; }
ul, ol { margin: 3pt 0 6pt 0; padding-left: 16pt; }
li { margin-bottom: 2.8pt; text-align: left; }
ol.refs-list { font-size: 7.35pt; line-height: 1.23; margin-top: 2pt; }
ol.refs-list li { margin-bottom: 1.15pt; }
ol.refs-list code { font-size: 6.4pt; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.2pt;
  background: #f1f5f9;
  padding: 0.4pt 1.8pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
  hyphens: none;
}
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 4pt 0 9pt 0;
  font-size: 6.9pt;
  line-height: 1.26;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 3.2pt 3.4pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; }
table.tbl td {
  padding: 2.9pt 3.4pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }

/* Table 1: 5 columns */
table.tbl-1 th:nth-child(1) { width: 14.5%; }
table.tbl-1 th:nth-child(2) { width: 21.0%; }
table.tbl-1 th:nth-child(3) { width: 17.5%; }
table.tbl-1 th:nth-child(4) { width: 32.5%; }
table.tbl-1 th:nth-child(5) { width: 14.5%; }

/* Table 2: 7 columns (Gene + 6 GEO arms) */
table.tbl-2 { font-size: 6.6pt; }
table.tbl-2 th:nth-child(1) { width: 19.0%; }
table.tbl-2 th:nth-child(n+2) { width: 13.5%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; }

/* Table 3: 6 columns (Stratum/Drug + 5 AE clusters) */
table.tbl-3 { font-size: 6.4pt; }
table.tbl-3 th:nth-child(1) { width: 15.5%; }
table.tbl-3 th:nth-child(n+2) { width: 16.9%; }

/* Table 4: 10 columns (RDKit PROTACs + SMILES) */
table.tbl-4 { font-size: 5.8pt; line-height: 1.19; }
table.tbl-4 th, table.tbl-4 td { padding: 2.0pt 2.4pt; }
table.tbl-4 code { font-size: 5.0pt; padding: 0.2pt 0.8pt; white-space: normal; overflow-wrap: anywhere; }
table.tbl-4 td:nth-child(3) code { word-break: break-all; }
table.tbl-4 th:nth-child(1) { width: 12.8%; }
table.tbl-4 th:nth-child(2) { width: 10.6%; }
table.tbl-4 th:nth-child(3) { width: 24.4%; }
table.tbl-4 th:nth-child(4) { width: 6.4%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 5.2%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 6.2%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 4.1%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 4.1%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 4.4%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 21.8%; }
table.tbl-4 td:nth-child(2),
table.tbl-4 th:nth-child(n+4):nth-child(-n+9),
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { white-space: nowrap; }
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { text-align: right; }

figure.pub-fig {
  margin: 6.5pt 0 8.5pt 0;
  padding: 5pt 6pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 4pt auto; }
figure.pub-fig figcaption { font-size: 7.25pt; line-height: 1.32; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>BTK Verified AI Target-Triage Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    try:
        import pymupdf
        doc = pymupdf.open(PDF_PATH)
        doc.set_metadata({
            "title": "Verified AI Target-Triage of Bruton's Tyrosine Kinase (BTK)",
            "author": "Jacob M. Bailey",
            "subject": "BTK Multi-Cohort Transcriptomics, Stratified OpenFDA FAERS, 3D Structural SASA & PH-Domain PROTAC Blueprint",
            "keywords": "BTK, CLL, MCL, A428D, pirtobrutinib, zanubrutinib, acalabrutinib, ibrutinib, OpenFDA FAERS, PH domain, PROTAC",
        })
        tmp_pdf = PDF_PATH.with_suffix(".meta.pdf")
        doc.save(tmp_pdf, deflate=True)
        doc.close()
        tmp_pdf.replace(PDF_PATH)
    except Exception:
        pass
    print(f"Compiled PDF: {PDF_PATH} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
