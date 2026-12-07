"""Global, strictly CLL/MCL/SLL/WM-stratified, real-world DDI, deduplicated case-level, and full-text 2026 FDA-label OpenFDA FAERS audit for BTK inhibitors."""

import csv
import json
import math
import statistics
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime
from pathlib import Path

from scipy.stats import fisher_exact

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"
API_LABEL = "https://api.fda.gov/drug/label.json"

DRUGS = [
    ("pirtobrutinib", 'patient.drug.openfda.generic_name:"pirtobrutinib"'),
    ("zanubrutinib",  'patient.drug.openfda.generic_name:"zanubrutinib"'),
    ("acalabrutinib", 'patient.drug.openfda.generic_name:"acalabrutinib"'),
    ("ibrutinib",     'patient.drug.openfda.generic_name:"ibrutinib"'),
    ("venetoclax",    'patient.drug.openfda.generic_name:"venetoclax"'),
    ("obinutuzumab",  'patient.drug.openfda.generic_name:"obinutuzumab"'),
]

ALL_BTKI_Q = (
    'patient.drug.openfda.generic_name:"pirtobrutinib" OR '
    'patient.drug.openfda.generic_name:"zanubrutinib" OR '
    'patient.drug.openfda.generic_name:"acalabrutinib" OR '
    'patient.drug.openfda.generic_name:"ibrutinib"'
)

AE_CLUSTERS = {
    "Atrial_Fibrillation": [
        "ATRIAL FIBRILLATION",
        "ATRIAL FLUTTER",
    ],
    "Ventricular_Arrhythmia_SCD": [
        "VENTRICULAR ARRHYTHMIA",
        "VENTRICULAR TACHYCARDIA",
        "VENTRICULAR FIBRILLATION",
        "TORSADE DE POINTES",
        "SUDDEN CARDIAC DEATH",
        "SUDDEN DEATH",
        "CARDIAC ARREST",
    ],
    "Intracranial_Hemorrhage": [
        "CEREBRAL HAEMORRHAGE",
        "INTRACRANIAL HAEMORRHAGE",
        "SUBDURAL HAEMATOMA",
        "SUBARACHNOID HAEMORRHAGE",
        "HAEMORRHAGIC STROKE",
        "SUBDURAL HAEMORRHAGE",
        "CEREBELLAR HAEMORRHAGE",
        "INTRAVENTRICULAR HAEMORRHAGE",
    ],
    "Broad_Hemorrhage": [
        "CEREBRAL HAEMORRHAGE",
        "INTRACRANIAL HAEMORRHAGE",
        "SUBDURAL HAEMATOMA",
        "SUBARACHNOID HAEMORRHAGE",
        "HAEMORRHAGIC STROKE",
        "SUBDURAL HAEMORRHAGE",
        "CEREBELLAR HAEMORRHAGE",
        "INTRAVENTRICULAR HAEMORRHAGE",
        "GASTROINTESTINAL HAEMORRHAGE",
        "UPPER GASTROINTESTINAL HAEMORRHAGE",
        "LOWER GASTROINTESTINAL HAEMORRHAGE",
        "HAEMORRHAGE",
        "INTERNAL HAEMORRHAGE",
        "RETROPERITONEAL HAEMORRHAGE",
        "HAEMOPTYSIS",
        "HAEMATURIA",
        "MELAENA",
        "HAEMATEMESIS",
        "EPISTAXIS",
    ],
    "Hypertension": [
        "HYPERTENSION",
        "BLOOD PRESSURE INCREASED",
        "HYPERTENSIVE CRISIS",
        "HYPERTENSIVE EMERGENCY",
    ],
    "Invasive_Fungal_PJP": [
        "PNEUMOCYSTIS JIROVECII PNEUMONIA",
        "ASPERGILLOSIS",
        "BRONCHOPULMONARY ASPERGILLOSIS",
        "PULMONARY ASPERGILLOSIS",
        "CEREBRAL ASPERGILLOSIS",
        "INVASIVE ASPERGILLOSIS",
        "CRYPTOCOCCOSIS",
        "CRYPTOCOCCAL MENINGITIS",
        "FUNGAL PNEUMONIA",
        "FUNGAL INFECTION",
        "CANDIDA INFECTION",
        "MUCORMYCOSIS",
        "HISTOPLASMOSIS",
    ],
    "Neutropenia_FN": [
        "NEUTROPENIA",
        "FEBRILE NEUTROPENIA",
        "NEUTROPHIL COUNT DECREASED",
        "AGRANULOCYTOSIS",
    ],
    "Tumor_Lysis_Syndrome": [
        "TUMOUR LYSIS SYNDROME",
        "TUMOR LYSIS SYNDROME",
    ],
}

PROG_CLUSTER = [
    "DRUG INEFFECTIVE",
    "DISEASE PROGRESSION",
    "MALIGNANT NEOPLASM PROGRESSION",
    "THERAPY NON-RESPONDER",
]

# Strict CLL / MCL / SLL / WM B-cell malignancy indication filter (case-insensitive OpenFDA phrase match)
CLL_MCL_IND = (
    'patient.drug.drugindication:"chronic lymphocytic" OR '
    'patient.drug.drugindication:"mantle cell" OR '
    'patient.drug.drugindication:"small lymphocytic" OR '
    'patient.drug.drugindication:"waldenstrom"'
)

DOAC_Q = (
    'patient.drug.openfda.generic_name:"apixaban" OR '
    'patient.drug.openfda.generic_name:"rivaroxaban" OR '
    'patient.drug.openfda.generic_name:"dabigatran" OR '
    'patient.drug.openfda.generic_name:"edoxaban"'
)
WARFARIN_Q = 'patient.drug.openfda.generic_name:"warfarin"'
ANY_AC_Q = (
    f'{DOAC_Q} OR {WARFARIN_Q} OR '
    'patient.drug.openfda.generic_name:"enoxaparin" OR '
    'patient.drug.openfda.generic_name:"heparin"'
)

CYP3A4_AFIB_Q = (
    'patient.drug.openfda.generic_name:"diltiazem" OR '
    'patient.drug.openfda.generic_name:"verapamil" OR '
    'patient.drug.openfda.generic_name:"amiodarone" OR '
    'patient.drug.openfda.generic_name:"dronedarone"'
)
NONCYP_BB_Q = (
    'patient.drug.openfda.generic_name:"metoprolol" OR '
    'patient.drug.openfda.generic_name:"bisoprolol" OR '
    'patient.drug.openfda.generic_name:"atenolol"'
)

PPI_Q = (
    'patient.drug.openfda.generic_name:"omeprazole" OR '
    'patient.drug.openfda.generic_name:"pantoprazole" OR '
    'patient.drug.openfda.generic_name:"esomeprazole" OR '
    'patient.drug.openfda.generic_name:"lansoprazole" OR '
    'patient.drug.openfda.generic_name:"rabeprazole"'
)

VEN_Q = 'patient.drug.openfda.generic_name:"venetoclax"'


def fetch_json(url: str, retries: int = 5):
    """Fail-fast OpenFDA JSON fetcher: ONLY HTTP 404 with code=='NOT_FOUND' and 'No matches found' returns 0."""
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-btk/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                body = ""
                try:
                    body = e.read().decode("utf-8", errors="replace")
                except Exception:
                    pass
                err_code, err_msg = "", ""
                try:
                    eb = json.loads(body)
                    err_obj = eb.get("error", {}) if isinstance(eb, dict) else {}
                    err_code = str(err_obj.get("code") or "")
                    err_msg = str(err_obj.get("message") or "")
                except Exception:
                    pass
                if err_code == "NOT_FOUND" and "No matches found" in err_msg:
                    return {"meta": {"results": {"total": 0}}, "results": []}
                last_err = RuntimeError(f"Unexpected HTTP 404 (code={err_code!r}) for {url}: {body[:200]}")
            else:
                last_err = e
            time.sleep(0.8 * (attempt + 1))
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"OpenFDA request failed after {retries} attempts for {url}: {last_err}")


def _extract_valid_total(d: object, context: str) -> int:
    meta_res = d.get("meta", {}).get("results") if isinstance(d, dict) else None
    tot = meta_res.get("total") if isinstance(meta_res, dict) else None
    if isinstance(tot, bool) or not isinstance(tot, int) or tot < 0:
        raise RuntimeError(f"Invalid OpenFDA total ({tot!r}) for {context}: {str(d)[:200]}")
    return tot


def faers_count(search_q: str) -> int:
    url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_json(url)
    time.sleep(0.16)
    return _extract_valid_total(d, search_q)


def ae_expr(pts: list[str]) -> str:
    return " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{pt}"' for pt in pts)


def compute_disprop(a: int, n_drug: int, n_ae: int, n_total: int):
    b = max(0, n_drug - a)
    c = max(0, n_ae - a)
    d = max(0, n_total - a - b - c)
    pct = 100.0 * a / n_drug if n_drug else 0.0
    if a == 0 or b == 0 or c == 0 or d == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        ror = (aa * dd) / (bb * cc)
        se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    else:
        ror = (a * d) / (b * c)
        se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    ci_lo = math.exp(math.log(ror) - 1.96 * se)
    ci_hi = math.exp(math.log(ror) + 1.96 * se)
    prr = (a / n_drug) / (c / (c + d)) if (n_drug and c and (c + d)) else 0.0
    exp_a = (n_drug * n_ae) / n_total if n_total else 0.0
    ic = math.log2((a + 0.5) / (exp_a + 0.5)) if exp_a >= 0 else 0.0
    ic025 = ic - 3.3 * (a + 0.5) ** (-0.5) - 2.0 * (a + 0.5) ** (-1.5)
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    sig = "STRONG_SIGNAL" if (a >= 3 and ci_lo > 1.0 and ic025 > 0.0) else ("SIGNAL" if (a >= 3 and ci_lo > 1.0) else "NO_SIGNAL")
    return {
        "a": a, "b": b, "c": c, "d": d,
        "pct": round(pct, 6),
        "ror": round(ror, 6),
        "ci_lo": round(ci_lo, 6),
        "ci_hi": round(ci_hi, 6),
        "prr": round(prr, 6),
        "ic025": round(ic025, 6),
        "fisher_p": f"{pval:.4e}",
        "signal": sig,
    }


def run_cohort(cohort_name: str, stratum_q: str | None) -> list[dict]:
    if stratum_q:
        n_total = faers_count(stratum_q)
    else:
        d0 = fetch_json(f"{API_EVENT}?limit=1")
        n_total = _extract_valid_total(d0, "global_faers_total")
    print(f"\n=== Cohort: {cohort_name} (N = {n_total:,}) ===")

    ae_totals = {}
    for ae_name, pts in AE_CLUSTERS.items():
        q = f"({stratum_q}) AND ({ae_expr(pts)})" if stratum_q else f"({ae_expr(pts)})"
        ae_totals[ae_name] = faers_count(q)
        print(f"  AE total [{ae_name:26s}] = {ae_totals[ae_name]:,}")

    rows = []
    for dname, dq in DRUGS:
        base_q = f"({dq} AND patient.drug.drugcharacterization:1)"
        if stratum_q:
            base_q = f"{base_q} AND ({stratum_q})"
        n_drug = faers_count(base_q)
        print(f"\n  Drug: {dname:14s} (N_suspect = {n_drug:,})")
        for ae_name, pts in AE_CLUSTERS.items():
            a = faers_count(f"{base_q} AND ({ae_expr(pts)})") if n_drug else 0
            st = compute_disprop(a, n_drug, ae_totals[ae_name], n_total)
            print(
                f"    {ae_name:26s}: {a:5d}/{n_drug:6d} ({st['pct']:5.2f}%) | "
                f"ROR={st['ror']:6.2f} ({st['ci_lo']:5.2f}-{st['ci_hi']:6.2f}) | IC025={st['ic025']:+5.2f} | {st['signal']}"
            )
            rows.append({
                "section": "disproportionality",
                "cohort": cohort_name,
                "drug": dname,
                "comparator": "All_Other_Cohort",
                "ae": ae_name,
                "a": a,
                "n_drug": n_drug,
                "n_ae_or_comp_a": ae_totals[ae_name],
                "n_cohort_or_comp_n": n_total,
                "pct": st["pct"],
                "comp_pct": round(100.0 * ae_totals[ae_name] / n_total, 6) if n_total else 0.0,
                "ror_or_or": st["ror"],
                "ci_lo": st["ci_lo"],
                "ci_hi": st["ci_hi"],
                "prr": st["prr"],
                "ic025": st["ic025"],
                "fisher_p": st["fisher_p"],
                "signal": st["signal"],
            })
    return rows


def run_ddi(cohort_label: str, label: str, comp_label: str, q_exp: str, q_ref: str, ae_name: str, pts: list[str]) -> dict:
    ae_q = ae_expr(pts)
    n1 = faers_count(q_exp)
    a1 = faers_count(f"({q_exp}) AND ({ae_q})") if n1 else 0
    n2 = faers_count(q_ref)
    a2 = faers_count(f"({q_ref}) AND ({ae_q})") if n2 else 0
    return _format_ddi_row(cohort_label, label, comp_label, ae_name, a1, n1, a2, n2)


def run_coprescribing_fisher(cohort_label: str, label: str, comp_label: str, q_d1: str, q_d2: str, copresc_name: str, copresc_q: str) -> dict:
    n1 = faers_count(q_d1)
    a1 = faers_count(f"({q_d1}) AND ({copresc_q})") if n1 else 0
    n2 = faers_count(q_d2)
    a2 = faers_count(f"({q_d2}) AND ({copresc_q})") if n2 else 0
    return _format_ddi_row(cohort_label, label, comp_label, copresc_name, a1, n1, a2, n2, section="coprescribing_fisher")


def _format_ddi_row(cohort_label, label, comp_label, ae_name, a1, n1, a2, n2, section="ddi_fisher"):
    b1, b2 = max(0, n1 - a1), max(0, n2 - a2)
    pct1 = 100.0 * a1 / n1 if n1 else 0.0
    pct2 = 100.0 * a2 / n2 if n2 else 0.0
    if n1 == 0 or n2 == 0:
        orr, pval, lo, hi = None, None, None, None
    else:
        orr, pval = fisher_exact([[a1, b1], [a2, b2]], alternative="two-sided")
        if a1 > 0 and b1 > 0 and a2 > 0 and b2 > 0:
            se = math.sqrt(1.0 / a1 + 1.0 / b1 + 1.0 / a2 + 1.0 / b2)
            lo = math.exp(math.log(orr) - 1.96 * se)
            hi = math.exp(math.log(orr) + 1.96 * se)
        else:
            aa, bb, cc, dd = a1 + 0.5, b1 + 0.5, a2 + 0.5, b2 + 0.5
            r_adj = (aa * dd) / (bb * cc)
            se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
            lo = math.exp(math.log(r_adj) - 1.96 * se)
            hi = math.exp(math.log(r_adj) + 1.96 * se)
    sig = "SIGNIFICANT" if (pval is not None and pval < 0.05) else "NS"
    or_s = f"{orr:.2f}" if (orr is not None and math.isfinite(orr)) else ("inf" if orr is not None else "n/a")
    p_s = f"{pval:.3e}" if pval is not None else "n/a"
    print(f"  DDI [{cohort_label:16s}] {label:32s} vs {comp_label:28s} | {ae_name:24s} | {a1}/{n1} ({pct1:5.2f}%) vs {a2}/{n2} ({pct2:5.2f}%) | OR={or_s} p={p_s}")
    return {
        "section": section,
        "cohort": cohort_label,
        "drug": label,
        "comparator": comp_label,
        "ae": ae_name,
        "a": a1,
        "n_drug": n1,
        "n_ae_or_comp_a": a2,
        "n_cohort_or_comp_n": n2,
        "pct": round(pct1, 6),
        "comp_pct": round(pct2, 6),
        "ror_or_or": round(orr, 6) if (orr is not None and math.isfinite(orr)) else ("inf" if orr is not None else ""),
        "ci_lo": round(lo, 6) if lo is not None else "",
        "ci_hi": round(hi, 6) if hi is not None else "",
        "prr": "",
        "ic025": "",
        "fisher_p": f"{pval:.4e}" if pval is not None else "",
        "signal": sig,
    }


def parse_yyyymmdd(s):
    if not s or len(str(s)) < 8:
        return None
    try:
        return datetime.strptime(str(s)[:8], "%Y%m%d")
    except Exception:
        return None


def audit_case_level(drug_name: str, drug_q: str, ae_name: str, max_pages: int = 5):
    """Deduplicate safetyreportid records; separate report-level vs drug-entry-level indication attribution; report start-to-stop/receipt duration."""
    ae_q = ae_expr(AE_CLUSTERS[ae_name])
    q = f"({drug_q} AND patient.drug.drugcharacterization:1) AND ({ae_q})"
    seen = {}
    total_reported = 0
    for page in range(max_pages):
        skip = page * 100
        url = f"{API_EVENT}?search={urllib.parse.quote(q)}&limit=100&skip={skip}"
        d = fetch_json(url)
        time.sleep(0.16)
        total_reported = _extract_valid_total(d, url)
        res = d.get("results")
        if total_reported == 0:
            break
        if not isinstance(res, list):
            raise RuntimeError(f"Invalid OpenFDA pagination response (results not a list) for {url}")
        if not res:
            break
        for rec in res:
            rid = rec.get("safetyreportid")
            if not rid:
                continue
            ver = int(rec.get("safetyreportversion") or 0)
            if rid not in seen or ver > seen[rid]["ver"]:
                death = str(rec.get("seriousnessdeath") or "0") == "1"
                hosp = str(rec.get("seriousnesshospitalization") or "0") == "1"
                lt = str(rec.get("seriousnesslifethreatening") or "0") == "1"
                country = (rec.get("occurcountry") or "UNSPECIFIED").upper()
                pts = {(rx.get("reactionmeddrapt") or "").upper() for rx in rec.get("patient", {}).get("reaction", [])}

                dur_days = None
                rec_dt = parse_yyyymmdd(rec.get("receiptdate"))
                exact_drug_suspect = False
                report_inds = []
                drug_entry_inds = []
                has_doac = False
                has_cyp3a4_afib = False
                for dr in rec.get("patient", {}).get("drug", []):
                    ind = (dr.get("drugindication") or "").lower()
                    if ind:
                        report_inds.append(ind)
                    gn = " ".join(dr.get("openfda", {}).get("generic_name", [])).lower()
                    mp = (dr.get("medicinalproduct") or "").lower()
                    if any(k in gn or k in mp for k in ("apixaban", "rivaroxaban", "dabigatran", "edoxaban")):
                        has_doac = True
                    if any(k in gn or k in mp for k in ("diltiazem", "verapamil", "amiodarone", "dronedarone")):
                        has_cyp3a4_afib = True
                    if drug_name in gn or drug_name in mp:
                        if ind:
                            drug_entry_inds.append(ind)
                        if str(dr.get("drugcharacterization") or "") == "1":
                            exact_drug_suspect = True
                        if dur_days is None:
                            st = parse_yyyymmdd(dr.get("drugstartdate"))
                            en = parse_yyyymmdd(dr.get("drugenddate")) or rec_dt
                            if st and en and 0 <= (en - st).days <= 3650:
                                dur_days = (en - st).days

                rep_blob = " | ".join(report_inds)
                entry_blob = " | ".join(drug_entry_inds)
                cll_keys = ("chronic lymphocytic", "mantle cell", "small lymphocytic", "waldenstrom")
                is_cll_mcl_report = any(k in rep_blob for k in cll_keys)
                is_cll_mcl_entry = any(k in entry_blob for k in cll_keys)

                seen[rid] = {
                    "ver": ver,
                    "death": death,
                    "hosp": hosp,
                    "lt": lt,
                    "days": dur_days,
                    "exact_suspect": exact_drug_suspect,
                    "country": country,
                    "is_cll_mcl_report": is_cll_mcl_report,
                    "is_cll_mcl_entry": is_cll_mcl_entry,
                    "has_doac": has_doac,
                    "has_cyp3a4_afib": has_cyp3a4_afib,
                    "pts": sorted(pts),
                }
        if skip + 100 >= total_reported:
            break

    n_uniq = len(seen)
    n_exact_susp = sum(v["exact_suspect"] for v in seen.values())
    n_death = sum(v["death"] for v in seen.values())
    n_hosp = sum(v["hosp"] for v in seen.values())
    n_lt = sum(v["lt"] for v in seen.values())
    n_cll_rep = sum(v["is_cll_mcl_report"] for v in seen.values())
    n_cll_ent = sum(v["is_cll_mcl_entry"] for v in seen.values())
    n_doac = sum(v["has_doac"] for v in seen.values())
    n_cyp = sum(v["has_cyp3a4_afib"] for v in seen.values())
    days_list = [v["days"] for v in seen.values() if v["days"] is not None]
    med_d = round(statistics.median(days_list), 1) if days_list else None
    iqr_lo = round(statistics.quantiles(days_list, n=4)[0], 1) if len(days_list) >= 4 else None
    iqr_hi = round(statistics.quantiles(days_list, n=4)[2], 1) if len(days_list) >= 4 else None

    fatal_recs = [v for v in seen.values() if v["death"]]
    fatal_countries = dict(Counter(v["country"] for v in fatal_recs).most_common(6))
    fatal_cll_rep = sum(v["is_cll_mcl_report"] for v in fatal_recs)
    fatal_cll_ent = sum(v["is_cll_mcl_entry"] for v in fatal_recs)

    pt_counts = Counter()
    for v in seen.values():
        for pt in AE_CLUSTERS[ae_name]:
            if pt in v["pts"]:
                pt_counts[pt] += 1

    summary = {
        "drug": drug_name,
        "ae": ae_name,
        "api_total": total_reported,
        "sampled_unique_ids": n_uniq,
        "exact_drug_suspect_n": n_exact_susp,
        "cll_mcl_report_level_n": n_cll_rep,
        "cll_mcl_drug_entry_level_n": n_cll_ent,
        "concomitant_doac_n": n_doac,
        "concomitant_cyp3a4_afib_n": n_cyp,
        "fatal_n": n_death,
        "fatal_pct": round(100.0 * n_death / n_uniq, 1) if n_uniq else 0.0,
        "fatal_cll_mcl_report_n": fatal_cll_rep,
        "fatal_cll_mcl_entry_n": fatal_cll_ent,
        "fatal_countries": fatal_countries,
        "hosp_n": n_hosp,
        "hosp_pct": round(100.0 * n_hosp / n_uniq, 1) if n_uniq else 0.0,
        "lifethreat_n": n_lt,
        "lifethreat_pct": round(100.0 * n_lt / n_uniq, 1) if n_uniq else 0.0,
        "duration_n": len(days_list),
        "median_start_to_stop_or_receipt_days": med_d,
        "iqr_days": f"{iqr_lo}-{iqr_hi}" if iqr_lo is not None else "",
        "pt_counts": dict(pt_counts.most_common()),
    }
    print(
        f"  CASE [{drug_name:13s} | {ae_name:24s}] total={total_reported:5d} uniq={n_uniq:3d} "
        f"exactSusp={n_exact_susp:3d} CLL_rep={n_cll_rep:3d} CLL_ent={n_cll_ent:3d} "
        f"fatal={n_death:3d} ({summary['fatal_pct']:4.1f}%) hosp={n_hosp:3d} ({summary['hosp_pct']:4.1f}%) "
        f"DOAC={n_doac:3d} medDur={med_d}d (n={len(days_list)}/{n_uniq})"
    )
    return summary


def fetch_full_fda_labels():
    """Download FULL UNTRUNCATED 2026 FDA labels for Jaypirca, Brukinsa, Calquence, and Imbruvica."""
    targets = [
        ("pirtobrutinib", "Jaypirca"),
        ("zanubrutinib",  "Brukinsa"),
        ("acalabrutinib", "Calquence"),
        ("ibrutinib",     "Imbruvica"),
    ]
    labels_out = {}
    for generic, brand in targets:
        q = f'openfda.brand_name:"{brand}"'
        url = f"{API_LABEL}?search={urllib.parse.quote(q)}&limit=5"
        d = fetch_json(url)
        time.sleep(0.2)
        recs = d.get("results") or []
        entries = []
        for rec in recs:
            of = rec.get("openfda", {})
            entries.append({
                "brand_name": of.get("brand_name", []),
                "generic_name": of.get("generic_name", []),
                "dosage_form": rec.get("dosage_forms_and_strengths", []),
                "effective_time": rec.get("effective_time"),
                "set_id": rec.get("set_id"),
                "indications_and_usage": rec.get("indications_and_usage", []),
                "dosage_and_administration": rec.get("dosage_and_administration", []),
                "contraindications": rec.get("contraindications", []),
                "warnings_and_cautions": rec.get("warnings_and_cautions", []),
                "adverse_reactions": rec.get("adverse_reactions", []),
                "drug_interactions": rec.get("drug_interactions", []),
                "boxed_warning": rec.get("boxed_warning", []),
            })
        # Sort newest effective_time first
        entries.sort(key=lambda x: str(x.get("effective_time") or ""), reverse=True)
        labels_out[generic] = entries
        print(f"  LABEL [{brand:10s} / {generic:13s}]: {len(entries)} records, newest effective_time={entries[0]['effective_time'] if entries else 'NONE'}")
    (CACHE_DIR / "fda_labels_full.json").write_text(json.dumps(labels_out, indent=2), encoding="utf-8")
    return labels_out


def main():
    rows = []
    # 1. Global + Strictly CLL/MCL/SLL/WM-Stratified disproportionality
    rows += run_cohort("Global_FAERS", None)
    rows += run_cohort("CLL_MCL_SLL_WM_Only", CLL_MCL_IND)

    # 2. Real-world Fisher DDIs (Global AND Strictly CLL/MCL-Stratified)
    print("\n=== Exact Two-Sided Fisher Real-World DDI Audit ===")
    for clabel, stratum in [("Global", None), ("CLL_MCL_Only", CLL_MCL_IND)]:
        st_and = f" AND ({stratum})" if stratum else ""

        # Family 1: BTKi + DOAC vs BTKi WITHOUT anticoagulants (pooled + per drug) -> ICH & Broad Hemorrhage
        btki_base = f"(({ALL_BTKI_Q}) AND patient.drug.drugcharacterization:1){st_and}"
        for ae in ("Intracranial_Hemorrhage", "Broad_Hemorrhage"):
            rows.append(run_ddi(
                clabel, "All_BTKi+DOAC", "All_BTKi_No_AC",
                f"{btki_base} AND ({DOAC_Q}) AND NOT ({WARFARIN_Q})",
                f"{btki_base} AND NOT ({ANY_AC_Q})",
                ae, AE_CLUSTERS[ae],
            ))
            rows.append(run_ddi(
                clabel, "All_BTKi+Warfarin", "All_BTKi+DOAC",
                f"{btki_base} AND ({WARFARIN_Q}) AND NOT ({DOAC_Q})",
                f"{btki_base} AND ({DOAC_Q}) AND NOT ({WARFARIN_Q})",
                ae, AE_CLUSTERS[ae],
            ))
        for dname, dq in DRUGS[:4]:
            dbase = f"({dq} AND patient.drug.drugcharacterization:1){st_and}"
            for ae in ("Intracranial_Hemorrhage", "Broad_Hemorrhage"):
                rows.append(run_ddi(
                    clabel, f"{dname}+DOAC", f"{dname}_No_AC",
                    f"{dbase} AND ({DOAC_Q}) AND NOT ({WARFARIN_Q})",
                    f"{dbase} AND NOT ({ANY_AC_Q})",
                    ae, AE_CLUSTERS[ae],
                ))

        # Family 2: BTKi + CYP3A4 AFib Rate/Rhythm Drugs vs BTKi + Non-CYP3A4 Beta-Blockers
        for ae in ("Broad_Hemorrhage", "Intracranial_Hemorrhage", "Ventricular_Arrhythmia_SCD"):
            rows.append(run_ddi(
                clabel, "All_BTKi+CYP3A4_AFib", "All_BTKi+NonCYP_BB",
                f"{btki_base} AND ({CYP3A4_AFIB_Q})",
                f"{btki_base} AND ({NONCYP_BB_Q}) AND NOT ({CYP3A4_AFIB_Q})",
                ae, AE_CLUSTERS[ae],
            ))
            # Anticoagulant-stratified sensitivity check (NO AC in either arm!)
            rows.append(run_ddi(
                clabel, "All_BTKi+CYP3A4_AFib_NoAC", "All_BTKi+NonCYP_BB_NoAC",
                f"{btki_base} AND ({CYP3A4_AFIB_Q}) AND NOT ({ANY_AC_Q})",
                f"{btki_base} AND ({NONCYP_BB_Q}) AND NOT ({CYP3A4_AFIB_Q}) AND NOT ({ANY_AC_Q})",
                ae, AE_CLUSTERS[ae],
            ))
            # Anticoagulant-stratified sensitivity check (+DOAC in BOTH arms!)
            rows.append(run_ddi(
                clabel, "All_BTKi+CYP3A4_AFib+DOAC", "All_BTKi+NonCYP_BB+DOAC",
                f"{btki_base} AND ({CYP3A4_AFIB_Q}) AND ({DOAC_Q})",
                f"{btki_base} AND ({NONCYP_BB_Q}) AND NOT ({CYP3A4_AFIB_Q}) AND ({DOAC_Q})",
                ae, AE_CLUSTERS[ae],
            ))
        for dname, dq in DRUGS[:4]:
            dbase = f"({dq} AND patient.drug.drugcharacterization:1){st_and}"
            for ae in ("Broad_Hemorrhage", "Ventricular_Arrhythmia_SCD"):
                rows.append(run_ddi(
                    clabel, f"{dname}+CYP3A4_AFib", f"{dname}+NonCYP_BB",
                    f"{dbase} AND ({CYP3A4_AFIB_Q})",
                    f"{dbase} AND ({NONCYP_BB_Q}) AND NOT ({CYP3A4_AFIB_Q})",
                    ae, AE_CLUSTERS[ae],
                ))

        # Family 3: Gastric-acid PPI co-prescribing & drug-ineffective check (Acalabrutinib vs Zanubrutinib/Pirtobrutinib)
        acala_base = f'({DRUGS[2][1]} AND patient.drug.drugcharacterization:1){st_and}'
        zanu_base = f'({DRUGS[1][1]} AND patient.drug.drugcharacterization:1){st_and}'
        pirto_base = f'({DRUGS[0][1]} AND patient.drug.drugcharacterization:1){st_and}'
        rows.append(run_coprescribing_fisher(clabel, "acalabrutinib", "zanubrutinib", acala_base, zanu_base, "Concomitant_PPI_Rate", PPI_Q))
        rows.append(run_coprescribing_fisher(clabel, "acalabrutinib", "pirtobrutinib", acala_base, pirto_base, "Concomitant_PPI_Rate", PPI_Q))
        rows.append(run_ddi(
            clabel, "acalabrutinib+PPI", "acalabrutinib_No_PPI",
            f"{acala_base} AND ({PPI_Q})", f"{acala_base} AND NOT ({PPI_Q})",
            "Treatment_Failure_Progression", PROG_CLUSTER,
        ))
        rows.append(run_ddi(
            clabel, "zanubrutinib+PPI", "zanubrutinib_No_PPI",
            f"{zanu_base} AND ({PPI_Q})", f"{zanu_base} AND NOT ({PPI_Q})",
            "Treatment_Failure_Progression", PROG_CLUSTER,
        ))

        # Family 4: BTKi + Venetoclax vs Venetoclax alone & BTKi alone -> TLS & Neutropenia_FN
        ven_base = f"({VEN_Q} AND patient.drug.drugcharacterization:1){st_and}"
        for ae in ("Tumor_Lysis_Syndrome", "Neutropenia_FN"):
            rows.append(run_ddi(
                clabel, "BTKi+Venetoclax", "Venetoclax_No_BTKi",
                f"({ALL_BTKI_Q}) AND ({VEN_Q}) AND patient.drug.drugcharacterization:1{st_and}",
                f"{ven_base} AND NOT ({ALL_BTKI_Q})",
                ae, AE_CLUSTERS[ae],
            ))
            rows.append(run_ddi(
                clabel, "BTKi+Venetoclax", "BTKi_No_Venetoclax",
                f"({ALL_BTKI_Q}) AND ({VEN_Q}) AND patient.drug.drugcharacterization:1{st_and}",
                f"{btki_base} AND NOT ({VEN_Q})",
                ae, AE_CLUSTERS[ae],
            ))

    out_csv = BASE_DIR / "faers_btk_results.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {out_csv} ({len(rows)} rows)")

    # 3. Deduplicated case-level audits
    print("\n=== Deduplicated Case-Level Audits ===")
    case_targets = [
        ("pirtobrutinib", DRUGS[0][1], "Atrial_Fibrillation"),
        ("pirtobrutinib", DRUGS[0][1], "Intracranial_Hemorrhage"),
        ("pirtobrutinib", DRUGS[0][1], "Broad_Hemorrhage"),
        ("pirtobrutinib", DRUGS[0][1], "Ventricular_Arrhythmia_SCD"),
        ("pirtobrutinib", DRUGS[0][1], "Invasive_Fungal_PJP"),
        ("zanubrutinib",  DRUGS[1][1], "Atrial_Fibrillation"),
        ("zanubrutinib",  DRUGS[1][1], "Intracranial_Hemorrhage"),
        ("zanubrutinib",  DRUGS[1][1], "Hypertension"),
        ("zanubrutinib",  DRUGS[1][1], "Ventricular_Arrhythmia_SCD"),
        ("acalabrutinib", DRUGS[2][1], "Atrial_Fibrillation"),
        ("acalabrutinib", DRUGS[2][1], "Intracranial_Hemorrhage"),
        ("acalabrutinib", DRUGS[2][1], "Ventricular_Arrhythmia_SCD"),
        ("ibrutinib",     DRUGS[3][1], "Atrial_Fibrillation"),
        ("ibrutinib",     DRUGS[3][1], "Intracranial_Hemorrhage"),
        ("ibrutinib",     DRUGS[3][1], "Ventricular_Arrhythmia_SCD"),
        ("ibrutinib",     DRUGS[3][1], "Invasive_Fungal_PJP"),
    ]
    case_audits = [audit_case_level(dn, dq, ae, max_pages=5) for dn, dq, ae in case_targets]
    (CACHE_DIR / "case_level_audits.json").write_text(json.dumps(case_audits, indent=2), encoding="utf-8")

    # 4. Forensic cluster checks on pirtobrutinib Ventricular_Arrhythmia_SCD & TLS
    print("\n=== Forensic Case-Level Cluster Check (Pirtobrutinib Cardiac Arrest & TLS) ===")
    pirto_forensic = audit_pirto_forensics()
    (CACHE_DIR / "pirto_forensic_audit.json").write_text(json.dumps(pirto_forensic, indent=2), encoding="utf-8")

    # 5. Full untruncated 2026 FDA labels
    print("\n=== Fetching Full Untruncated 2026 FDA Labels ===")
    fetch_full_fda_labels()


def audit_pirto_forensics():
    """Verify cross-manufacturer Poland duplicate-patient cluster in pirtobrutinib cardiac arrest and venetoclax/obinutuzumab co-prescribing in TLS."""
    q_va = f'({DRUGS[0][1]} AND patient.drug.drugcharacterization:1) AND ({ae_expr(AE_CLUSTERS["Ventricular_Arrhythmia_SCD"])})'
    d_va = fetch_json(f"{API_EVENT}?search={urllib.parse.quote(q_va)}&limit=100")
    tot_va = _extract_valid_total(d_va, "pirto_forensic_va")
    va_res = d_va.get("results") or []
    if tot_va > 0 and not va_res:
        raise RuntimeError(f"OpenFDA returned total={tot_va} but empty results for pirto_forensic_va")
    va_cases = []
    poland_dup_ids = []
    for rec in va_res:
        rid = rec.get("safetyreportid")
        ctry = (rec.get("occurcountry") or "UNSPECIFIED").upper()
        pts = sorted({(x.get("reactionmeddrapt") or "").upper() for x in rec.get("patient", {}).get("reaction", [])})
        drugs = sorted({(x.get("medicinalproduct") or "").upper() for x in rec.get("patient", {}).get("drug", [])})
        is_pl_cluster = (
            ctry == "PL"
            and "ESCHERICHIA URINARY TRACT INFECTION" in pts
            and "MULTIPLE ORGAN DYSFUNCTION SYNDROME" in pts
        )
        if is_pl_cluster:
            poland_dup_ids.append(rid)
        pat = rec.get("patient", {}) or {}
        sender = (rec.get("sender") or {}).get("senderorganization")
        va_cases.append({
            "safetyreportid": rid,
            "country": ctry,
            "receiptdate": rec.get("receiptdate"),
            "senderorganization": sender,
            "patient_age": pat.get("patientonsetage"),
            "patient_age_unit": pat.get("patientonsetageunit"),
            "patient_sex": pat.get("patientsex"),
            "death": str(rec.get("seriousnessdeath")) == "1",
            "is_poland_duplicate_cluster": is_pl_cluster,
            "pts": pts,
            "drugs": drugs,
        })

    q_tls = f'({DRUGS[0][1]} AND patient.drug.drugcharacterization:1) AND ({ae_expr(AE_CLUSTERS["Tumor_Lysis_Syndrome"])})'
    d_tls = fetch_json(f"{API_EVENT}?search={urllib.parse.quote(q_tls)}&limit=100")
    tot_tls = _extract_valid_total(d_tls, "pirto_forensic_tls")
    tls_res = d_tls.get("results") or []
    if tot_tls > 0 and not tls_res:
        raise RuntimeError(f"OpenFDA returned total={tot_tls} but empty results for pirto_forensic_tls")
    n_ven, n_obi, n_either, n_neither = 0, 0, 0, 0
    for rec in tls_res:
        blob = " ".join(
            (x.get("medicinalproduct") or "").lower() + " " + " ".join(x.get("openfda", {}).get("generic_name", [])).lower()
            for x in rec.get("patient", {}).get("drug", [])
        )
        hv = any(k in blob for k in ("venetoclax", "venclexta", "venclyxto"))
        ho = any(k in blob for k in ("obinutuzumab", "gazyva"))
        if hv: n_ven += 1
        if ho: n_obi += 1
        if hv or ho: n_either += 1
        else: n_neither += 1

    out = {
        "pirto_va_total": len(va_cases),
        "poland_duplicate_cluster_n": len(poland_dup_ids),
        "poland_duplicate_ids": poland_dup_ids,
        "estimated_unique_va_patients": len(va_cases) - max(0, len(poland_dup_ids) - 1),
        "va_cases": va_cases,
        "pirto_tls_total": len(tls_res),
        "tls_with_venetoclax": n_ven,
        "tls_with_obinutuzumab": n_obi,
        "tls_with_ven_or_obi": n_either,
        "tls_without_ven_or_obi": n_neither,
    }
    print(f"  Pirto VA: {out['pirto_va_total']} reports, {out['poland_duplicate_cluster_n']} Poland duplicate-patient cluster IDs -> {out['estimated_unique_va_patients']} unique patients")
    print(f"  Pirto TLS: {out['pirto_tls_total']} reports, {n_ven} w/ venetoclax, {n_obi} w/ obinutuzumab, {n_either} w/ either, {n_neither} monotherapy/other")
    return out


if __name__ == "__main__":
    main()
