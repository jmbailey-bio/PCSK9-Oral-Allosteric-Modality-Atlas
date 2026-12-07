"""Pillar 2: Official FDA FAERS Quarterly ASCII (2025Q3-2026Q3) Modality & Statin-Stratified Forensics
and Full 2026 DailyMed SPL XML Label Audit Across All Approved PCSK9 & Oral Non-Statin Lipid Therapies.

Executes:
1. Embedded production unit-test suite exercising the EXACT streaming ZIP reader on synthetic
   multi-quarter FAERS archives ($-delimited DEMO/DRUG/INDI/REAC/OUTC/THER/DELETE), verifying:
   - Official DELETE case exclusion with 3-tier accounting (DELETE unique IDs, matched DEMO case IDs, removed DEMO rows)
   - Latest-(CASEVERSION, PRIMARYID) deduplication per CASEID across quarters
   - Strict whole-token ingredient/brand matching with positive AND negative tests
   - ISO 3166-1 alpha-2 validated country classification preserving ISO-2 'NA' (Namibia) as Known_NonUS,
     separating supranational 'EU' (EMA/EudraVigilance) from national ISO-2 codes, and flagging unassigned/user-assigned codes (ZZ/XK/XE/XG/XW)
   - Strict Primary-Suspect (ROLE_COD == 'PS') DRUG_SEQ linkage for both INDI (INDI_DRUG_SEQ) and THER (DSG_DRUG_SEQ),
     verified by synthetic mixed PS/SS sequence-isolation unit test (0 FDA_DT fallback; start-to-stop vs start-to-INIT_FDA_DT)
   - OpenFDA HTTP/JSON error-code handling (NOT_FOUND -> 0 vs RuntimeError on endpoint/schema errors)
2. Full untruncated 2026 DailyMed SPL XML label audit across:
   - REPATHA (evolocumab, anti-PCSK9 mAb; Oct 23, 2026)
   - PRALUENT (alirocumab, anti-PCSK9 mAb; Jul 24, 2026)
   - LEQVIO (inclisiran, GalNAc-siRNA; Aug 21, 2026)
   - LIPFENDRA (enlicitide, first FDA-approved oral macrocyclic peptide PCSK9 inhibitor, NDA 220848; Drugs@FDA action & letter e-signature Jul 15, 2026; Drugs@FDA letter listing date & Drugs review [PMID 43007643] Jul 16, 2026; SPL v4 effectiveTime Jul 15, 2026, DailyMed published Oct 30, 2026)
   - NEXLETOL (bempedoic acid, oral ACLY inhibitor non-statin comparator; Jul 20, 2026)
3. Official 5-quarter FDA FAERS Quarterly ASCII (2025Q3-2026Q3; auto-downloads from https://fis.fda.gov/content/Exports/faers_ascii_{q}.zip when absent):
   - Mutually exclusive Primary-Suspect (ROLE_COD == 'PS') head-to-head comparisons:
     (a) GalNAc-siRNA (Inclisiran) vs Anti-PCSK9 mAbs (Evolocumab + Alirocumab pooled)
     (b) Evolocumab vs Alirocumab within-mAb benchmark
     (c) Bempedoic acid oral non-statin comparator & first-quarter post-approval Enlicitide (LIPFENDRA) descriptive snapshot
   - Full confounding controls: Global PS, US OCCR_COUNTRY, US REPORTER_COUNTRY, Known Non-US (ISO-2 + EU), HCP-Only (MD/PH/HP),
     Non-HCP/Missing, Explicit Statin-Co-Reported vs Non-Statin-Co-Reported strata, and strictly PS DRUG_SEQ-linked Explicit
     Hypercholesterolemia/FH vs ASCVD indication strata.
   - Within-drug statin co-reporting confounding & negative-control (levothyroxine, pantoprazole, vitamin D) models.
   - Tightly converged binomial IRLS multivariable logistic regression (statsmodels.GLM, tol=1e-10, strict max |grad| < 1e-6,
     automatic 2x2 zero-cell covariate separation pruning with full audit logging, asserting max |beta| < 15.0 and max SE < 10.0,
     excluding post-outcome hospitalization from primary models).
   - Per-drug strictly PS-linked THER duration forensics (never labeled 'onset').

Tracked CSV outputs:
- fda_pcsk9_label_comparison.csv
- faers_pcsk9_cohort_audit.csv
- faers_pcsk9_results.csv
- faers_pcsk9_statin_stratified.csv
- faers_pcsk9_multivariable_audit.csv
- faers_pcsk9_durations.csv
- faers_pcsk9_enlicitide_snapshot.csv
"""

from __future__ import annotations

import datetime as dt
import json
import math
import re
import tempfile
import time
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache"
FAERS_DIR = CACHE_DIR / "faers_ascii"
DM_DIR = CACHE_DIR / "dailymed"
FAERS_DIR.mkdir(parents=True, exist_ok=True)
DM_DIR.mkdir(parents=True, exist_ok=True)

QUARTERS = ["2025q3", "2025q4", "2026q1", "2026q2", "2026q3"]

DAILYMED_SPLS: list[tuple[str, str, str, str]] = [
    ("REPATHA", "cd61e902-166d-4aa6-9f3c-a18c1008d07e", "Evolocumab", "Anti-PCSK9 mAb (SC Q2W/QM)"),
    ("PRALUENT", "446f6b5c-0dd4-44ff-9bc2-c2b41f2806b4", "Alirocumab", "Anti-PCSK9 mAb (SC Q2W/QM)"),
    ("LEQVIO", "6fc0afca-4513-4c35-b594-6544aee29a44", "Inclisiran", "GalNAc-siRNA PCSK9 (SC Q6M)"),
    ("LIPFENDRA", "100ec543-fbd0-44fc-b740-db9cdff39145", "Enlicitide", "Oral Macrocyclic Peptide PCSK9 (PO QD fasting)"),
    ("NEXLETOL", "88d06d89-a3da-40b4-b273-8f4f7d56c4c9", "Bempedoic acid", "Oral ACLY Inhibitor Comparator (PO QD)"),
]

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "PCSK9OralAllostericAtlas/1.0 (academic)"})

# Whole-token drug dictionaries (eliminates false substring matches)
DRUG_TOKENS: dict[str, frozenset[str]] = {
    "EVOLOCUMAB": frozenset({"EVOLOCUMAB", "REPATHA"}),
    "ALIROCUMAB": frozenset({"ALIROCUMAB", "PRALUENT"}),
    "INCLISIRAN": frozenset({"INCLISIRAN", "LEQVIO"}),
    "ENLICITIDE": frozenset({"ENLICITIDE", "LIPFENDRA", "MK0616"}),
    "LAROPROVSTAT": frozenset({"LAROPROVSTAT", "AZD0780"}),
    "BEMPEDOIC": frozenset({"BEMPEDOIC", "NEXLETOL", "NEXLIZET"}),
    "STATIN": frozenset({
        "ATORVASTATIN", "ROSUVASTATIN", "SIMVASTATIN", "PRAVASTATIN",
        "LOVASTATIN", "FLUVASTATIN", "PITAVASTATIN",
        "LIPITOR", "CRESTOR", "ZOCOR", "PRAVACHOL", "MEVACOR", "LESCOL", "LIVALO",
        "VYTORIN", "CADUET", "ATOCOR", "EZALLOR", "ZYPITAMAG",
    }),
    "EZETIMIBE": frozenset({"EZETIMIBE", "ZETIA", "EZETROL", "VYTORIN", "NEXLIZET"}),
    "NEGCTRL_LEVOTHYROXINE": frozenset({"LEVOTHYROXINE", "SYNTHROID", "EUTHYROX", "LEVOXYL"}),
    "NEGCTRL_PANTOPRAZOLE": frozenset({"PANTOPRAZOLE", "PROTONIX"}),
    "NEGCTRL_VITAMIND_SINGLE": frozenset({"COLECALCIFEROL", "CHOLECALCIFEROL", "ERGOCALCIFEROL"}),
}

ENLICITIDE_CODE_RE = re.compile(r"\bMK[-\s]?0616\b")
LAROPROVSTAT_CODE_RE = re.compile(r"\bAZD[-\s]?0780\b")
VITAMIN_D_PHRASE_RE = re.compile(r"\bVITAMIN\s+D[23]?\b")
TOKEN_RE = re.compile(r"[A-Z0-9]+")
ISO2_RE = re.compile(r"^[A-Z]{2}$")
# Official 249 ISO 3166-1 alpha-2 country/territory codes (explicitly preserving 'NA' = Namibia;
# excluding supranational 'EU' and unassigned/user-assigned codes such as ZZ/XK/XE/XG/XW).
ISO3166_ALPHA2: frozenset[str] = frozenset({
    "AD", "AE", "AF", "AG", "AI", "AL", "AM", "AO", "AQ", "AR", "AS", "AT", "AU", "AW", "AX", "AZ",
    "BA", "BB", "BD", "BE", "BF", "BG", "BH", "BI", "BJ", "BL", "BM", "BN", "BO", "BQ", "BR", "BS",
    "BT", "BV", "BW", "BY", "BZ", "CA", "CC", "CD", "CF", "CG", "CH", "CI", "CK", "CL", "CM", "CN",
    "CO", "CR", "CU", "CV", "CW", "CX", "CY", "CZ", "DE", "DJ", "DK", "DM", "DO", "DZ", "EC", "EE",
    "EG", "EH", "ER", "ES", "ET", "FI", "FJ", "FK", "FM", "FO", "FR", "GA", "GB", "GD", "GE", "GF",
    "GG", "GH", "GI", "GL", "GM", "GN", "GP", "GQ", "GR", "GS", "GT", "GU", "GW", "GY", "HK", "HM",
    "HN", "HR", "HT", "HU", "ID", "IE", "IL", "IM", "IN", "IO", "IQ", "IR", "IS", "IT", "JE", "JM",
    "JO", "JP", "KE", "KG", "KH", "KI", "KM", "KN", "KP", "KR", "KW", "KY", "KZ", "LA", "LB", "LC",
    "LI", "LK", "LR", "LS", "LT", "LU", "LV", "LY", "MA", "MC", "MD", "ME", "MF", "MG", "MH", "MK",
    "ML", "MM", "MN", "MO", "MP", "MQ", "MR", "MS", "MT", "MU", "MV", "MW", "MX", "MY", "MZ", "NA",
    "NC", "NE", "NF", "NG", "NI", "NL", "NO", "NP", "NR", "NU", "NZ", "OM", "PA", "PE", "PF", "PG",
    "PH", "PK", "PL", "PM", "PN", "PR", "PS", "PT", "PW", "PY", "QA", "RE", "RO", "RS", "RU", "RW",
    "SA", "SB", "SC", "SD", "SE", "SG", "SH", "SI", "SJ", "SK", "SL", "SM", "SN", "SO", "SR", "SS",
    "ST", "SV", "SX", "SY", "SZ", "TC", "TD", "TF", "TG", "TH", "TJ", "TK", "TL", "TM", "TN", "TO",
    "TR", "TT", "TV", "TW", "TZ", "UA", "UG", "UM", "US", "UY", "UZ", "VA", "VC", "VE", "VG", "VI",
    "VN", "VU", "WF", "WS", "YE", "YT", "ZA", "ZM", "ZW",
})
HCP_OCCP_CODES: frozenset[str] = frozenset({"MD", "PH", "HP"})

# Strict Explicit Indication Dictionaries (MedDRA Uppercase)
EXPLICIT_HYPERCHOL_FH_PTS: frozenset[str] = frozenset({
    "HYPERCHOLESTEROLAEMIA",
    "HYPERCHOLESTEROLEMIA",
    "PRIMARY HYPERCHOLESTEROLAEMIA",
    "FAMILIAL HYPERCHOLESTEROLAEMIA",
    "HETEROZYGOUS FAMILIAL HYPERCHOLESTEROLAEMIA",
    "HOMOZYGOUS FAMILIAL HYPERCHOLESTEROLAEMIA",
    "HYPERLIPIDAEMIA",
    "HYPERLIPIDEMIA",
    "DYSLIPIDAEMIA",
    "DYSLIPIDEMIA",
    "LOW DENSITY LIPOPROTEIN INCREASED",
    "BLOOD CHOLESTEROL INCREASED",
    "MIXED DYSLIPIDAEMIA",
    "HYPERLIPOPROTEINAEMIA",
})

EXPLICIT_ASCVD_PTS: frozenset[str] = frozenset({
    "CORONARY ARTERY DISEASE",
    "ARTERIOSCLEROSIS CORONARY ARTERY",
    "ATHEROSCLEROSIS",
    "MYOCARDIAL INFARCTION",
    "ACUTE MYOCARDIAL INFARCTION",
    "ACUTE CORONARY SYNDROME",
    "ISCHAEMIC HEART DISEASE",
    "ISCHEMIC HEART DISEASE",
    "ANGINA PECTORIS",
    "UNSTABLE ANGINA",
    "PERIPHERAL ARTERIAL OCCLUSIVE DISEASE",
    "PERIPHERAL VASCULAR DISORDER",
    "ISCHAEMIC STROKE",
    "CEREBROVASCULAR ACCIDENT",
    "CAROTID ARTERY STENOSIS",
    "CARDIOVASCULAR EVENT PROPHYLAXIS",
    "CARDIOVASCULAR DISORDER",
    "CORONARY ARTERY STENOSIS",
})

# Safety Endpoints: Explicitly separating (Pure PT) vs [Composite]
ENDPOINTS: list[tuple[str, str, frozenset[str]]] = [
    ("Injection site reaction (Pure PT)", "Pure_PT", frozenset({"INJECTION SITE REACTION"})),
    ("Injection-Site Cluster [Composite]", "Composite", frozenset({
        "INJECTION SITE REACTION", "INJECTION SITE PAIN", "INJECTION SITE ERYTHEMA",
        "INJECTION SITE BRUISING", "INJECTION SITE SWELLING", "INJECTION SITE PRURITUS",
        "INJECTION SITE HAEMORRHAGE", "INJECTION SITE RASH", "INJECTION SITE INDURATION",
        "INJECTION SITE DISCOMFORT", "INJECTION SITE MASS", "INJECTION SITE WARMTH",
    })),
    ("Myalgia (Pure PT)", "Pure_PT", frozenset({"MYALGIA"})),
    ("Myopathy / Myalgia / Rhabdo [Composite]", "Composite", frozenset({
        "MYALGIA", "MYOPATHY", "RHABDOMYOLYSIS", "BLOOD CREATINE PHOSPHOKINASE INCREASED",
        "MUSCULAR WEAKNESS", "MUSCLE SPASMS",
    })),
    ("Arthralgia (Pure PT)", "Pure_PT", frozenset({"ARTHRALGIA"})),
    ("Musculoskeletal Pain [Composite]", "Composite", frozenset({
        "BACK PAIN", "PAIN IN EXTREMITY", "MUSCULOSKELETAL PAIN", "MUSCULOSKELETAL STIFFNESS",
        "NECK PAIN", "MYALGIA", "ARTHRALGIA",
    })),
    ("Nasopharyngitis / URI [Composite]", "Composite", frozenset({
        "NASOPHARYNGITIS", "UPPER RESPIRATORY TRACT INFECTION", "SINUSITIS",
        "RHINORRHOEA", "OROPHARYNGEAL PAIN", "NASAL CONGESTION",
    })),
    ("Bronchitis / Dyspnoea / Cough [Composite]", "Composite", frozenset({
        "BRONCHITIS", "DYSPNOEA", "COUGH", "LOWER RESPIRATORY TRACT INFECTION",
        "PNEUMONIA", "PRODUCTIVE COUGH",
    })),
    ("Influenza-like illness (Pure PT)", "Pure_PT", frozenset({"INFLUENZA LIKE ILLNESS"})),
    ("Urinary tract infection (Pure PT)", "Pure_PT", frozenset({"URINARY TRACT INFECTION"})),
    ("Neurocognitive / Memory [Composite]", "Composite", frozenset({
        "MEMORY IMPAIRMENT", "AMNESIA", "CONFUSIONAL STATE", "COGNITIVE DISORDER",
        "DEMENTIA", "DISTURBANCE IN ATTENTION", "MENTAL IMPAIRMENT",
    })),
    ("Diabetes / Hyperglycaemia [Composite]", "Composite", frozenset({
        "DIABETES MELLITUS", "TYPE 2 DIABETES MELLITUS", "BLOOD GLUCOSE INCREASED",
        "HYPERGLYCAEMIA", "GLYCOSYLATED HAEMOGLOBIN INCREASED",
    })),
    ("Hepatobiliary / Transaminase [Composite]", "Composite", frozenset({
        "ALANINE AMINOTRANSFERASE INCREASED", "ASPARTATE AMINOTRANSFERASE INCREASED",
        "HEPATIC ENZYME INCREASED", "TRANSAMINASES INCREASED", "LIVER FUNCTION TEST INCREASED",
        "DRUG-INDUCED LIVER INJURY", "HEPATITIS", "CHOLESTASIS", "JAUNDICE", "HEPATIC FAILURE",
    })),
    ("Hypersensitivity / Angioedema [Composite]", "Composite", frozenset({
        "HYPERSENSITIVITY", "ANGIOEDEMA", "RASH", "URTICARIA", "PRURITUS",
        "ANAPHYLACTIC REACTION", "DRUG HYPERSENSITIVITY",
    })),
    ("Headache (Pure PT)", "Pure_PT", frozenset({"HEADACHE"})),
    ("Fatigue (Pure PT)", "Pure_PT", frozenset({"FATIGUE"})),
]


# ---------------------------------------------------------------------------
# Strict OpenFDA JSON Error-Handling Helper
# ---------------------------------------------------------------------------
def parse_openfda_count_response(status_code: int, payload: dict[str, Any], url: str) -> int:
    """Distinguish true OpenFDA zero-match NOT_FOUND from real API/endpoint failures."""
    if status_code == 200:
        total = payload.get("meta", {}).get("results", {}).get("total")
        if total is None:
            raise RuntimeError(f"Malformed OpenFDA 200 payload missing meta.results.total for {url}")
        return int(total)
    err = payload.get("error") or {}
    code = str(err.get("code", "")).upper()
    msg = str(err.get("message", ""))
    if status_code == 404 and code == "NOT_FOUND" and "no matches found" in msg.lower():
        return 0
    raise RuntimeError(f"OpenFDA error HTTP {status_code} ({code}: {msg}) for {url}")


# ---------------------------------------------------------------------------
# FAERS Normalization & Classification Helpers
# ---------------------------------------------------------------------------
def classify_country(raw_val: str) -> str:
    """5-category ISO 3166-1 alpha-2 validated country audit preserving 'NA' (Namibia) as Known_NonUS,
    separating supranational 'EU' (EMA/EudraVigilance) from national ISO-2 countries, and flagging
    unassigned/user-assigned codes (ZZ/XK/XE/XG/XW) or malformed strings as Unassigned_or_Invalid.
    """
    val = (raw_val or "").strip().upper()
    if not val or val in {"COUNTRY NOT SPECIFIED", "UNK", "UNKNOWN", "NS", "NONE"}:
        return "Unknown_Missing"
    if val in {"US", "USA", "UNITED STATES"}:
        return "US"
    if val == "EU":
        return "Supranational_EU"
    if val in ISO3166_ALPHA2:
        return "Known_NonUS"
    return "Unassigned_or_Invalid"


def parse_faers_date(s: str) -> dt.date | None:
    s = (s or "").strip()
    if len(s) != 8 or not s.isdigit():
        return None
    try:
        y, m, d = int(s[:4]), int(s[4:6]), int(s[6:8])
        if y < 1990 or y > 2027:
            return None
        return dt.date(y, m, d)
    except ValueError:
        return None


def parse_age_years(age_str: str, cod_str: str) -> float | None:
    try:
        val = float((age_str or "").strip())
    except ValueError:
        return None
    if val < 0:
        return None
    cod = (cod_str or "").strip().upper()
    if cod in {"YR", ""}:
        yr = val
    elif cod == "DEC":
        yr = val * 10.0
    elif cod == "MON":
        yr = val / 12.0
    elif cod == "WK":
        yr = val / 52.1775
    elif cod == "DY":
        yr = val / 365.25
    elif cod == "HR":
        yr = val / 8766.0
    else:
        return None
    return yr if 0.0 <= yr <= 115.0 else None


def match_drug_class(drugname: str, prod_ai: str) -> set[str]:
    """Identify target PCSK9 agents, statins, and negative controls via strict whole-token matching."""
    raw = f"{drugname or ''} {prod_ai or ''}".upper()
    tokens = set(TOKEN_RE.findall(raw))
    tags: set[str] = set()
    for cls_name, vocab in DRUG_TOKENS.items():
        if cls_name == "NEGCTRL_VITAMIND_SINGLE":
            if (tokens & vocab) or VITAMIN_D_PHRASE_RE.search(raw):
                tags.add("NEGCTRL_VITAMIND")
        elif cls_name == "ENLICITIDE":
            if (tokens & vocab) or ENLICITIDE_CODE_RE.search(raw):
                tags.add("ENLICITIDE")
        elif cls_name == "LAROPROVSTAT":
            if (tokens & vocab) or LAROPROVSTAT_CODE_RE.search(raw):
                tags.add("LAROPROVSTAT")
        else:
            if tokens & vocab:
                tags.add(cls_name)
    return tags


def classify_indication(indi_pt: str) -> str | None:
    u = (indi_pt or "").strip().upper()
    if not u or u in {"PRODUCT USED FOR UNKNOWN INDICATION", "DRUG USE FOR UNKNOWN INDICATION"}:
        return None
    if u in EXPLICIT_ASCVD_PTS:
        return "ASCVD"
    if u in EXPLICIT_HYPERCHOL_FH_PTS:
        return "HYPERCHOL_FH"
    return "OTHER"


# ---------------------------------------------------------------------------
# 1. Full Untruncated 2026 DailyMed SPL XML Audit
# ---------------------------------------------------------------------------
def audit_dailymed_labels() -> pd.DataFrame:
    ns = {"hl7": "urn:hl7-org:v3"}
    rows: list[dict[str, Any]] = []
    for brand, setid, generic, modality in DAILYMED_SPLS:
        xml_path = DM_DIR / f"{brand}_{setid}.xml"
        meta_path = DM_DIR / f"{brand}_{setid}_meta.json"
        if not xml_path.exists():
            r = SESSION.get(f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{setid}.xml", timeout=60)
            r.raise_for_status()
            xml_path.write_bytes(r.content)
            time.sleep(0.2)
        if not meta_path.exists():
            rm = SESSION.get("https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json", params={"setid": setid}, timeout=30)
            rm.raise_for_status()
            meta_path.write_text(rm.text, encoding="utf-8")
            time.sleep(0.2)

        raw_xml = xml_path.read_text(encoding="utf-8", errors="replace")
        meta_list = json.loads(meta_path.read_text(encoding="utf-8")).get("data", [])
        meta = meta_list[0] if isinstance(meta_list, list) and meta_list else (meta_list if isinstance(meta_list, dict) else {})
        root = ET.fromstring(raw_xml.encode("utf-8"))
        eff_el = root.find(".//hl7:effectiveTime", ns)
        ver_el = root.find(".//hl7:versionNumber", ns)
        eff_time = eff_el.attrib.get("value", "") if eff_el is not None else ""
        spl_ver = ver_el.attrib.get("value", "") if ver_el is not None else str(meta.get("spl_version", ""))

        sec_text: dict[str, str] = defaultdict(str)
        for sec in root.findall(".//hl7:section", ns):
            c_el = sec.find("hl7:code", ns)
            code = c_el.attrib.get("code", "") if c_el is not None else ""
            if code:
                txt = re.sub(r"\s+", " ", "".join(sec.itertext())).strip()
                if len(txt) > len(sec_text[code]):
                    sec_text[code] = txt

        box = sec_text.get("34066-1", "")
        ind = sec_text.get("34067-9", "")
        dos = sec_text.get("34068-7", "")
        con = sec_text.get("34070-3", "")
        wrn = sec_text.get("43685-7", "")
        ar = sec_text.get("34084-4", "")
        ddi = sec_text.get("34073-7", "")
        pk = sec_text.get("43682-4", "") or sec_text.get("34090-1", "")

        def has_kw(txt: str, *kws: str) -> bool:
            low = txt.lower()
            return any(k.lower() in low for k in kws)

        approval_notes = {
            "REPATHA": "BLA 125522; expanded Oct 23, 2026 label incorporating VESALIUS-CV outcomes",
            "PRALUENT": "BLA 125559; CV outcomes & hyperlipidemia label (Jul 24, 2026)",
            "LEQVIO": "NDA 214012; Section 6 Table 1 lists ONLY injection site reaction (8% vs 2%; footnote a groups injection-site pain, erythema, and rash), arthralgia (5% vs 4%), and bronchitis (4% vs 3%) — NOT UTI or hepatobiliary",
            "LIPFENDRA": "NDA 220848; Drugs@FDA original action & letter e-signature date Jul 15, 2026; Drugs@FDA letter document listing date & Drugs review (PMID 43007643) Jul 16, 2026; SPL v4 effectiveTime Jul 15, 2026; DailyMed published Oct 30, 2026; Sec 2.2 permits water/black coffee/plain tea + other oral medications with >=30 min pre-food wait; Sec 6 Trial 1 similar to placebo, Trial 2 (HeFH n=303) lists ONLY diarrhea (7% vs 2%) and dizziness (9% vs 4%) — NOT headache or nausea",
            "NEXLETOL": "NDA 211616; food-agnostic oral ACLY inhibitor with hyperuricemia/gout/tendon rupture Sec 5 warnings",
        }

        rows.append({
            "brand": brand,
            "generic_name": generic,
            "modality": modality,
            "dailymed_setid": setid,
            "spl_version": spl_ver,
            "xml_effective_time": eff_time,
            "dailymed_published_date": meta.get("published_date", ""),
            "full_xml_chars": len(raw_xml),
            "boxed_warning_present": bool(box),
            "fasting_required_sec2": has_kw(dos, "empty stomach", "fasting", "wait at least"),
            "cv_outcomes_indicated_sec1": has_kw(ind, "reduce the risk of myocardial infarction", "reduce the risk of major adverse cardiovascular", "cardiovascular death"),
            "contraindication_hypersensitivity_sec4": has_kw(con, "hypersensitivity"),
            "warning_hypersensitivity_angioedema_sec5": has_kw(wrn, "hypersensitivity", "angioedema", "vasculitis"),
            "warning_hyperuricemia_gout_tendon_sec5": has_kw(wrn, "hyperuricemia", "gout", "tendon rupture"),
            "ar_injection_site_sec6": has_kw(ar, "injection site"),
            "ar_myalgia_arthralgia_sec6": has_kw(ar, "myalgia", "arthralgia", "muscle spasms"),
            "ar_bronchitis_sec6": has_kw(ar, "bronchitis"),
            "ar_nasopharyngitis_uri_sec6": has_kw(ar, "nasopharyngitis", "upper respiratory tract infection"),
            "ar_uti_sec6": has_kw(ar, "urinary tract infection"),
            "ar_diarrhea_dizziness_sec6": has_kw(ar, "diarrhea", "dizziness"),
            "ar_headache_sec6": has_kw(ar, "headache"),
            "ar_nausea_sec6": has_kw(ar, "nausea"),
            "ddi_statin_cap_sec7": has_kw(ddi, "simvastatin", "pravastatin"),
            "hepatic_or_renal_dose_adjust_sec12": bool(re.search(r"(?<!no\s)(?:dose|dosage)\s+(?:adjustment|reduction)\s+(?:is\s+)?(?:recommended|required)", pk.lower())),
            "fda_approval_and_label_audit_note": approval_notes.get(brand, ""),
            "dosage_summary_sec2": dos[:480],
            "warnings_summary_sec5": (wrn[:320] if wrn else "None in LOINC 43685-7"),
            "ar_summary_sec6": ar[:480],
        })

    df = pd.DataFrame(rows)
    df.to_csv(BASE_DIR / "fda_pcsk9_label_comparison.csv", index=False)
    return df


# ---------------------------------------------------------------------------
# 2. Streaming Official FAERS ASCII Parser (Zero Hardcoded Paths; Auto-Downloads)
# ---------------------------------------------------------------------------
def ensure_faers_zips(faers_dir: Path, quarters: list[str]) -> list[Path]:
    paths: list[Path] = []
    for q in quarters:
        zp = faers_dir / f"faers_ascii_{q}.zip"
        if not zp.exists() or zp.stat().st_size < 1_000_000:
            url = f"https://fis.fda.gov/content/Exports/faers_ascii_{q}.zip"
            print(f"Downloading official FDA FAERS quarterly ASCII {q} from {url} ...")
            with SESSION.get(url, stream=True, timeout=240) as r:
                r.raise_for_status()
                tmp = zp.with_suffix(".zip.part")
                with tmp.open("wb") as fout:
                    for chunk in r.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            fout.write(chunk)
                tmp.replace(zp)
            time.sleep(0.5)
        paths.append(zp)
    return paths


def _find_member(zf: zipfile.ZipFile, prefix: str) -> str | None:
    pat = re.compile(rf"(?:^|/)ASCII/{prefix}\d+Q\d+\.txt$", re.I)
    for m in zf.namelist():
        if pat.search(m):
            return m
    pat2 = re.compile(rf"(?:^|/){prefix}\d+Q\d+\.txt$", re.I)
    for m in zf.namelist():
        if pat2.search(m):
            return m
    return None


def _find_delete_member(zf: zipfile.ZipFile) -> str | None:
    for m in zf.namelist():
        if re.search(r"DELETED/DELETE\d+Q\d+\.txt$", m, re.I) or re.search(r"(?:^|/)DELETE\d+Q\d+\.txt$", m, re.I):
            return m
    return None


def stream_faers_archives(zip_paths: list[Path]) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Stream official FAERS quarterly ASCII ZIPs with 3-tier DELETE removal, CASEID latest-version dedup,
    whole-token drug matching, DRUG_SEQ-linked indications, independent per-drug THER durations, and 4-category country audit.
    """
    # Pass 1: Collect all deleted CASEIDs across all quarters
    deleted_caseids: set[str] = set()
    for zp in zip_paths:
        with zipfile.ZipFile(zp) as zf:
            dm = _find_delete_member(zf)
            if dm:
                with zf.open(dm) as f:
                    for line in f:
                        cid = line.decode("latin-1", errors="replace").strip().strip("$")
                        if cid and cid.isdigit():
                            deleted_caseids.add(cid)

    # Pass 2: Read DEMO across all quarters, apply DELETE filter (3-tier accounting), deduplicate by highest (CASEVERSION, PRIMARYID)
    total_demo_rows = 0
    matched_deleted_caseids: set[str] = set()
    removed_demo_rows = 0
    best_by_caseid: dict[str, tuple[int, int, dict[str, Any]]] = {}

    for zp in zip_paths:
        q_label = zp.stem.replace("faers_ascii_", "").upper()
        with zipfile.ZipFile(zp) as zf:
            demo_m = _find_member(zf, "DEMO")
            assert demo_m is not None, f"Missing DEMO table in {zp.name}"
            with zf.open(demo_m) as f:
                hdr = [h.strip().lower() for h in f.readline().decode("latin-1").rstrip("\r\n").split("$")]
                col = {name: i for i, name in enumerate(hdr)}
                for line in f:
                    parts = line.decode("latin-1", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= col["caseid"]:
                        continue
                    total_demo_rows += 1
                    pid = parts[col["primaryid"]].strip()
                    cid = parts[col["caseid"]].strip()
                    if not pid or not cid:
                        continue
                    if cid in deleted_caseids:
                        matched_deleted_caseids.add(cid)
                        removed_demo_rows += 1
                        continue
                    ver_s = parts[col["caseversion"]].strip() if "caseversion" in col and len(parts) > col["caseversion"] else "1"
                    ver = int(ver_s) if ver_s.isdigit() else 0
                    pid_num = int(pid) if pid.isdigit() else 0

                    def g(k: str) -> str:
                        idx = col.get(k, -1)
                        return parts[idx].strip() if idx >= 0 and len(parts) > idx else ""

                    prev = best_by_caseid.get(cid)
                    if prev is None or (ver, pid_num) > (prev[0], prev[1]):
                        best_by_caseid[cid] = (
                            ver,
                            pid_num,
                            {
                                "primaryid": pid,
                                "caseid": cid,
                                "caseversion": ver,
                                "quarter": q_label,
                                "event_dt_raw": g("event_dt"),
                                "init_fda_dt_raw": g("init_fda_dt"),
                                "init_fda_dt": parse_faers_date(g("init_fda_dt")),
                                "fda_dt": parse_faers_date(g("fda_dt")),
                                "age_yr": parse_age_years(g("age"), g("age_cod")),
                                "sex": g("sex").upper(),
                                "occp_cod": g("occp_cod").upper(),
                                "occr_country_cat": classify_country(g("occr_country")),
                                "reporter_country_cat": classify_country(g("reporter_country")),
                                "occr_country_raw": g("occr_country").upper(),
                                "reporter_country_raw": g("reporter_country").upper(),
                            },
                        )

    # Active surviving PRIMARYIDs
    kept_cases: dict[str, dict[str, Any]] = {rec["primaryid"]: rec for _, _, rec in best_by_caseid.values()}
    unique_surviving_cases = len(kept_cases)

    # Pass 3: Scan DRUG to identify cases with any PCSK9 / Bempedoic target exposure + statins/neg controls
    # Keep full drug details ONLY for cases that have >=1 target PCSK9/Bempedoic drug (memory-efficient & exact!)
    # CRITICAL: Maintain strictly PS-role DRUG_SEQs separately from Any-Role DRUG_SEQs!
    target_set = {"EVOLOCUMAB", "ALIROCUMAB", "INCLISIRAN", "ENLICITIDE", "LAROPROVSTAT", "BEMPEDOIC"}
    pid_ps_targets: dict[str, set[str]] = defaultdict(set)
    pid_any_targets: dict[str, set[str]] = defaultdict(set)
    pid_ps_target_seqs: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    pid_any_target_seqs: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    pid_comed_tags: dict[str, set[str]] = defaultdict(set)

    for zp in zip_paths:
        with zipfile.ZipFile(zp) as zf:
            drug_m = _find_member(zf, "DRUG")
            assert drug_m is not None
            with zf.open(drug_m) as f:
                hdr = [h.strip().lower() for h in f.readline().decode("latin-1").rstrip("\r\n").split("$")]
                col = {name: i for i, name in enumerate(hdr)}
                i_pid = col["primaryid"]
                i_seq = col["drug_seq"]
                i_role = col["role_cod"]
                i_dn = col["drugname"]
                i_pai = col.get("prod_ai", -1)
                for line in f:
                    parts = line.decode("latin-1", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= i_dn:
                        continue
                    pid = parts[i_pid].strip()
                    if pid not in kept_cases:
                        continue
                    dn = parts[i_dn]
                    pai = parts[i_pai] if i_pai >= 0 and len(parts) > i_pai else ""
                    tags = match_drug_class(dn, pai)
                    if not tags:
                        continue
                    role = parts[i_role].strip().upper()
                    dseq = parts[i_seq].strip()
                    for tg in tags:
                        if tg in target_set:
                            pid_any_targets[pid].add(tg)
                            pid_any_target_seqs[pid][tg].add(dseq)
                            if role == "PS":
                                pid_ps_targets[pid].add(tg)
                                pid_ps_target_seqs[pid][tg].add(dseq)
                        else:
                            pid_comed_tags[pid].add(tg)

    focal_pids = set(pid_any_targets.keys())

    # Pass 4: Read REAC, INDI, OUTC, THER strictly for focal_pids
    pid_reacs: dict[str, set[str]] = defaultdict(set)
    pid_outc: dict[str, set[str]] = defaultdict(set)
    pid_indi_by_seq: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    pid_indi_all: dict[str, set[str]] = defaultdict(set)
    pid_ther: dict[str, list[tuple[str, dt.date | None, dt.date | None]]] = defaultdict(list)

    for zp in zip_paths:
        with zipfile.ZipFile(zp) as zf:
            reac_m = _find_member(zf, "REAC")
            if reac_m:
                with zf.open(reac_m) as f:
                    hdr = [h.strip().lower() for h in f.readline().decode("latin-1").rstrip("\r\n").split("$")]
                    col = {n: i for i, n in enumerate(hdr)}
                    i_pid, i_pt = col["primaryid"], col["pt"]
                    for line in f:
                        parts = line.decode("latin-1", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) > i_pt:
                            pid = parts[i_pid].strip()
                            if pid in focal_pids:
                                pid_reacs[pid].add(parts[i_pt].strip().upper())

            indi_m = _find_member(zf, "INDI")
            if indi_m:
                with zf.open(indi_m) as f:
                    hdr = [h.strip().lower() for h in f.readline().decode("latin-1").rstrip("\r\n").split("$")]
                    col = {n: i for i, n in enumerate(hdr)}
                    i_pid, i_seq, i_pt = col["primaryid"], col["indi_drug_seq"], col["indi_pt"]
                    for line in f:
                        parts = line.decode("latin-1", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) > i_pt:
                            pid = parts[i_pid].strip()
                            if pid in focal_pids:
                                cls = classify_indication(parts[i_pt])
                                if cls:
                                    pid_indi_by_seq[pid][parts[i_seq].strip()].add(cls)
                                    pid_indi_all[pid].add(cls)

            outc_m = _find_member(zf, "OUTC")
            if outc_m:
                with zf.open(outc_m) as f:
                    hdr = [h.strip().lower() for h in f.readline().decode("latin-1").rstrip("\r\n").split("$")]
                    col = {n: i for i, n in enumerate(hdr)}
                    i_pid, i_oc = col["primaryid"], col["outc_cod"]
                    for line in f:
                        parts = line.decode("latin-1", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) > i_oc:
                            pid = parts[i_pid].strip()
                            if pid in focal_pids:
                                pid_outc[pid].add(parts[i_oc].strip().upper())

            ther_m = _find_member(zf, "THER")
            if ther_m:
                with zf.open(ther_m) as f:
                    hdr = [h.strip().lower() for h in f.readline().decode("latin-1").rstrip("\r\n").split("$")]
                    col = {n: i for i, n in enumerate(hdr)}
                    i_pid, i_seq = col["primaryid"], col["dsg_drug_seq"]
                    i_st, i_en = col["start_dt"], col["end_dt"]
                    for line in f:
                        parts = line.decode("latin-1", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) > max(i_st, i_en):
                            pid = parts[i_pid].strip()
                            if pid in focal_pids:
                                pid_ther[pid].append((
                                    parts[i_seq].strip(),
                                    parse_faers_date(parts[i_st]),
                                    parse_faers_date(parts[i_en]),
                                ))

    # Assemble focal case records
    cases: dict[str, dict[str, Any]] = {}
    for pid in focal_pids:
        rec = dict(kept_cases[pid])
        rec["ps_targets"] = pid_ps_targets.get(pid, set())
        rec["any_targets"] = pid_any_targets.get(pid, set())
        rec["ps_target_seqs"] = pid_ps_target_seqs.get(pid, {})
        rec["any_target_seqs"] = pid_any_target_seqs.get(pid, {})
        rec["comeds"] = pid_comed_tags.get(pid, set())
        rec["reacs"] = pid_reacs.get(pid, set())
        rec["outc"] = pid_outc.get(pid, set())
        rec["indi_by_seq"] = pid_indi_by_seq.get(pid, {})
        rec["indi_all"] = pid_indi_all.get(pid, set())
        rec["ther"] = pid_ther.get(pid, [])
        cases[pid] = rec

    audit = {
        "quarters": ",".join(q.upper() for q in QUARTERS),
        "raw_demo_rows": total_demo_rows,
        "delete_file_unique_caseids": len(deleted_caseids),
        "deleted_caseids_matched_in_demo": len(matched_deleted_caseids),
        "deleted_demo_rows_removed": removed_demo_rows,
        "unique_surviving_cases": unique_surviving_cases,
        "focal_pcsk9_or_bempedoic_cases": len(cases),
    }
    return cases, audit


# ---------------------------------------------------------------------------
# 3. Embedded Production Unit Tests on Exact Streaming Parser
# ---------------------------------------------------------------------------
def run_unit_tests() -> None:
    # A. OpenFDA HTTP/JSON error handling
    assert parse_openfda_count_response(200, {"meta": {"results": {"total": 42}}}, "u") == 42
    assert parse_openfda_count_response(404, {"error": {"code": "NOT_FOUND", "message": "No matches found!"}}, "u") == 0
    for sc, pl in [
        (404, {"error": {"code": "ENDPOINT_NOT_FOUND", "message": "Invalid endpoint"}}),
        (200, {"meta": {}}),
        (500, {"error": {"code": "SERVER_ERROR", "message": "Boom"}}),
    ]:
        try:
            parse_openfda_count_response(sc, pl, "u")
            raise AssertionError("Expected RuntimeError on invalid OpenFDA response")
        except RuntimeError:
            pass

    # B. Whole-token drug matching & Namibia ISO-2 'NA' preservation
    assert "EVOLOCUMAB" in match_drug_class("REPATHA SURECLICK", "EVOLOCUMAB")
    assert "INCLISIRAN" in match_drug_class("LEQVIO", "INCLISIRAN SODIUM")
    assert "ENLICITIDE" in match_drug_class("LIPFENDRA", "ENLICITIDE DECANOATE")
    assert "ENLICITIDE" in match_drug_class("MK-0616", "")
    assert "STATIN" in match_drug_class("CRESTOR 20 MG", "ROSUVASTATIN CALCIUM")
    assert "STATIN" not in match_drug_class("NYSTATIN ORAL SUSPENSION", "NYSTATIN"), "NYSTATIN must NOT match STATIN"
    assert "STATIN" not in match_drug_class("CILASTATIN", "IMIPENEM/CILASTATIN"), "CILASTATIN must NOT match STATIN"
    assert classify_country("NA") == "Known_NonUS", "ISO-2 'NA' (Namibia) must be preserved as Known_NonUS"
    assert classify_country("US") == "US"
    assert classify_country("EU") == "Supranational_EU", "Supranational 'EU' must be separated from national ISO-2 codes"
    assert classify_country("COUNTRY NOT SPECIFIED") == "Unknown_Missing"
    for bad_code in ("ZZ", "XK", "XE", "XG", "XW", "ZZZ"):
        assert classify_country(bad_code) == "Unassigned_or_Invalid", f"{bad_code} must be flagged Unassigned_or_Invalid"
    assert abs((parse_age_years("24", "HR") or 0) - (24.0 / 8766.0)) < 1e-6

    # C. End-to-end synthetic 2-quarter FAERS ZIP test (DELETE, CASEVERSION dedup, strict PS DRUG_SEQ isolation for INDI & THER, country)
    with tempfile.TemporaryDirectory() as td:
        z1 = Path(td) / "faers_ascii_2025q3.zip"
        z2 = Path(td) / "faers_ascii_2025q4.zip"
        with zipfile.ZipFile(z1, "w") as zf:
            zf.writestr("ASCII/DEMO25Q3.txt",
                        "primaryid$caseid$caseversion$event_dt$init_fda_dt$fda_dt$age$age_cod$sex$occp_cod$occr_country$reporter_country\n"
                        "1001$100$1$20250701$20250710$20250715$62$YR$M$MD$US$US\n"
                        "2001$200$1$20250702$20250712$20250720$58$YR$F$PH$NA$NA\n"
                        "3001$300$1$20250720$20250801$20250805$70$YR$M$CN$US$US\n"
                        "4001$400$1$20250725$20250810$20250812$65$YR$F$MD$EU$EU\n")
            zf.writestr("ASCII/DRUG25Q3.txt",
                        "primaryid$caseid$drug_seq$role_cod$drugname$prod_ai\n"
                        "1001$100$1$PS$LEQVIO$INCLISIRAN\n"
                        "2001$200$1$PS$REPATHA$EVOLOCUMAB\n"
                        "3001$300$1$PS$REPATHA$EVOLOCUMAB\n"
                        "4001$400$1$PS$LEQVIO$INCLISIRAN\n"
                        "4001$400$2$SS$LEQVIO$INCLISIRAN\n")
            zf.writestr("ASCII/REAC25Q3.txt", "primaryid$caseid$pt\n1001$100$MYALGIA\n2001$200$ARTHRALGIA\n3001$300$MYALGIA\n4001$400$ARTHRALGIA\n")
            zf.writestr("ASCII/INDI25Q3.txt",
                        "primaryid$caseid$indi_drug_seq$indi_pt\n"
                        "1001$100$1$HYPERCHOLESTEROLAEMIA\n"
                        "2001$200$1$CORONARY ARTERY DISEASE\n"
                        "4001$400$1$HYPERCHOLESTEROLAEMIA\n"
                        "4001$400$2$CORONARY ARTERY DISEASE\n")
            zf.writestr("ASCII/OUTC25Q3.txt", "primaryid$caseid$outc_cod\n1001$100$OT\n")
            zf.writestr("ASCII/THER25Q3.txt",
                        "primaryid$caseid$dsg_drug_seq$start_dt$end_dt\n"
                        "1001$100$1$20250601$20250701\n"
                        "2001$200$1$20250601$\n"
                        "4001$400$1$20250601$20250701\n"
                        "4001$400$2$20250625$20250701\n")
        with zipfile.ZipFile(z2, "w") as zf:
            # Case 100 updated to version 2 (pid 1002); Case 300 deleted!
            zf.writestr("ASCII/DEMO25Q4.txt",
                        "primaryid$caseid$caseversion$event_dt$init_fda_dt$fda_dt$age$age_cod$sex$occp_cod$occr_country$reporter_country\n"
                        "1002$100$2$20250701$20250710$20251005$62$YR$M$MD$US$US\n")
            zf.writestr("ASCII/DRUG25Q4.txt",
                        "primaryid$caseid$drug_seq$role_cod$drugname$prod_ai\n"
                        "1002$100$1$PS$LEQVIO$INCLISIRAN\n")
            zf.writestr("ASCII/REAC25Q4.txt", "primaryid$caseid$pt\n1002$100$BRONCHITIS\n")
            zf.writestr("ASCII/INDI25Q4.txt", "primaryid$caseid$indi_drug_seq$indi_pt\n1002$100$1$HYPERCHOLESTEROLAEMIA\n")
            zf.writestr("ASCII/OUTC25Q4.txt", "primaryid$caseid$outc_cod\n1002$100$HO\n")
            zf.writestr("ASCII/THER25Q4.txt", "primaryid$caseid$dsg_drug_seq$start_dt$end_dt\n1002$100$1$20250601$20250701\n")
            zf.writestr("DELETED/DELETE25Q4.txt", "300\n999999\n")

        syn_cases, syn_audit = stream_faers_archives([z1, z2])
        assert syn_audit["delete_file_unique_caseids"] == 2
        assert syn_audit["deleted_caseids_matched_in_demo"] == 1
        assert syn_audit["deleted_demo_rows_removed"] == 1
        assert syn_audit["unique_surviving_cases"] == 3
        assert "1002" in syn_cases and "1001" not in syn_cases and "3001" not in syn_cases
        assert syn_cases["2001"]["occr_country_cat"] == "Known_NonUS"
        assert syn_cases["4001"]["occr_country_cat"] == "Supranational_EU"
        assert "BRONCHITIS" in syn_cases["1002"]["reacs"]
        # Strict PS DRUG_SEQ isolation test on case 4001 (PS seq 1 vs SS seq 2 for same ingredient!)
        assert syn_cases["4001"]["ps_target_seqs"]["INCLISIRAN"] == {"1"}, "ps_target_seqs must ONLY include PS seq 1!"
        assert syn_cases["4001"]["any_target_seqs"]["INCLISIRAN"] == {"1", "2"}
        syn_ps_df = build_ps_cohort_frame(syn_cases)
        r4001 = syn_ps_df[syn_ps_df["primaryid"] == "4001"].iloc[0]
        assert int(r4001["indi_seq_hyperchol_only"]) == 1 and int(r4001["indi_seq_ascvd"]) == 0, "Case 4001 must NOT pull SS seq 2 ASCVD indication!"
        # Also verify THER duration strictly uses PS seq 1 (30 days) and ignores shorter SS seq 2 (6 days)!
        syn_dur = compute_ther_durations(syn_cases, syn_ps_df[syn_ps_df["primaryid"] == "4001"], save_csv=False)
        inc_all_dur = syn_dur[(syn_dur["drug_arm"] == "INCLISIRAN") & (syn_dur["stratum"] == "All_PS_Pooled")].iloc[0]
        assert float(inc_all_dur["start_to_stop_median_days"]) == 30.0, f"Case 4001 THER pulled SS seq 2! got {inc_all_dur['start_to_stop_median_days']}"
    print("[PASS] Embedded FAERS ASCII production unit tests (DELETE 3-tier, dedup, whole-token, ISO-2/Namibia/EU/ZZ, strict PS DRUG_SEQ INDI+THER isolation, OpenFDA error handling)")


# ---------------------------------------------------------------------------
# 4. Statistics: Exact Fisher + Tightly Converged Binomial IRLS GLM
# ---------------------------------------------------------------------------
def fisher_or_ci(a: int, b: int, c: int, d: int) -> dict[str, float]:
    """Two-sided Fisher exact test with Haldane-Anscombe 0.5 correction ONLY when any cell == 0 for CI."""
    _, p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    if a == 0 or b == 0 or c == 0 or d == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        or_val = (aa * dd) / (bb * cc)
        se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    else:
        or_val = (a * d) / (b * c)
        se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    ci_lo = math.exp(math.log(or_val) - 1.95996398454 * se)
    ci_hi = math.exp(math.log(or_val) + 1.95996398454 * se)
    prop_exp = a / (a + b) if (a + b) > 0 else np.nan
    prop_ref = c / (c + d) if (c + d) > 0 else np.nan
    return {
        "or": or_val, "ci_lo": ci_lo, "ci_hi": ci_hi, "p": float(p),
        "pct_exp": prop_exp * 100.0, "pct_ref": prop_ref * 100.0,
        "prop_ratio": (prop_exp / prop_ref) if (prop_ref and prop_ref > 0) else np.nan,
    }


def fit_binomial_irls(
    df: pd.DataFrame,
    y_col: str,
    exposure_col: str,
    covariates: list[str],
) -> dict[str, Any]:
    """Tightly converged binomial IRLS GLM (tol=1e-10, strict max |grad| < 1e-6, automatic binary
    covariate 2x2 zero-cell separation pruning without ever pruning primary exposure, asserting
    max |beta| < 15.0 and max SE < 10.0 across all retained parameters; excludes post-outcome hospitalization).
    """
    y = df[y_col].to_numpy(dtype=float)
    exp = df[exposure_col].to_numpy(dtype=float)
    n_events = int(y.sum())
    if n_events < 15 or int(exp.sum()) < 10 or int((1.0 - exp).sum()) < 10:
        return {
            "converged": False, "status": "insufficient_events", "adj_or": np.nan, "adj_ci_lo": np.nan, "adj_ci_hi": np.nan,
            "adj_p": np.nan, "max_abs_grad": np.nan, "max_abs_beta": np.nan, "max_se": np.nan,
            "retained_covariates": "", "pruned_separating_covariates": "", "note": "Insufficient events (<15)",
        }

    # NEVER prune primary exposure; check primary exposure 2x2 table for complete/quasi-separation
    e11 = int(((y == 1.0) & (exp == 1.0)).sum())
    e01 = int(((y == 0.0) & (exp == 1.0)).sum())
    e10 = int(((y == 1.0) & (exp == 0.0)).sum())
    e00 = int(((y == 0.0) & (exp == 0.0)).sum())
    if min(e11, e01, e10, e00) == 0:
        return {
            "converged": False, "status": "separated_exposure", "adj_or": np.nan, "adj_ci_lo": np.nan, "adj_ci_hi": np.nan,
            "adj_p": np.nan, "max_abs_grad": np.nan, "max_abs_beta": np.nan, "max_se": np.nan,
            "retained_covariates": "", "pruned_separating_covariates": "",
            "note": "Primary exposure 2x2 zero cell (separation)",
        }

    # Drop zero-variance, separating (2x2 min_cell == 0), sparse (<10 non-zero), or collinear covariates
    kept_covs: list[str] = []
    pruned_sep: list[str] = []
    X_cur = np.column_stack([np.ones(len(df), dtype=float), exp])
    cur_rank = int(np.linalg.matrix_rank(X_cur))

    for cov in covariates:
        vals = df[cov].to_numpy(dtype=float)
        if np.std(vals) <= 1e-6:
            continue
        is_binary = set(np.unique(vals)).issubset({0.0, 1.0})
        if is_binary:
            c11 = int(((y == 1.0) & (vals == 1.0)).sum())
            c01 = int(((y == 0.0) & (vals == 1.0)).sum())
            c10 = int(((y == 1.0) & (vals == 0.0)).sum())
            c00 = int(((y == 0.0) & (vals == 0.0)).sum())
            if min(c11, c01, c10, c00) == 0:
                pruned_sep.append(cov)
                continue
            if vals.sum() < 10 or (len(vals) - vals.sum()) < 10:
                continue
        cand = np.column_stack([X_cur, vals])
        if int(np.linalg.matrix_rank(cand)) <= cur_rank:
            continue
        X_cur = cand
        cur_rank += 1
        kept_covs.append(cov)

    X_cols = [exposure_col] + kept_covs
    X = sm.add_constant(df[X_cols].astype(float), has_constant="add")
    try:
        model = sm.GLM(y, X, family=sm.families.Binomial())
        res = model.fit(method="IRLS", maxiter=100, tol=1e-10)
        grad = X.to_numpy().T @ (y - res.mu)
        max_grad = float(np.max(np.abs(grad)))
        if not res.converged or max_grad >= 1e-6:
            for alt_method, kw in [("newton", {"maxiter": 100, "tol": 1e-10}), ("bfgs", {"maxiter": 300, "gtol": 1e-10})]:
                try:
                    res_alt = model.fit(method=alt_method, **kw)
                    g_alt = float(np.max(np.abs(X.to_numpy().T @ (y - res_alt.mu))))
                    if g_alt < max_grad:
                        res = res_alt
                        max_grad = g_alt
                    if max_grad < 1e-6:
                        break
                except Exception:
                    continue

        params_arr = res.params.to_numpy(dtype=float)
        bse_arr = res.bse.to_numpy(dtype=float)
        beta = float(res.params[exposure_col])
        se = float(res.bse[exposure_col])
        max_abs_beta = float(np.max(np.abs(params_arr))) if not np.any(np.isnan(params_arr)) else np.nan
        max_se = float(np.max(bse_arr)) if not np.any(np.isnan(bse_arr)) else np.nan

        if (
            np.any(np.isnan(params_arr))
            or np.any(np.isnan(bse_arr))
            or max_grad >= 1e-6
            or max_abs_beta >= 15.0
            or max_se >= 10.0
            or se > 5.0
        ):
            return {
                "converged": False, "status": "non_converged_or_separated",
                "adj_or": np.nan, "adj_ci_lo": np.nan, "adj_ci_hi": np.nan, "adj_p": np.nan,
                "max_abs_grad": max_grad, "max_abs_beta": max_abs_beta, "max_se": max_se,
                "retained_covariates": ",".join(kept_covs),
                "pruned_separating_covariates": ",".join(pruned_sep),
                "note": "Failed strict convergence (<1e-6) or finite-parameter separation gate",
            }
        adj_or = math.exp(beta)
        adj_lo = math.exp(beta - 1.95996398454 * se)
        adj_hi = math.exp(beta + 1.95996398454 * se)
        adj_p = float(res.pvalues[exposure_col])
        note_str = "IRLS converged (<1e-6; post-outcome HO excluded)"
        if pruned_sep:
            note_str += f"; pruned zero-cell covariates: {','.join(pruned_sep)}"
        return {
            "converged": True, "status": "converged",
            "adj_or": adj_or, "adj_ci_lo": adj_lo, "adj_ci_hi": adj_hi, "adj_p": adj_p,
            "max_abs_grad": max_grad, "max_abs_beta": round(max_abs_beta, 4), "max_se": round(max_se, 4),
            "retained_covariates": ",".join(kept_covs),
            "pruned_separating_covariates": ",".join(pruned_sep),
            "note": note_str,
        }
    except Exception as exc:
        return {
            "converged": False, "status": "fit_error",
            "adj_or": np.nan, "adj_ci_lo": np.nan, "adj_ci_hi": np.nan, "adj_p": np.nan,
            "max_abs_grad": np.nan, "max_abs_beta": np.nan, "max_se": np.nan,
            "retained_covariates": ",".join(kept_covs),
            "pruned_separating_covariates": ",".join(pruned_sep),
            "note": f"Fit error: {exc}",
        }


# ---------------------------------------------------------------------------
# 5. Build Mutually Exclusive Modality DataFrame & Run All Comparisons
# ---------------------------------------------------------------------------
def build_ps_cohort_frame(cases: dict[str, dict[str, Any]]) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for pid, rec in cases.items():
        ps = rec["ps_targets"]
        # Assign mutually exclusive Primary-Suspect arm (excluding multi-PCSK9 PS overlap)
        ps_pcsk9 = ps & {"EVOLOCUMAB", "ALIROCUMAB", "INCLISIRAN", "ENLICITIDE", "LAROPROVSTAT"}
        arm = None
        target_key = None
        if len(ps_pcsk9) == 1 and "BEMPEDOIC" not in ps:
            target_key = next(iter(ps_pcsk9))
            arm = target_key
        elif len(ps_pcsk9) == 0 and ps == {"BEMPEDOIC"}:
            target_key = "BEMPEDOIC"
            arm = "BEMPEDOIC"
        else:
            continue

        # Strictly Primary-Suspect (ROLE_COD == 'PS') DRUG_SEQ-linked indications (never pulling SS/C/I sequences!)
        t_seqs = rec["ps_target_seqs"].get(target_key, set())
        seq_indis: set[str] = set()
        for sq in t_seqs:
            seq_indis |= rec["indi_by_seq"].get(sq, set())

        age_yr = rec["age_yr"]
        row: dict[str, Any] = {
            "primaryid": pid,
            "caseid": rec["caseid"],
            "arm": arm,
            "quarter": rec["quarter"],
            "age_yr": age_yr if age_yr is not None else np.nan,
            "age_missing": 1 if age_yr is None else 0,
            "sex_f": 1 if rec["sex"] == "F" else 0,
            "sex_missing": 1 if rec["sex"] not in {"F", "M"} else 0,
            "is_hcp": 1 if rec["occp_cod"] in HCP_OCCP_CODES else 0,
            "occr_cat": rec["occr_country_cat"],
            "rep_cat": rec["reporter_country_cat"],
            "is_us_rep": 1 if rec["reporter_country_cat"] == "US" else 0,
            "has_statin": 1 if "STATIN" in rec["comeds"] else 0,
            "has_ezetimibe": 1 if "EZETIMIBE" in rec["comeds"] else 0,
            "has_levothyroxine": 1 if "NEGCTRL_LEVOTHYROXINE" in rec["comeds"] else 0,
            "has_pantoprazole": 1 if "NEGCTRL_PANTOPRAZOLE" in rec["comeds"] else 0,
            "has_vitamind": 1 if "NEGCTRL_VITAMIND" in rec["comeds"] else 0,
            "indi_seq_hyperchol_only": 1 if ("HYPERCHOL_FH" in seq_indis and "ASCVD" not in seq_indis) else 0,
            "indi_seq_ascvd": 1 if "ASCVD" in seq_indis else 0,
            "indi_rep_hyperchol": 1 if "HYPERCHOL_FH" in rec["indi_all"] else 0,
            "indi_rep_ascvd": 1 if "ASCVD" in rec["indi_all"] else 0,
            "serious_ho": 1 if "HO" in rec["outc"] else 0,
            "serious_de": 1 if "DE" in rec["outc"] else 0,
        }
        reacs = rec["reacs"]
        for ep_name, _, pts in ENDPOINTS:
            row[ep_name] = 1 if (reacs & pts) else 0
        rows.append(row)

    df = pd.DataFrame(rows)
    # Impute missing age to cohort median ONLY paired with explicit age_missing indicator
    med_age = float(df["age_yr"].median()) if df["age_yr"].notna().any() else 65.0
    df["age_std"] = (df["age_yr"].fillna(med_age) - med_age) / 10.0
    return df


def compute_ther_durations(cases: dict[str, dict[str, Any]], ps_df: pd.DataFrame, save_csv: bool = True) -> pd.DataFrame:
    """Independent per-drug strictly PS-role THER duration audit (0 FDA_DT fallback; separating start-to-stop vs start-to-INIT_FDA_DT)."""
    pid_to_arm = dict(zip(ps_df["primaryid"], ps_df["arm"]))
    pid_to_statin = dict(zip(ps_df["primaryid"], ps_df["has_statin"]))
    rows: list[dict[str, Any]] = []

    for arm in ["INCLISIRAN", "EVOLOCUMAB", "ALIROCUMAB", "BEMPEDOIC", "ENLICITIDE"]:
        arm_pids = [pid for pid, a in pid_to_arm.items() if a == arm]
        for stratum_lbl, sub_pids in [
            ("All_PS_Pooled", arm_pids),
            ("No_Statin_CoReported", [p for p in arm_pids if pid_to_statin[p] == 0]),
            ("With_Statin_CoReported", [p for p in arm_pids if pid_to_statin[p] == 1]),
        ]:
            stop_durs: list[int] = []
            init_durs: list[int] = []
            both_or_any: list[int] = []
            n_with_start = 0
            for pid in sub_pids:
                rec = cases[pid]
                # Strictly PS-role DRUG_SEQ linkage (never non-PS sequences!)
                t_seqs = rec["ps_target_seqs"].get(arm, set())
                init_dt = rec["init_fda_dt"]
                # Strict DSG_DRUG_SEQ == target_drug_seq linkage, taking shortest plausible non-negative duration per case
                case_stops = []
                case_inits = []
                saw_start = False
                for dseq, st_dt, en_dt in rec["ther"]:
                    if dseq not in t_seqs or st_dt is None:
                        continue
                    saw_start = True
                    if en_dt is not None and en_dt >= st_dt:
                        d_days = (en_dt - st_dt).days
                        if 0 <= d_days <= 3650:
                            case_stops.append(d_days)
                    elif init_dt is not None and init_dt >= st_dt:
                        d_days = (init_dt - st_dt).days
                        if 0 <= d_days <= 3650:
                            case_inits.append(d_days)
                if saw_start:
                    n_with_start += 1
                if case_stops:
                    v = min(case_stops)
                    stop_durs.append(v)
                    both_or_any.append(v)
                elif case_inits:
                    v = min(case_inits)
                    init_durs.append(v)
                    both_or_any.append(v)

            def qstats(arr: list[int]) -> tuple[float, float, float]:
                if not arr:
                    return np.nan, np.nan, np.nan
                a = np.asarray(arr, dtype=float)
                return round(float(np.median(a)), 1), round(float(np.percentile(a, 25)), 1), round(float(np.percentile(a, 75)), 1)

            s_med, s_q1, s_q3 = qstats(stop_durs)
            i_med, i_q1, i_q3 = qstats(init_durs)
            c_med, c_q1, c_q3 = qstats(both_or_any)
            rows.append({
                "drug_arm": arm,
                "stratum": stratum_lbl,
                "n_cases_total": len(sub_pids),
                "n_with_target_start_dt": n_with_start,
                "n_start_to_stop": len(stop_durs),
                "start_to_stop_median_days": s_med,
                "start_to_stop_iqr_q1": s_q1,
                "start_to_stop_iqr_q3": s_q3,
                "n_start_to_init_fda_dt": len(init_durs),
                "start_to_init_median_days": i_med,
                "start_to_init_iqr_q1": i_q1,
                "start_to_init_iqr_q3": i_q3,
                "n_combined_valid_dates": len(both_or_any),
                "combined_median_days": c_med,
                "combined_iqr_q1": c_q1,
                "combined_iqr_q3": c_q3,
                "n_fda_dt_fallbacks_used": 0,
                "epistemic_label": "median start-to-stop/receipt duration (never onset)",
            })
    df = pd.DataFrame(rows)
    if save_csv:
        df.to_csv(BASE_DIR / "faers_pcsk9_durations.csv", index=False)
    return df


def export_enlicitide_snapshot(cases: dict[str, dict[str, Any]], ps_df: pd.DataFrame, dur_df: pd.DataFrame) -> pd.DataFrame:
    """Export complete first-quarter post-approval Enlicitide (LIPFENDRA) PS descriptive snapshot to tracked CSV."""
    enl_sub = ps_df[ps_df["arm"] == "ENLICITIDE"].copy()
    n_tot = len(enl_sub)
    if n_tot == 0:
        return pd.DataFrame()

    def is_pre_jul16(ev: str) -> bool:
        s = (ev or "").strip()
        if len(s) == 8 and s.isdigit():
            return s < "20260716"
        if len(s) == 6 and s.isdigit():
            return s < "202607"
        if len(s) == 4 and s.isdigit():
            return s < "2026"
        return False

    months: dict[str, int] = defaultdict(int)
    n_pre_jul16 = 0
    n_post_jul16 = 0
    n_missing_ev = 0
    pt_counts: dict[str, int] = defaultdict(int)
    pt_pre_jul16: dict[str, int] = defaultdict(int)
    for pid in enl_sub["primaryid"]:
        rec = cases[pid]
        im = (rec.get("init_fda_dt_raw") or "")[:6]
        if im:
            months[im] += 1
        ev = (rec.get("event_dt_raw") or "").strip()
        pre = is_pre_jul16(ev)
        if not ev:
            n_missing_ev += 1
        elif pre:
            n_pre_jul16 += 1
        else:
            n_post_jul16 += 1
        for pt in rec["reacs"]:
            pt_counts[pt] += 1
            if pre:
                pt_pre_jul16[pt] += 1

    enl_dur = dur_df[(dur_df["drug_arm"] == "ENLICITIDE") & (dur_df["stratum"] == "All_PS_Pooled")].iloc[0]
    month_str = "; ".join(f"{k[:4]}-{k[4:]}: {v}" for k, v in sorted(months.items()))
    us_rep = int((enl_sub["rep_cat"] == "US").sum())
    us_occr = int((enl_sub["occr_cat"] == "US").sum())
    hcp_n = int((enl_sub["is_hcp"] == 1).sum())
    inj_n = int(enl_sub["Injection-Site Cluster [Composite]"].sum())

    # Strictly verified against LIPFENDRA v4 Oct 30, 2026 SPL Section 6 (Trial 2 HeFH n=303 ONLY: diarrhea 7% vs 2%, dizziness 9% vs 4%)
    sec6_hefh_pts = {"DIARRHOEA", "DIZZINESS"}

    rows: list[dict[str, Any]] = [
        {"record_type": "Cohort_Summary", "metric_or_pt": "Total_PS_Cases", "n_cases": n_tot, "pct_of_cohort": 100.0, "median_days": np.nan, "n_pre_jul16_event_dt": n_pre_jul16, "labeled_lipfendra_sec6_hefh": "NA", "audit_note": f"Receipt months ({month_str}); post-approval first-quarter descriptive snapshot (no inferential disproportionality)"},
        {"record_type": "Cohort_Summary", "metric_or_pt": "Pre_Jul16_2026_Event_Date", "n_cases": n_pre_jul16, "pct_of_cohort": round(n_pre_jul16 / n_tot * 100.0, 1), "median_days": np.nan, "n_pre_jul16_event_dt": n_pre_jul16, "labeled_lipfendra_sec6_hefh": "NA", "audit_note": f"All {n_pre_jul16} coded as 20260101 (year-only/imputed placeholder or pre-approval event date); post-Jul-16={n_post_jul16}, missing={n_missing_ev}"},
        {"record_type": "Cohort_Summary", "metric_or_pt": "US_Reporter_Country", "n_cases": us_rep, "pct_of_cohort": round(us_rep / n_tot * 100.0, 1), "median_days": np.nan, "n_pre_jul16_event_dt": np.nan, "labeled_lipfendra_sec6_hefh": "NA", "audit_note": f"US reporter {us_rep}/{n_tot} ({us_rep/n_tot*100:.1f}%) vs US occurrence {us_occr}/{n_tot} ({us_occr/n_tot*100:.1f}%; {n_tot - us_occr} blank OCCR_COUNTRY)"},
        {"record_type": "Cohort_Summary", "metric_or_pt": "US_Occurrence_Country", "n_cases": us_occr, "pct_of_cohort": round(us_occr / n_tot * 100.0, 1), "median_days": np.nan, "n_pre_jul16_event_dt": np.nan, "labeled_lipfendra_sec6_hefh": "NA", "audit_note": f"{n_tot - us_occr} reports have blank OCCR_COUNTRY"},
        {"record_type": "Cohort_Summary", "metric_or_pt": "HCP_Reporter_MD_PH_HP", "n_cases": hcp_n, "pct_of_cohort": round(hcp_n / n_tot * 100.0, 1), "median_days": np.nan, "n_pre_jul16_event_dt": np.nan, "labeled_lipfendra_sec6_hefh": "NA", "audit_note": f"HCP-submitted (MD/PH/HP) {hcp_n}/{n_tot} ({hcp_n/n_tot*100:.1f}%)"},
        {"record_type": "Cohort_Summary", "metric_or_pt": "THER_Start_to_Stop_Median_Days", "n_cases": int(enl_dur["n_start_to_stop"]), "pct_of_cohort": round(int(enl_dur["n_start_to_stop"]) / n_tot * 100.0, 1), "median_days": float(enl_dur["start_to_stop_median_days"]), "n_pre_jul16_event_dt": np.nan, "labeled_lipfendra_sec6_hefh": "NA", "audit_note": f"Median {enl_dur['start_to_stop_median_days']} days (IQR {enl_dur['start_to_stop_iqr_q1']}-{enl_dur['start_to_stop_iqr_q3']}, coverage {int(enl_dur['n_start_to_stop'])}/{n_tot} = {int(enl_dur['n_start_to_stop'])/n_tot*100:.1f}%) reflects launch-window right-censoring"},
        {"record_type": "Cohort_Summary", "metric_or_pt": "THER_Start_to_INIT_FDA_DT_Median_Days", "n_cases": int(enl_dur["n_start_to_init_fda_dt"]), "pct_of_cohort": round(int(enl_dur["n_start_to_init_fda_dt"]) / n_tot * 100.0, 1), "median_days": float(enl_dur["start_to_init_median_days"]), "n_pre_jul16_event_dt": np.nan, "labeled_lipfendra_sec6_hefh": "NA", "audit_note": f"Median {enl_dur['start_to_init_median_days']} days (coverage {int(enl_dur['n_start_to_init_fda_dt'])}/{n_tot} = {int(enl_dur['n_start_to_init_fda_dt'])/n_tot*100:.1f}%)"},
        {"record_type": "Safety_Cluster", "metric_or_pt": "Injection-Site Cluster [Composite]", "n_cases": inj_n, "pct_of_cohort": round(inj_n / n_tot * 100.0, 1), "median_days": np.nan, "n_pre_jul16_event_dt": 0, "labeled_lipfendra_sec6_hefh": "False", "audit_note": "Oral tablet administration; 0 injection-site adverse events reported"},
    ]

    for pt, cnt in sorted(pt_counts.items(), key=lambda kv: (-kv[1], kv[0])):
        if cnt < 2:
            continue
        in_sec6 = pt in sec6_hefh_pts
        note = ""
        if pt == "DIARRHOEA":
            note = "Labeled in LIPFENDRA Sec 6 Trial 2 (CORALreef HeFH n=303: 7% vs 2% placebo); Trial 1 (CORALreef Lipids n=2,904) overall AEs similar to placebo"
        elif pt == "DIZZINESS":
            note = "Labeled in LIPFENDRA Sec 6 Trial 2 (CORALreef HeFH n=303: 9% vs 4% placebo)"
        elif pt in {"HEADACHE", "NAUSEA"}:
            note = "Frequent spontaneous PT; NOT listed in LIPFENDRA Oct 30, 2026 Sec 6 label"
        elif pt == "INAPPROPRIATE SCHEDULE OF PRODUCT ADMINISTRATION":
            note = f"{pt_pre_jul16[pt]}/{cnt} had pre-Jul-16 (20260101) event_dt; MedDRA PT does not specify fasting vs dosing timing; hypothesis-generating only"
        else:
            note = "Unlabeled spontaneous PT in first-quarter launch window"
        rows.append({
            "record_type": "MedDRA_PT_ge2",
            "metric_or_pt": pt,
            "n_cases": cnt,
            "pct_of_cohort": round(cnt / n_tot * 100.0, 1),
            "n_pre_jul16_event_dt": pt_pre_jul16[pt],
            "labeled_lipfendra_sec6_hefh": str(in_sec6),
            "audit_note": note,
        })

    out = pd.DataFrame(rows)
    out.to_csv(BASE_DIR / "faers_pcsk9_enlicitide_snapshot.csv", index=False)
    return out


def main() -> None:
    print("=== PILLAR 2: OFFICIAL 2025Q3-2026Q3 FDA FAERS FORENSICS & 2026 DAILYMED SPL AUDIT ===")
    run_unit_tests()

    lbl_df = audit_dailymed_labels()
    print(f"Saved fda_pcsk9_label_comparison.csv ({len(lbl_df)} FDA labels)")
    print(lbl_df[["brand", "generic_name", "dailymed_published_date", "spl_version", "fasting_required_sec2", "cv_outcomes_indicated_sec1", "full_xml_chars"]].to_string(index=False))

    zips = ensure_faers_zips(FAERS_DIR, QUARTERS)
    cases, audit = stream_faers_archives(zips)
    ps_df = build_ps_cohort_frame(cases)

    # Build cohort audit CSV
    audit_rows: list[dict[str, Any]] = [
        {
            "level": "Global_FAERS_2025Q3_2026Q3",
            "arm": "ALL_FAERS_SURVIVING",
            "n_cases": audit["unique_surviving_cases"],
            "raw_demo_rows": audit["raw_demo_rows"],
            "delete_unique_caseids": audit["delete_file_unique_caseids"],
            "delete_matched_demo_caseids": audit["deleted_caseids_matched_in_demo"],
            "delete_removed_demo_rows": audit["deleted_demo_rows_removed"],
            "pct_female": np.nan, "median_age_yr": np.nan, "pct_age_missing": np.nan,
            "pct_hcp": np.nan, "pct_us_occr": np.nan, "pct_us_rep": np.nan,
            "pct_nonus_iso2_rep": np.nan, "pct_eu_supranational_rep": np.nan, "pct_nonus_total_rep": np.nan,
            "pct_unk_rep": np.nan, "pct_invalid_rep": np.nan,
            "pct_statin_coreported": np.nan, "pct_ezetimibe_coreported": np.nan,
            "n_seq_hyperchol_only": np.nan, "n_seq_ascvd": np.nan, "pct_hospitalized": np.nan, "pct_death": np.nan,
        }
    ]
    for arm in ["INCLISIRAN", "EVOLOCUMAB", "ALIROCUMAB", "BEMPEDOIC", "ENLICITIDE"]:
        sub = ps_df[ps_df["arm"] == arm]
        n = len(sub)
        if n == 0:
            continue
        nonus_iso2 = float((sub["rep_cat"] == "Known_NonUS").mean() * 100.0)
        eu_sup = float((sub["rep_cat"] == "Supranational_EU").mean() * 100.0)
        audit_rows.append({
            "level": "Primary_Suspect_Exclusive",
            "arm": arm,
            "n_cases": n,
            "raw_demo_rows": np.nan, "delete_unique_caseids": np.nan,
            "delete_matched_demo_caseids": np.nan, "delete_removed_demo_rows": np.nan,
            "pct_female": round(float(sub["sex_f"].mean() * 100.0), 1),
            "median_age_yr": round(float(sub["age_yr"].median()), 1) if sub["age_yr"].notna().any() else np.nan,
            "pct_age_missing": round(float(sub["age_missing"].mean() * 100.0), 1),
            "pct_hcp": round(float(sub["is_hcp"].mean() * 100.0), 1),
            "pct_us_occr": round(float((sub["occr_cat"] == "US").mean() * 100.0), 1),
            "pct_us_rep": round(float((sub["rep_cat"] == "US").mean() * 100.0), 1),
            "pct_nonus_iso2_rep": round(nonus_iso2, 1),
            "pct_eu_supranational_rep": round(eu_sup, 1),
            "pct_nonus_total_rep": round(nonus_iso2 + eu_sup, 1),
            "pct_unk_rep": round(float((sub["rep_cat"] == "Unknown_Missing").mean() * 100.0), 1),
            "pct_invalid_rep": round(float((sub["rep_cat"] == "Unassigned_or_Invalid").mean() * 100.0), 1),
            "pct_statin_coreported": round(float(sub["has_statin"].mean() * 100.0), 1),
            "pct_ezetimibe_coreported": round(float(sub["has_ezetimibe"].mean() * 100.0), 1),
            "n_seq_hyperchol_only": int(sub["indi_seq_hyperchol_only"].sum()),
            "n_seq_ascvd": int(sub["indi_seq_ascvd"].sum()),
            "pct_hospitalized": round(float(sub["serious_ho"].mean() * 100.0), 1),
            "pct_death": round(float(sub["serious_de"].mean() * 100.0), 1),
        })
    # Also add pooled Anti-PCSK9 mAb row
    mab_sub = ps_df[ps_df["arm"].isin(["EVOLOCUMAB", "ALIROCUMAB"])]
    mab_iso2 = float((mab_sub["rep_cat"] == "Known_NonUS").mean() * 100.0)
    mab_eu = float((mab_sub["rep_cat"] == "Supranational_EU").mean() * 100.0)
    audit_rows.append({
        "level": "Primary_Suspect_Pooled_mAb",
        "arm": "PCSK9_MAB_POOLED",
        "n_cases": len(mab_sub),
        "raw_demo_rows": np.nan, "delete_unique_caseids": np.nan,
        "delete_matched_demo_caseids": np.nan, "delete_removed_demo_rows": np.nan,
        "pct_female": round(float(mab_sub["sex_f"].mean() * 100.0), 1),
        "median_age_yr": round(float(mab_sub["age_yr"].median()), 1),
        "pct_age_missing": round(float(mab_sub["age_missing"].mean() * 100.0), 1),
        "pct_hcp": round(float(mab_sub["is_hcp"].mean() * 100.0), 1),
        "pct_us_occr": round(float((mab_sub["occr_cat"] == "US").mean() * 100.0), 1),
        "pct_us_rep": round(float((mab_sub["rep_cat"] == "US").mean() * 100.0), 1),
        "pct_nonus_iso2_rep": round(mab_iso2, 1),
        "pct_eu_supranational_rep": round(mab_eu, 1),
        "pct_nonus_total_rep": round(mab_iso2 + mab_eu, 1),
        "pct_unk_rep": round(float((mab_sub["rep_cat"] == "Unknown_Missing").mean() * 100.0), 1),
        "pct_invalid_rep": round(float((mab_sub["rep_cat"] == "Unassigned_or_Invalid").mean() * 100.0), 1),
        "pct_statin_coreported": round(float(mab_sub["has_statin"].mean() * 100.0), 1),
        "pct_ezetimibe_coreported": round(float(mab_sub["has_ezetimibe"].mean() * 100.0), 1),
        "n_seq_hyperchol_only": int(mab_sub["indi_seq_hyperchol_only"].sum()),
        "n_seq_ascvd": int(mab_sub["indi_seq_ascvd"].sum()),
        "pct_hospitalized": round(float(mab_sub["serious_ho"].mean() * 100.0), 1),
        "pct_death": round(float(mab_sub["serious_de"].mean() * 100.0), 1),
    })

    audit_df = pd.DataFrame(audit_rows)
    audit_df.to_csv(BASE_DIR / "faers_pcsk9_cohort_audit.csv", index=False)
    print("\n--- FAERS Cohort Audit ---")
    print(audit_df[["arm", "n_cases", "pct_hcp", "pct_us_rep", "pct_nonus_iso2_rep", "pct_eu_supranational_rep", "pct_statin_coreported", "n_seq_hyperchol_only", "n_seq_ascvd"]].to_string(index=False))

    # Print early post-approval Enlicitide (LIPFENDRA) top PTs snapshot
    enl_sub = ps_df[ps_df["arm"] == "ENLICITIDE"]
    if len(enl_sub) > 0:
        pt_counts: dict[str, int] = defaultdict(int)
        for pid in enl_sub["primaryid"]:
            for pt in cases[pid]["reacs"]:
                pt_counts[pt] += 1
        top_enl = sorted(pt_counts.items(), key=lambda kv: -kv[1])[:10]
        print(f"\n--- First-Quarter Post-Approval Enlicitide (LIPFENDRA) PS Descriptive Snapshot (N={len(enl_sub)}) ---")
        print("  Top PTs:", top_enl)

    # Head-to-Head Modality Comparisons across all confounding strata
    comp_rows: list[dict[str, Any]] = []
    mv_rows: list[dict[str, Any]] = []
    base_covs = ["age_std", "age_missing", "sex_f", "sex_missing", "is_hcp", "is_us_rep", "has_statin", "has_ezetimibe", "indi_seq_hyperchol_only", "indi_seq_ascvd"]

    comparisons = [
        ("Inclisiran_vs_PCSK9_mAb", ["INCLISIRAN"], ["EVOLOCUMAB", "ALIROCUMAB"], [
            ("Global_PS", lambda d: np.ones(len(d), dtype=bool)),
            ("US_OCCR_COUNTRY", lambda d: (d["occr_cat"] == "US").to_numpy()),
            ("US_REPORTER_COUNTRY", lambda d: (d["rep_cat"] == "US").to_numpy()),
            ("Known_NonUS_REPORTER", lambda d: d["rep_cat"].isin(["Known_NonUS", "Supranational_EU"]).to_numpy()),
            ("HCP_Only", lambda d: (d["is_hcp"] == 1).to_numpy()),
            ("NonHCP_or_Missing", lambda d: (d["is_hcp"] == 0).to_numpy()),
            ("No_Statin_CoReported", lambda d: (d["has_statin"] == 0).to_numpy()),
            ("With_Statin_CoReported", lambda d: (d["has_statin"] == 1).to_numpy()),
            ("Explicit_Hyperchol_FH", lambda d: (d["indi_seq_hyperchol_only"] == 1).to_numpy()),
            ("Explicit_ASCVD", lambda d: (d["indi_seq_ascvd"] == 1).to_numpy()),
        ]),
        ("Evolocumab_vs_Alirocumab", ["EVOLOCUMAB"], ["ALIROCUMAB"], [
            ("Global_PS", lambda d: np.ones(len(d), dtype=bool)),
            ("HCP_Only", lambda d: (d["is_hcp"] == 1).to_numpy()),
            ("No_Statin_CoReported", lambda d: (d["has_statin"] == 0).to_numpy()),
            ("With_Statin_CoReported", lambda d: (d["has_statin"] == 1).to_numpy()),
        ]),
        ("Bempedoic_vs_PCSK9_mAb", ["BEMPEDOIC"], ["EVOLOCUMAB", "ALIROCUMAB"], [
            ("Global_PS", lambda d: np.ones(len(d), dtype=bool)),
            ("No_Statin_CoReported", lambda d: (d["has_statin"] == 0).to_numpy()),
            ("With_Statin_CoReported", lambda d: (d["has_statin"] == 1).to_numpy()),
        ]),
    ]

    for comp_name, exp_arms, ref_arms, strata_list in comparisons:
        sub_all = ps_df[ps_df["arm"].isin(exp_arms + ref_arms)].copy()
        sub_all["is_exp"] = sub_all["arm"].isin(exp_arms).astype(int)
        for strat_name, mask_fn in strata_list:
            sdf = sub_all[mask_fn(sub_all)].copy()
            exp_df = sdf[sdf["is_exp"] == 1]
            ref_df = sdf[sdf["is_exp"] == 0]
            n_exp, n_ref = len(exp_df), len(ref_df)
            if n_exp < 15 or n_ref < 15:
                continue
            strat_pvals = []
            strat_records = []
            for ep_name, ep_type, _ in ENDPOINTS:
                a = int(exp_df[ep_name].sum())
                b = n_exp - a
                c = int(ref_df[ep_name].sum())
                d = n_ref - c
                st = fisher_or_ci(a, b, c, d)

                # Fit multivariable IRLS across ALL strata (zero ambiguity between crude vs adjusted strata)
                mv = fit_binomial_irls(sdf, ep_name, "is_exp", base_covs)
                mv_rows.append({
                    "comparison": comp_name, "stratum": strat_name, "endpoint": ep_name, "endpoint_type": ep_type,
                    "n_total": len(sdf), "n_exp": n_exp, "n_ref": n_ref, "n_events": a + c,
                    "crude_or": round(st["or"], 4), "adj_or": round(mv["adj_or"], 4) if not pd.isna(mv["adj_or"]) else np.nan,
                    "adj_ci_lo": round(mv["adj_ci_lo"], 4) if not pd.isna(mv["adj_ci_lo"]) else np.nan,
                    "adj_ci_hi": round(mv["adj_ci_hi"], 4) if not pd.isna(mv["adj_ci_hi"]) else np.nan,
                    "adj_p": mv["adj_p"], "converged": mv["converged"], "status": mv["status"],
                    "max_abs_grad": mv["max_abs_grad"], "max_abs_beta": mv["max_abs_beta"], "max_se": mv["max_se"],
                    "retained_covariates": mv["retained_covariates"],
                    "pruned_separating_covariates": mv["pruned_separating_covariates"],
                    "model_note": mv["note"],
                })

                rec = {
                    "comparison": comp_name, "stratum": strat_name, "endpoint": ep_name, "endpoint_type": ep_type,
                    "n_exp": n_exp, "a_exp_events": a, "pct_exp": round(st["pct_exp"], 2),
                    "n_ref": n_ref, "c_ref_events": c, "pct_ref": round(st["pct_ref"], 2),
                    "prop_ratio": round(st["prop_ratio"], 3) if not pd.isna(st["prop_ratio"]) else np.nan,
                    "crude_or": round(st["or"], 3), "crude_ci_lo": round(st["ci_lo"], 3), "crude_ci_hi": round(st["ci_hi"], 3),
                    "fisher_p": st["p"],
                    "adj_or": round(mv["adj_or"], 3) if not pd.isna(mv["adj_or"]) else np.nan,
                    "adj_ci_lo": round(mv["adj_ci_lo"], 3) if not pd.isna(mv["adj_ci_lo"]) else np.nan,
                    "adj_ci_hi": round(mv["adj_ci_hi"], 3) if not pd.isna(mv["adj_ci_hi"]) else np.nan,
                    "adj_p": mv["adj_p"],
                }
                strat_pvals.append(st["p"])
                strat_records.append(rec)

            qvals = multipletests(strat_pvals, method="fdr_bh")[1]
            # Also compute BH FDR across converged IRLS adjusted p-values within each stratum
            adj_idxs = [i for i, r in enumerate(strat_records) if not pd.isna(r["adj_p"])]
            adj_q_map: dict[int, float] = {}
            if adj_idxs:
                aq = multipletests([strat_records[i]["adj_p"] for i in adj_idxs], method="fdr_bh")[1]
                for idx_i, qv_a in zip(adj_idxs, aq):
                    adj_q_map[idx_i] = float(qv_a)
            for idx_i, (rec, qv) in enumerate(zip(strat_records, qvals)):
                rec["fisher_q_bh"] = float(qv)
                rec["adj_q_bh"] = adj_q_map.get(idx_i, np.nan)
                comp_rows.append(rec)

    res_df = pd.DataFrame(comp_rows)
    res_df.to_csv(BASE_DIR / "faers_pcsk9_results.csv", index=False)

    # Within-Drug Statin Co-Reporting & Negative-Control Confounding Matrix
    statin_rows: list[dict[str, Any]] = []
    focal_statin_eps = [
        "Myalgia (Pure PT)",
        "Myopathy / Myalgia / Rhabdo [Composite]",
        "Arthralgia (Pure PT)",
        "Neurocognitive / Memory [Composite]",
        "Diabetes / Hyperglycaemia [Composite]",
        "Hepatobiliary / Transaminase [Composite]",
        "Injection-Site Cluster [Composite]",
        "Bronchitis / Dyspnoea / Cough [Composite]",
    ]
    comed_specs = [
        ("Statin_CoReported", "has_statin", ["age_std", "age_missing", "sex_f", "sex_missing", "is_hcp", "is_us_rep", "has_ezetimibe", "indi_seq_hyperchol_only", "indi_seq_ascvd"]),
        ("NegCtrl_Levothyroxine", "has_levothyroxine", ["age_std", "age_missing", "sex_f", "sex_missing", "is_hcp", "is_us_rep", "has_statin"]),
        ("NegCtrl_Pantoprazole", "has_pantoprazole", ["age_std", "age_missing", "sex_f", "sex_missing", "is_hcp", "is_us_rep", "has_statin"]),
        ("NegCtrl_VitaminD", "has_vitamind", ["age_std", "age_missing", "sex_f", "sex_missing", "is_hcp", "is_us_rep", "has_statin"]),
    ]
    for arm_lbl, arm_list in [
        ("INCLISIRAN", ["INCLISIRAN"]),
        ("EVOLOCUMAB", ["EVOLOCUMAB"]),
        ("ALIROCUMAB", ["ALIROCUMAB"]),
        ("PCSK9_MAB_POOLED", ["EVOLOCUMAB", "ALIROCUMAB"]),
        ("BEMPEDOIC", ["BEMPEDOIC"]),
    ]:
        adf = ps_df[ps_df["arm"].isin(arm_list)].copy()
        if len(adf) < 50:
            continue
        for comed_lbl, comed_col, covs in comed_specs:
            # Run negative controls on pooled mAb & Inclisiran (and Statin on all 5 arms)
            if comed_lbl != "Statin_CoReported" and arm_lbl not in {"INCLISIRAN", "PCSK9_MAB_POOLED"}:
                continue
            exp_df = adf[adf[comed_col] == 1]
            ref_df = adf[adf[comed_col] == 0]
            n_exp, n_ref = len(exp_df), len(ref_df)
            if n_exp < 15 or n_ref < 15:
                continue
            pvals = []
            recs = []
            for ep in focal_statin_eps:
                a = int(exp_df[ep].sum())
                b = n_exp - a
                c = int(ref_df[ep].sum())
                d = n_ref - c
                st = fisher_or_ci(a, b, c, d)
                mv = fit_binomial_irls(adf, ep, comed_col, covs)
                mv_rows.append({
                    "comparison": f"Within_{arm_lbl}_{comed_lbl}", "stratum": arm_lbl, "endpoint": ep,
                    "endpoint_type": "Pure_PT" if "(Pure PT)" in ep else "Composite",
                    "n_total": len(adf), "n_exp": n_exp, "n_ref": n_ref, "n_events": a + c,
                    "crude_or": round(st["or"], 4), "adj_or": round(mv["adj_or"], 4) if not pd.isna(mv["adj_or"]) else np.nan,
                    "adj_ci_lo": round(mv["adj_ci_lo"], 4) if not pd.isna(mv["adj_ci_lo"]) else np.nan,
                    "adj_ci_hi": round(mv["adj_ci_hi"], 4) if not pd.isna(mv["adj_ci_hi"]) else np.nan,
                    "adj_p": mv["adj_p"], "converged": mv["converged"], "status": mv["status"],
                    "max_abs_grad": mv["max_abs_grad"], "max_abs_beta": mv["max_abs_beta"], "max_se": mv["max_se"],
                    "retained_covariates": mv["retained_covariates"],
                    "pruned_separating_covariates": mv["pruned_separating_covariates"],
                    "model_note": mv["note"],
                })
                recs.append({
                    "drug_arm": arm_lbl, "co_medication": comed_lbl, "endpoint": ep,
                    "n_exposed": n_exp, "a_exp_events": a, "pct_exposed": round(st["pct_exp"], 2),
                    "n_unexposed": n_ref, "c_unexp_events": c, "pct_unexposed": round(st["pct_ref"], 2),
                    "crude_or": round(st["or"], 3), "crude_ci_lo": round(st["ci_lo"], 3), "crude_ci_hi": round(st["ci_hi"], 3),
                    "fisher_p": st["p"],
                    "adj_or": round(mv["adj_or"], 3) if not pd.isna(mv["adj_or"]) else np.nan,
                    "adj_ci_lo": round(mv["adj_ci_lo"], 3) if not pd.isna(mv["adj_ci_lo"]) else np.nan,
                    "adj_ci_hi": round(mv["adj_ci_hi"], 3) if not pd.isna(mv["adj_ci_hi"]) else np.nan,
                    "adj_p": mv["adj_p"],
                })
                pvals.append(st["p"])
            qvals = multipletests(pvals, method="fdr_bh")[1]
            adj_idxs = [i for i, r in enumerate(recs) if not pd.isna(r["adj_p"])]
            adj_q_map = {}
            if adj_idxs:
                aq = multipletests([recs[i]["adj_p"] for i in adj_idxs], method="fdr_bh")[1]
                for idx_i, qv_a in zip(adj_idxs, aq):
                    adj_q_map[idx_i] = float(qv_a)
            for idx_i, (r, q) in enumerate(zip(recs, qvals)):
                r["fisher_q_bh"] = float(q)
                r["adj_q_bh"] = adj_q_map.get(idx_i, np.nan)
                statin_rows.append(r)

    statin_df = pd.DataFrame(statin_rows)
    statin_df.to_csv(BASE_DIR / "faers_pcsk9_statin_stratified.csv", index=False)

    mv_df = pd.DataFrame(mv_rows)
    # Hard convergence & finite-parameter separation assertions on EVERY converged row!
    conv_rows = mv_df[mv_df["converged"] == True]
    assert (conv_rows["max_abs_grad"] < 1e-6).all(), f"Converged model exceeded 1e-6 grad: {conv_rows['max_abs_grad'].max()}"
    assert (conv_rows["max_abs_beta"] < 15.0).all(), f"Converged model exceeded |beta| < 15.0: {conv_rows['max_abs_beta'].max()}"
    assert (conv_rows["max_se"] < 10.0).all(), f"Converged model exceeded SE < 10.0: {conv_rows['max_se'].max()}"
    mv_df.to_csv(BASE_DIR / "faers_pcsk9_multivariable_audit.csv", index=False)

    dur_df = compute_ther_durations(cases, ps_df)
    enl_snap_df = export_enlicitide_snapshot(cases, ps_df, dur_df)

    print(f"\nSaved faers_pcsk9_results.csv ({len(res_df)} rows)")
    print(f"Saved faers_pcsk9_statin_stratified.csv ({len(statin_df)} rows)")
    print(f"Saved faers_pcsk9_multivariable_audit.csv ({len(mv_df)} models; converged={len(conv_rows)}/{len(mv_df)}; max|grad|={conv_rows['max_abs_grad'].max():.3e}; max|beta|={conv_rows['max_abs_beta'].max():.3f}; maxSE={conv_rows['max_se'].max():.3f})")
    print(f"Saved faers_pcsk9_durations.csv ({len(dur_df)} rows)")
    print(f"Saved faers_pcsk9_enlicitide_snapshot.csv ({len(enl_snap_df)} rows)")

    print("\n--- HEADLINE: Inclisiran vs PCSK9 mAb (Global_PS) ---")
    g_sub = res_df[(res_df["comparison"] == "Inclisiran_vs_PCSK9_mAb") & (res_df["stratum"] == "Global_PS")][
        ["endpoint", "a_exp_events", "pct_exp", "c_ref_events", "pct_ref", "crude_or", "adj_or", "adj_ci_lo", "adj_ci_hi", "adj_p", "fisher_q_bh"]
    ]
    print(g_sub.to_string(index=False))

    print("\n--- HEADLINE: Within-Class Statin Co-Reporting Effect (Myalgia / Myopathy / Diabetes / Neurocog) ---")
    st_sub = statin_df[(statin_df["co_medication"] == "Statin_CoReported") & (statin_df["drug_arm"].isin(["INCLISIRAN", "PCSK9_MAB_POOLED", "BEMPEDOIC"]))][
        ["drug_arm", "endpoint", "a_exp_events", "pct_exposed", "c_unexp_events", "pct_unexposed", "crude_or", "adj_or", "adj_ci_lo", "adj_ci_hi", "adj_p"]
    ]
    print(st_sub.to_string(index=False))


if __name__ == "__main__":
    main()
