"""Pillar 1: PCSK9 Pathway Genetics, 2026 Multi-Modality Clinical Trials, Allele-Specific Human Variants,
and 6-Cohort Dual-Tissue (Human Liver RNA-Seq + Atherosclerotic Plaque) Transcriptomics Atlas.

Live-fetches and analyzes:
1. Open Targets Platform v4 GraphQL API for 10 cardiometabolic / PCSK9-CHRD genes
   (PCSK9, LDLR, MYLIP, APOB, HMGCR, NPC1L1, CAP1, SDC1, SORT1, LPA): genetic constraint (pLI/LOEUF),
   tractability, and disease association scores across hypercholesterolemia/FH, CAD, ischemic stroke, T2D, and MASH.
2. Live ClinicalTrials.gov API v2 synthesis of 14 pivotal PCSK9 trials across all 4 modalities
   (mAbs, GalNAc-siRNA, oral macrocyclic peptide enlicitide, oral CTD allosteric small molecule laroprovstat/AZD0780),
   strictly distinguishing ACTUAL vs ESTIMATED enrollment.
3. Allele-specific curation of 15 canonical human PCSK9 coding variants across Prodomain, Catalytic Domain,
   and CTD/CHRD verified live against UniProt Q8NBP7 / RefSeq NM_174936.4 / NP_777596.2, MyVariant.info (hg38),
   ClinVar, and gnomAD (with embedded positive/negative allele-specificity unit tests at multiallelic loci).
4. Six independent human clinical transcriptomics cohorts (total N = 814) directly from NCBI GEO FTP:
   - 4 Human Liver RNA-Seq cohorts (N = 646): GSE126848 (n=57), GSE162694 (n=143), GSE130970 (n=78), GSE213621 (n=368)
   - 2 Human Atherosclerotic Artery Plaque cohorts (N = 168): GSE100927 (n=104), GSE43292 (n=64, 32 paired patients)
   with exact per-cohort BH FDR and symmetric DerSimonian-Laird (DL) + Hartung-Knapp-Sidik-Jonkman (HKSJ, q* >= 1)
   random-effects meta-analyses (strictly keeping liver RNA-seq and arterial plaque arrays in separate tissue strata).

Tracked CSV outputs:
- pcsk9_genetics_trials_summary.csv
- pcsk9_human_variants.csv
- geo_pcsk9_cohort_audit.csv
- geo_pcsk9_expression_results.csv
"""

from __future__ import annotations

import gzip
import io
import json
import math
import re
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache"
GEO_DIR = CACHE_DIR / "geo"
VAR_DIR = CACHE_DIR / "variants"
GEO_DIR.mkdir(parents=True, exist_ok=True)
VAR_DIR.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "PCSK9OralAllostericAtlas/1.0 (academic)"})

# 14-gene PCSK9-LDLR-CHRD-Lipid-Plaque translational panel
# (Symbol, Ensembl_ID, Entrez_ID, Pathway)
# Biochemical partner roles strictly reflect primary structural/mechanistic literature:
# CAP1 = CHRD Partner (PMID 31419281); SDC1 = Prodomain HSPG Partner (PMID 28894089);
# SORT1 = Golgi Secretion Partner (PMID 24506872).
GENE_PANEL: list[tuple[str, str, int, str]] = [
    ("PCSK9", "ENSG00000169174", 255738, "PCSK9_Core"),
    ("LDLR", "ENSG00000130164", 3949, "PCSK9_Core"),
    ("LDLRAP1", "ENSG00000157978", 26119, "PCSK9_Core"),
    ("CAP1", "ENSG00000131236", 10487, "CHRD_Partner"),
    ("SDC1", "ENSG00000115884", 6382, "Prodomain_HSPG_Partner"),
    ("SORT1", "ENSG00000134243", 6272, "Golgi_Secretion_Partner"),
    ("SREBF2", "ENSG00000198911", 6721, "Sterol_Axis"),
    ("HMGCR", "ENSG00000113161", 3156, "Sterol_Axis"),
    ("ACLY", "ENSG00000131473", 47, "Sterol_Axis"),
    ("MYLIP", "ENSG00000007944", 29116, "LDLR_Degrader"),
    ("APOB", "ENSG00000084674", 338, "Atherogenic_Lipoprotein"),
    ("LPA", "ENSG00000198670", 4018, "Atherogenic_Lipoprotein"),
    ("NPC1L1", "ENSG00000015520", 29881, "Cholesterol_Transport"),
    ("CD68", "ENSG00000129226", 968, "Plaque_Macrophage_Ctrl"),
]


def download_cached(url: str, dest: Path, min_bytes: int = 1000) -> Path:
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    for attempt in range(4):
        try:
            r = SESSION.get(url, timeout=120)
            r.raise_for_status()
            if len(r.content) < min_bytes:
                raise RuntimeError(f"Unexpectedly small download ({len(r.content)} bytes) from {url}")
            dest.write_bytes(r.content)
            time.sleep(0.35)
            return dest
        except Exception:
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    return dest


# ---------------------------------------------------------------------------
# 1. Open Targets Platform v4 GraphQL + ClinicalTrials.gov v2
# ---------------------------------------------------------------------------
def fetch_opentargets_and_trials() -> pd.DataFrame:
    ot_url = "https://api.platform.opentargets.org/api/v4/graphql"
    query_meta = """
    query TargetSummary($ensemblId: String!) {
      target(ensemblId: $ensemblId) {
        id
        approvedSymbol
        approvedName
        geneticConstraint {
          constraintType
          exp
          obs
          oe
          oeUpper
          score
        }
        tractability {
          label
          modality
          value
        }
        drugAndClinicalCandidates {
          count
        }
      }
    }
    """
    query_assoc_page = """
    query TargetAssocPage($ensemblId: String!, $idx: Int!, $sz: Int!) {
      target(ensemblId: $ensemblId) {
        associatedDiseases(page: {index: $idx, size: $sz}) {
          count
          rows {
            score
            disease { id name }
            datatypeScores { id score }
          }
        }
      }
    }
    """
    targets = [
        ("PCSK9", "ENSG00000169174"),
        ("LDLR", "ENSG00000130164"),
        ("MYLIP", "ENSG00000007944"),
        ("APOB", "ENSG00000084674"),
        ("HMGCR", "ENSG00000113161"),
        ("NPC1L1", "ENSG00000015520"),
        ("CAP1", "ENSG00000131236"),
        ("SDC1", "ENSG00000115884"),
        ("SORT1", "ENSG00000134243"),
        ("LPA", "ENSG00000198670"),
    ]
    rows: list[dict[str, Any]] = []
    for sym, ens in targets:
        resp = SESSION.post(ot_url, json={"query": query_meta, "variables": {"ensemblId": ens}}, timeout=45)
        resp.raise_for_status()
        payload = resp.json()
        if "errors" in payload and not payload.get("data"):
            raise RuntimeError(f"Open Targets GraphQL error for {sym}: {payload['errors']}")
        t = payload["data"]["target"]
        gc = {x["constraintType"]: x for x in (t.get("geneticConstraint") or [])}
        lof = gc.get("lof", {})
        mis = gc.get("mis", {})
        tract = t.get("tractability") or []
        sm_clin = any(x["modality"] == "SM" and x["label"] in ("Approved Drug", "Advanced Clinical") and x["value"] for x in tract)
        sm_struct = any(x["modality"] == "SM" and x["label"] == "Structure with Ligand" and x["value"] for x in tract)
        ab_clin = any(x["modality"] == "AB" and x["label"] in ("Approved Drug", "Advanced Clinical") and x["value"] for x in tract)
        oc_app = any(x["modality"] == "OC" and x["label"] == "Approved Drug" and x["value"] for x in tract)

        # Full pagination across ALL associatedDiseases rows (no 250-row truncation!)
        assoc: list[dict[str, Any]] = []
        total_assoc = 0
        page_idx = 0
        while True:
            rp = SESSION.post(
                ot_url,
                json={"query": query_assoc_page, "variables": {"ensemblId": ens, "idx": page_idx, "sz": 500}},
                timeout=45,
            )
            rp.raise_for_status()
            pp = rp.json()
            if "errors" in pp and not pp.get("data"):
                raise RuntimeError(f"Open Targets pagination error for {sym} page {page_idx}: {pp['errors']}")
            ad = pp["data"]["target"]["associatedDiseases"]
            total_assoc = int(ad["count"])
            batch = ad["rows"] or []
            assoc.extend(batch)
            if len(assoc) >= total_assoc or not batch:
                break
            page_idx += 1
            time.sleep(0.08)
        assert len(assoc) == total_assoc, f"Incomplete Open Targets pagination for {sym}: {len(assoc)}/{total_assoc}"

        assoc_by_id = {r["disease"]["id"]: r for r in assoc}

        def find_exact_ids(exact_ids: tuple[str, ...]) -> tuple[float, float]:
            best_overall: float | None = None
            best_gen: float | None = None
            for did in exact_ids:
                r = assoc_by_id.get(did)
                if r is None:
                    continue
                sc = float(r["score"])
                if best_overall is None or sc > best_overall:
                    best_overall = sc
                    dts = {d["id"]: float(d["score"]) for d in r.get("datatypeScores", [])}
                    best_gen = dts.get("genetic_association", np.nan)
            if best_overall is None:
                return np.nan, np.nan
            return round(best_overall, 4), (round(best_gen, 4) if best_gen is not None and not pd.isna(best_gen) else np.nan)

        # Exact standardized MONDO/HP ontology IDs (returning NaN when absent, never false 0.0)
        fh_s, fh_g = find_exact_ids(("MONDO_0005439", "MONDO_0007750", "HP_0003124"))
        cad_s, cad_g = find_exact_ids(("MONDO_0005010",))
        isch_str_s, _ = find_exact_ids(("MONDO_1060198",))       # exact ischemic stroke
        str_dis_s, _ = find_exact_ids(("MONDO_0005098",))        # broader stroke disorder
        t2d_s, _ = find_exact_ids(("MONDO_0005148",))            # type 2 diabetes mellitus
        mash_s, _ = find_exact_ids(("MONDO_0007027",))           # metabolic dysfunction-associated steatohepatitis

        rows.append({
            "record_type": "OpenTargets_Target",
            "id": ens,
            "symbol_or_acronym": sym,
            "name_or_title": t["approvedName"],
            "modality_or_class": f"SM_clin={sm_clin}|SM_struct={sm_struct}|AB_clin={ab_clin}|OC_app={oc_app}",
            "phase_or_constraint": f"pLI={lof.get('score')}; LOEUF={lof.get('oeUpper')}; misZ={mis.get('score')}",
            "status_or_drug_count": f"clinical_candidates={t['drugAndClinicalCandidates']['count']}; assoc_diseases={total_assoc}",
            "enrollment_or_fh_score": fh_s,
            "enrollment_type_or_fh_gen": fh_g,
            "cad_score": cad_s,
            "cad_gen_score": cad_g,
            "ischemic_stroke_score": isch_str_s,
            "stroke_disorder_score": str_dis_s,
            "t2d_score": t2d_s,
            "mash_score": mash_s,
            "primary_completion_or_pli": round(float(lof["score"]), 4) if lof.get("score") is not None else np.nan,
            "loeuf": round(float(lof["oeUpper"]), 4) if lof.get("oeUpper") is not None else np.nan,
            "sponsor_or_source": "Open Targets Platform v4 GraphQL (full pagination; exact MONDO/HP IDs)",
        })
        time.sleep(0.12)

    # Pivotal PCSK9 ClinicalTrials.gov v2 studies across all 4 modalities
    trials = [
        ("NCT01764633", "FOURIER", "Anti-PCSK9 mAb (Evolocumab)", "Secondary ASCVD CVOT"),
        ("NCT03872401", "VESALIUS-CV", "Anti-PCSK9 mAb (Evolocumab)", "High-Risk Atherosclerosis or Diabetes Without Prior MI/Stroke CVOT (2026)"),
        ("NCT01663402", "ODYSSEY OUTCOMES", "Anti-PCSK9 mAb (Alirocumab)", "Post-ACS Secondary CVOT"),
        ("NCT03399370", "ORION-10", "GalNAc-siRNA (Inclisiran)", "ASCVD Lipid-Lowering Phase 3"),
        ("NCT03705234", "ORION-4", "GalNAc-siRNA (Inclisiran)", "ASCVD CVOT (Active)"),
        ("NCT05030428", "VICTORION-2P", "GalNAc-siRNA (Inclisiran)", "ASCVD CVOT (Active)"),
        ("NCT05952856", "CORALreef Lipids", "Oral Macrocyclic Peptide (Enlicitide / LIPFENDRA)", "Phase 3 Lipids (FDA Approved Jul 2026)"),
        ("NCT05952869", "CORALreef HeFH", "Oral Macrocyclic Peptide (Enlicitide / LIPFENDRA)", "Phase 3 HeFH"),
        ("NCT06450366", "CORALreef AddOn", "Oral Macrocyclic Peptide (Enlicitide / LIPFENDRA)", "Phase 3 Comparator Add-On"),
        ("NCT06008756", "CORALreef Outcomes", "Oral Macrocyclic Peptide (Enlicitide / LIPFENDRA)", "Phase 3 CVOT (Active)"),
        ("NCT05384262", "AZD0780 Phase 1", "Oral Small-Molecule CTD Allosteric (Laroprovstat / AZD0780)", "Phase 1 SAD/MAD + Rosuvastatin (2026)"),
        ("NCT06592482", "AZD0780 Renal PK", "Oral Small-Molecule CTD Allosteric (Laroprovstat / AZD0780)", "Phase 1 Severe CKD / ESRD PK (Dec 2026)"),
        ("NCT06173570", "PURSUIT", "Oral Small-Molecule CTD Allosteric (Laroprovstat / AZD0780)", "Phase 2b Dose-Finding on Statins"),
        ("NCT07000357", "AZURE-Outcomes", "Oral Small-Molecule CTD Allosteric (Laroprovstat / AZD0780)", "Phase 3 ASCVD CVOT (Recruiting)"),
    ]
    for nct, acr, mod_class, note in trials:
        r = SESSION.get(f"https://clinicaltrials.gov/api/v2/studies/{nct}", timeout=30)
        r.raise_for_status()
        ps = r.json()["protocolSection"]
        idm = ps.get("identificationModule", {})
        stm = ps.get("statusModule", {})
        dm = ps.get("designModule", {})
        enr = dm.get("enrollmentInfo", {})
        spon = ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name", "")
        phases = "/".join(dm.get("phases", [])) or "NA"
        pcd = (stm.get("primaryCompletionDateStruct") or {}).get("date", "")
        rows.append({
            "record_type": "ClinicalTrial",
            "id": nct,
            "symbol_or_acronym": acr,
            "name_or_title": idm.get("briefTitle", ""),
            "modality_or_class": f"{mod_class} | {note}",
            "phase_or_constraint": phases,
            "status_or_drug_count": stm.get("overallStatus", ""),
            "enrollment_or_fh_score": enr.get("count", np.nan),
            "enrollment_type_or_fh_gen": enr.get("type", ""),
            "cad_score": np.nan,
            "cad_gen_score": np.nan,
            "ischemic_stroke_score": np.nan,
            "stroke_disorder_score": np.nan,
            "t2d_score": np.nan,
            "mash_score": np.nan,
            "primary_completion_or_pli": pcd,
            "loeuf": np.nan,
            "sponsor_or_source": spon,
        })
        time.sleep(0.15)

    df = pd.DataFrame(rows)
    df.to_csv(BASE_DIR / "pcsk9_genetics_trials_summary.csv", index=False)
    return df


# ---------------------------------------------------------------------------
# 2. Allele-Specific Human PCSK9 Variant Curation (UniProt Q8NBP7 + MyVariant hg38 + ClinVar)
# ---------------------------------------------------------------------------
def _extract_clinvar_sig(rcv_obj: Any) -> str:
    if not rcv_obj:
        return "Not reported"
    items = rcv_obj if isinstance(rcv_obj, list) else [rcv_obj]
    sigs = []
    for it in items:
        s = it.get("clinical_significance")
        if s and s not in sigs:
            sigs.append(str(s))
    return "; ".join(sigs[:3]) if sigs else "Not reported"


def _extract_first_str(val: Any) -> str:
    if isinstance(val, list):
        return str(val[0]) if val else ""
    return str(val) if val is not None else ""


def _extract_coding_hgvs(val: Any, refseq_tx: str = "NM_174936.4") -> str:
    if not val:
        return ""
    items = val if isinstance(val, list) else [val]
    for it in items:
        if str(it).startswith(refseq_tx):
            return str(it)
    for it in items:
        if refseq_tx in str(it):
            return str(it)
    return str(items[0])


def verify_allele_match(hit: dict[str, Any], expected_hg38: str, expected_np_hgvs: str) -> bool:
    """Strict allele-specific verification requiring exact hg38 genomic coordinate+allele AND NP_777596.2 protein match."""
    if hit.get("_id") != expected_hg38:
        return False
    cv = hit.get("clinvar") or {}
    prots = (cv.get("hgvs") or {}).get("protein") or []
    if isinstance(prots, str):
        prots = [prots]
    if any(expected_np_hgvs in str(p) for p in prots):
        return True
    return False


def fetch_pcsk9_human_variants() -> pd.DataFrame:
    # Fetch canonical UniProt Q8NBP7 sequence live to assert canonical REF residues
    up_cache = VAR_DIR / "uniprot_Q8NBP7.json"
    if up_cache.exists():
        up = json.loads(up_cache.read_text(encoding="utf-8"))
    else:
        r = SESSION.get("https://rest.uniprot.org/uniprotkb/Q8NBP7.json", timeout=30)
        r.raise_for_status()
        up = r.json()
        up_cache.write_text(json.dumps(up), encoding="utf-8")
    seq = up["sequence"]["value"]
    assert len(seq) == 692, f"Expected 692-aa canonical human PCSK9, got {len(seq)}"

    # Curated 15 iconic human PCSK9 coding variants spanning Prodomain, Catalytic Domain, and CTD/CHRD.
    # Strictly oriented against canonical GRCh38 / RefSeq NM_174936.4 / NP_777596.2 (UniProt Q8NBP7).
    # Note: At pos 474 (V474I, rs562556) and pos 670 (G670E, rs505151), GRCh38 encodes the minor alleles (Val474, Gly670),
    # whereas older literature named them I474V and E670G; we explicitly record both canonical and legacy labels!
    spec = [
        ("R46L", "R46L", 46, "R", "L", "NP_777596.2:p.Arg46Leu", "chr1:g.55039974G>T", "rs11591147", "Prodomain", "LOF_Protective", "Classic European-ancestry LOF (~15% lower LDL-C, ~47% lower CHD risk; Cohen et al. NEJM 2006)"),
        ("L108R", "L108R", 108, "L", "R", "NP_777596.2:p.Leu108Arg", "chr1:g.55043958T>G", "rs1057519691", "Prodomain", "GOF_FH", "Pathogenic FH GOF enhancing LDLR affinity via prodomain-catalytic interface"),
        ("S127R", "S127R", 127, "S", "R", "NP_777596.2:p.Ser127Arg", "chr1:g.55044016T>A", "rs28942111", "Prodomain", "GOF_FH", "Index FH GOF mutation (Abifadel et al. Nat Genet 2003); impairs autocatalytic cleavage & elevates LDL-C"),
        ("F216L", "F216L", 216, "F", "L", "NP_777596.2:p.Phe216Leu", "chr1:g.55052400T>C", "rs28942112", "Catalytic", "GOF_FH", "Index FH GOF (Abifadel et al. 2003); blocks furin cleavage at Arg218, stabilizing active PCSK9"),
        ("R218S", "R218S", 218, "R", "S", "NP_777596.2:p.Arg218Ser", "chr1:g.55052408A>T", "rs970575319", "Catalytic", "GOF_FH", "Direct furin P1 cleavage-site mutation preventing PCSK9 proteolytic inactivation"),
        ("R237W", "R237W", 237, "R", "W", "NP_777596.2:p.Arg237Trp", "chr1:g.55052701C>T", "rs148195424", "Catalytic", "LOF_Hypocholesterolemia", "Rare catalytic-domain LOF variant lowering plasma LDL-C"),
        ("N354I", "N354I", 354, "N", "I", "NP_777596.2:p.Asn354Ile", "chr1:g.55057395A>T", "rs1553137543", "Catalytic", "GOF_FH", "Rare catalytic-domain FH GOF variant near LDLR EGF-A binding surface"),
        ("D374Y", "D374Y", 374, "D", "Y", "NP_777596.2:p.Asp374Tyr", "chr1:g.55057454G>T", "rs137852912", "Catalytic", "GOF_FH_Severe", "Most potent human PCSK9 GOF (~10-fold increased LDLR EGF-A affinity); direct EGF-A interface residue"),
        ("A443T", "A443T", 443, "A", "T", "NP_777596.2:p.Ala443Thr", "chr1:g.55058182G>A", "rs28362263", "Catalytic_Hinge", "LOF_Protective", "African-ancestry-enriched O-glycosylation/furin-sensitizing LOF variant at catalytic-CTD linker"),
        ("S462P", "S462P", 462, "S", "P", "NP_777596.2:p.Ser462Pro", "chr1:g.55058528T>C", "rs746115963", "CHRD_M1", "LOF_ER_Retention", "CHRD M1 misfolding/ER-retention LOF variant abolishing PCSK9 secretion"),
        ("V474I", "I474V", 474, "V", "I", "NP_777596.2:p.Val474Ile", "chr1:g.55058564G>A", "rs562556", "CHRD_M1", "Common_Polymorphism", "GRCh38 encodes minor Val474 (legacy I474V); common CHRD M1 polymorphism (gnomAD ALT Ile ~85.7%)"),
        ("H553R", "H553R", 553, "H", "R", "NP_777596.2:p.His553Arg", "chr1:g.55059640A>G", "rs28362270", "CHRD_M2", "GOF_Modifier", "CHRD M2 positively charged substitution linked to higher LDL-C in African ancestry; near AZD0780 M2 wall"),
        ("Q554E", "Q554E", 554, "Q", "E", "NP_777596.2:p.Gln554Glu", "chr1:g.55059642C>G", "rs149311926", "CHRD_M2", "LOF_Modifier", "CHRD M2 acidic substitution linked to lower LDL-C; directly adjacent to H553 and AZD0780 M2 loop"),
        ("G670E", "E670G", 670, "G", "E", "NP_777596.2:p.Gly670Glu", "chr1:g.55063514G>A", "rs505151", "CHRD_M3", "Common_Polymorphism", "GRCh38 encodes minor Gly670 (legacy E670G); common CHRD M3 polymorphism (gnomAD ALT Glu ~94.8%)"),
        ("C679X", "C679X", 679, "C", "*", "NP_777596.2:p.Cys679Ter", "chr1:g.55063542C>A", "rs28362286", "CHRD_M3", "LOF_Protective", "Classic African-ancestry nonsense LOF (~28% lower LDL-C, ~88% lower CHD risk; Cohen et al. NEJM 2006)"),
    ]

    # Unit test multiallelic allele-specificity rejection on live rs137852912 (D374Y vs D374H/D374N) and rs28362286 (C679X vs C679=)
    multi_cache = VAR_DIR / "myvariant_multiallelic_test.json"
    if multi_cache.exists():
        multi_hits = json.loads(multi_cache.read_text(encoding="utf-8"))
    else:
        r_m = SESSION.get(
            "https://myvariant.info/v1/query",
            params={"q": "dbsnp.rsid:rs137852912 OR dbsnp.rsid:rs28362286", "assembly": "hg38",
                    "fields": "dbsnp.rsid,clinvar.variant_id,clinvar.hgvs"},
            timeout=30,
        )
        r_m.raise_for_status()
        multi_hits = r_m.json().get("hits", [])
        multi_cache.write_text(json.dumps(multi_hits), encoding="utf-8")
    hit_by_id = {h["_id"]: h for h in multi_hits}
    assert verify_allele_match(hit_by_id["chr1:g.55057454G>T"], "chr1:g.55057454G>T", "NP_777596.2:p.Asp374Tyr"), "Positive test D374Y failed"
    assert not verify_allele_match(hit_by_id["chr1:g.55057454G>C"], "chr1:g.55057454G>T", "NP_777596.2:p.Asp374Tyr"), "Negative test D374H wrongly matched D374Y"
    assert verify_allele_match(hit_by_id["chr1:g.55063542C>A"], "chr1:g.55063542C>A", "NP_777596.2:p.Cys679Ter"), "Positive test C679X failed"
    assert not verify_allele_match(hit_by_id["chr1:g.55063542C>T"], "chr1:g.55063542C>A", "NP_777596.2:p.Cys679Ter"), "Negative test C679= wrongly matched C679X"
    print("[PASS] Embedded multiallelic allele-specificity unit tests (rs137852912 D374Y vs D374H; rs28362286 C679X vs C679=)")

    rows: list[dict[str, Any]] = []
    for canon_short, legacy_name, pos, ref_aa, alt_aa, np_hgvs, hg38_id, expected_rsid, domain, effect_cls, note in spec:
        assert seq[pos - 1] == ref_aa, f"Canonical Q8NBP7 mismatch at {pos}: expected {ref_aa}, got {seq[pos - 1]}"
        vcache = VAR_DIR / f"mv_{canon_short}.json"
        if vcache.exists():
            hit = json.loads(vcache.read_text(encoding="utf-8"))
        else:
            r = SESSION.get(
                f"https://myvariant.info/v1/variant/{hg38_id}",
                params={
                    "assembly": "hg38",
                    "fields": "dbsnp.rsid,clinvar.variant_id,clinvar.rcv.clinical_significance,clinvar.hgvs.coding,clinvar.hgvs.protein,gnomad_exome.af.af,gnomad_genome.af.af,cadd.phred,dbnsfp.revel.score",
                },
                timeout=30,
            )
            r.raise_for_status()
            hit = r.json()
            vcache.write_text(json.dumps(hit), encoding="utf-8")
            time.sleep(0.12)

        assert verify_allele_match(hit, hg38_id, np_hgvs), f"Allele-specific verification failed for {canon_short} ({hg38_id})"
        rsid_live = (hit.get("dbsnp") or {}).get("rsid") or expected_rsid
        cv = hit.get("clinvar") or {}
        cv_id = f"VCV{int(cv['variant_id']):09d}" if cv.get("variant_id") is not None else "NA"
        cv_sig = _extract_clinvar_sig(cv.get("rcv"))
        coding_hgvs = _extract_coding_hgvs((cv.get("hgvs") or {}).get("coding"), "NM_174936.4")
        assert coding_hgvs.startswith("NM_174936.4"), f"Expected NM_174936.4 coding HGVS for {canon_short}, got {coding_hgvs}"
        gn_ex = ((hit.get("gnomad_exome") or {}).get("af") or {}).get("af")
        gn_ge = ((hit.get("gnomad_genome") or {}).get("af") or {}).get("af")
        revel_raw = ((hit.get("dbnsfp") or {}).get("revel") or {}).get("score")
        if isinstance(revel_raw, list):
            revel_vals = [float(x) for x in revel_raw if x is not None]
            revel = max(revel_vals) if revel_vals else np.nan
        else:
            revel = float(revel_raw) if revel_raw is not None else np.nan
        cadd = (hit.get("cadd") or {}).get("phred")

        rows.append({
            "gene": "PCSK9",
            "refseq_transcript": "NM_174936.4",
            "refseq_protein": "NP_777596.2",
            "uniprot_id": "Q8NBP7",
            "canonical_variant": canon_short,
            "legacy_literature_name": legacy_name,
            "grch38_minor_ref_note": canon_short != legacy_name,
            "residue_number": pos,
            "canonical_ref_aa": ref_aa,
            "alt_aa": alt_aa,
            "hgvs_p": np_hgvs,
            "coding_hgvs": coding_hgvs,
            "hg38_hgvs": hg38_id,
            "rsid": rsid_live,
            "domain": domain,
            "functional_class": effect_cls,
            "allele_specific_verified": True,
            "clinvar_variation_id": cv_id,
            "clinvar_significance": cv_sig,
            "gnomad_exome_af": round(float(gn_ex), 7) if gn_ex is not None else np.nan,
            "gnomad_genome_af": round(float(gn_ge), 7) if gn_ge is not None else np.nan,
            "revel_score": round(float(revel), 3) if not pd.isna(revel) else np.nan,
            "cadd_phred": round(float(cadd), 2) if cadd is not None else np.nan,
            "clinical_functional_note": note,
        })

    df = pd.DataFrame(rows)
    df.to_csv(BASE_DIR / "pcsk9_human_variants.csv", index=False)
    return df


# ---------------------------------------------------------------------------
# 3. Six-Cohort Dual-Tissue Transcriptomics (4 Liver RNA-Seq + 2 Plaque Arrays)
# ---------------------------------------------------------------------------
def parse_series_matrix_meta(path: Path) -> pd.DataFrame:
    rows: list[tuple[str, list[str]]] = []
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_"):
                toks = [t.strip().strip('"') for t in line.rstrip("\n").split("\t")]
                rows.append((toks[0], toks[1:]))
            if line.startswith("!series_matrix_table_begin"):
                break
    n = len(rows[0][1])
    recs: list[dict[str, str]] = [{} for _ in range(n)]
    for k, vals in rows:
        for i, v in enumerate(vals):
            if k == "!Sample_characteristics_ch1" and ":" in v:
                ck, cv = v.split(":", 1)
                ck_l = ck.strip().lower()
                # Preserve multiple characteristics if key repeats
                if ck_l in recs[i]:
                    recs[i][f"{ck_l}_2"] = cv.strip()
                else:
                    recs[i][ck_l] = cv.strip()
            else:
                recs[i][k] = v
    return pd.DataFrame(recs)


def parse_series_matrix_expr(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt", errors="replace") as f:
        lines = []
        in_tbl = False
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tbl:
                lines.append(line)
    df = pd.read_csv(io.StringIO("".join(lines)), sep="\t", index_col=0, low_memory=False)
    df.index = df.index.astype(str).str.strip().str.strip('"')
    df.columns = [str(c).strip().strip('"') for c in df.columns]
    return df


def welch_log2fc(x_case: np.ndarray, x_ctrl: np.ndarray) -> tuple[float, float, float]:
    m1, m0 = float(np.mean(x_case)), float(np.mean(x_ctrl))
    v1, v0 = float(np.var(x_case, ddof=1)), float(np.var(x_ctrl, ddof=1))
    n1, n0 = len(x_case), len(x_ctrl)
    diff = m1 - m0
    se = math.sqrt(v1 / n1 + v0 / n0)
    if se == 0.0:
        return diff, 0.0, 1.0
    t_stat = diff / se
    num = (v1 / n1 + v0 / n0) ** 2
    den = ((v1 / n1) ** 2) / (n1 - 1) + ((v0 / n0) ** 2) / (n0 - 1)
    df = num / den if den > 0 else (n1 + n0 - 2)
    p = float(2.0 * stats.t.sf(abs(t_stat), df))
    return diff, se, p


def paired_log2fc(x_case: np.ndarray, x_ctrl: np.ndarray) -> tuple[float, float, float]:
    d = x_case - x_ctrl
    n = len(d)
    mean_d = float(np.mean(d))
    sd_d = float(np.std(d, ddof=1))
    se = sd_d / math.sqrt(n)
    if se == 0.0:
        return mean_d, 0.0, 1.0
    t_stat = mean_d / se
    p = float(2.0 * stats.t.sf(abs(t_stat), n - 1))
    return mean_d, se, p


def dl_hksj_meta(effects: list[float], ses: list[float]) -> dict[str, float]:
    """DerSimonian-Laird + Hartung-Knapp-Sidik-Jonkman (HKSJ) random-effects meta-analysis (q* >= 1 floor)."""
    k = len(effects)
    y = np.asarray(effects, dtype=float)
    se = np.asarray(ses, dtype=float)
    vi = se ** 2
    if np.any(vi <= 1e-12) or k < 2:
        mean_y = float(np.mean(y)) if k > 0 else np.nan
        return {
            "k": k, "meta_log2fc": mean_y, "dl_se": np.nan, "dl_ci_lo": np.nan, "dl_ci_hi": np.nan,
            "dl_p": np.nan, "hksj_se": np.nan, "hksj_ci_lo": np.nan, "hksj_ci_hi": np.nan,
            "hksj_p": np.nan, "tau2": np.nan, "I2_pct": np.nan,
        }
    w_fe = 1.0 / vi
    theta_fe = float(np.sum(w_fe * y) / np.sum(w_fe))
    Q = float(np.sum(w_fe * (y - theta_fe) ** 2))
    df = k - 1
    C = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    I2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 else 0.0

    w_re = 1.0 / (vi + tau2)
    theta_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_dl = math.sqrt(1.0 / float(np.sum(w_re)))
    p_dl = float(2.0 * stats.norm.sf(abs(theta_re / se_dl)))
    dl_lo = theta_re - 1.95996398454 * se_dl
    dl_hi = theta_re + 1.95996398454 * se_dl

    q_hksj = float(np.sum(w_re * (y - theta_re) ** 2) / df)
    q_hksj_adj = max(1.0, q_hksj)
    se_hksj = math.sqrt(q_hksj_adj / float(np.sum(w_re)))
    t_crit = float(stats.t.ppf(0.975, df))
    hksj_lo = theta_re - t_crit * se_hksj
    hksj_hi = theta_re + t_crit * se_hksj
    p_hksj = float(2.0 * stats.t.sf(abs(theta_re / se_hksj), df))

    return {
        "k": k, "meta_log2fc": theta_re, "dl_se": se_dl, "dl_ci_lo": dl_lo, "dl_ci_hi": dl_hi,
        "dl_p": p_dl, "hksj_se": se_hksj, "hksj_ci_lo": hksj_lo, "hksj_ci_hi": hksj_hi,
        "hksj_p": p_hksj, "tau2": tau2, "I2_pct": I2,
    }


def load_six_geo_cohorts() -> tuple[dict[str, dict[str, Any]], pd.DataFrame]:
    urls = {
        "GSE126848_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126848/matrix/GSE126848_series_matrix.txt.gz",
        "GSE126848_Gene_counts_raw.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126848/suppl/GSE126848_Gene_counts_raw.txt.gz",
        "GSE162694_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162694/matrix/GSE162694_series_matrix.txt.gz",
        "GSE162694_raw_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/GSE162694/suppl/GSE162694_raw_counts.csv.gz",
        "GSE130970_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130970/matrix/GSE130970_series_matrix.txt.gz",
        "GSE130970_tpm.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130970/suppl/GSE130970_all_sample_salmon_tximport_TPM_entrez_gene_ID.csv.gz",
        "GSE213621_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213621/matrix/GSE213621_series_matrix.txt.gz",
        "GSE213621_FPKMs_allsamples.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213621/suppl/GSE213621_FPKMs_allsamples.txt.gz",
        "GSE100927_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE100nnn/GSE100927/matrix/GSE100927_series_matrix.txt.gz",
        "GSE43292_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43292/matrix/GSE43292_series_matrix.txt.gz",
        "GPL6244.annot.gz": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz",
        "GPL17077_table.txt": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17077&targ=self&form=text&view=data",
    }
    for fname, url in urls.items():
        download_cached(url, GEO_DIR / fname)

    cohorts: dict[str, dict[str, Any]] = {}

    # --- LIVER 1: GSE126848 (Denmark, n=57, Ensembl raw counts -> CPM) ---
    m12 = parse_series_matrix_meta(GEO_DIR / "GSE126848_series_matrix.txt.gz")
    m12["sample_col"] = m12["!Sample_description"].astype(str).str.strip().str.zfill(4)
    df12_raw = pd.read_csv(GEO_DIR / "GSE126848_Gene_counts_raw.txt.gz", sep="\t", index_col=0)
    df12_raw.columns = [str(c).strip().zfill(4) for c in df12_raw.columns]
    m12 = m12[m12["sample_col"].isin(df12_raw.columns)].copy()
    assert len(m12) == 57
    cpm12 = df12_raw[m12["sample_col"].tolist()].div(df12_raw[m12["sample_col"].tolist()].sum(axis=0), axis=1) * 1e6
    expr12 = {sym: cpm12.loc[ens].to_numpy(dtype=float) for sym, ens, _, _ in GENE_PANEL if ens in cpm12.index}
    cohorts["GSE126848"] = {
        "tissue": "Liver_RNAseq", "institution": "Gubra / Gentofte Hospital (Denmark)", "pmid": "30653341",
        "unit": "CPM (raw counts)", "is_log2": False, "paired": False, "meta": m12,
        "sample_ids": set(m12["!Sample_geo_accession"]),
        "expr": expr12,
        "case_mask": (m12["disease"] == "NASH").to_numpy(),
        "ctrl_mask": (m12["disease"] == "healthy").to_numpy(),
        "f34_mask": None, "f01_mask": None,
        "contrast_def": "Biopsy-confirmed MASH/NASH (n=16) vs healthy normal-weight liver (n=14) [30/57 samples]",
    }

    # --- LIVER 2: GSE162694 (MGH/Harvard, n=143, Ensembl raw counts -> CPM) ---
    m16 = parse_series_matrix_meta(GEO_DIR / "GSE162694_series_matrix.txt.gz")
    m16["sample_col"] = m16["!Sample_title"].astype(str).apply(lambda s: s.split()[-1].strip())
    df16_raw = pd.read_csv(GEO_DIR / "GSE162694_raw_counts.csv.gz", index_col=0)
    df16_raw.columns = [str(c).strip() for c in df16_raw.columns]
    m16 = m16[m16["sample_col"].isin(df16_raw.columns)].copy()
    cpm16 = df16_raw[m16["sample_col"].tolist()].div(df16_raw[m16["sample_col"].tolist()].sum(axis=0), axis=1) * 1e6
    expr16 = {sym: cpm16.loc[ens].to_numpy(dtype=float) for sym, ens, _, _ in GENE_PANEL if ens in cpm16.index}
    f16 = m16["fibrosis stage"].astype(str).str.strip()
    cohorts["GSE162694"] = {
        "tissue": "Liver_RNAseq", "institution": "Massachusetts General Hospital / Harvard (USA)", "pmid": "34508113",
        "unit": "CPM (raw counts)", "is_log2": False, "paired": False, "meta": m16,
        "sample_ids": set(m16["!Sample_geo_accession"]),
        "expr": expr16,
        "case_mask": f16.isin(["2", "3", "4"]).to_numpy(),
        "ctrl_mask": (f16 == "normal liver histology").to_numpy(),
        "f34_mask": f16.isin(["3", "4"]).to_numpy(),
        "f01_mask": f16.isin(["0", "1"]).to_numpy(),
        "contrast_def": "Fibrotic MASLD/MASH F2-F4 (n=47) vs normal liver histology (n=31) [78/143 samples]",
    }

    # --- LIVER 3: GSE130970 (VCU/HemoShear, n=78, Salmon TPM by Entrez ID) ---
    m13 = parse_series_matrix_meta(GEO_DIR / "GSE130970_series_matrix.txt.gz")
    m13["sample_col"] = m13["!Sample_title"].astype(str).str.strip()
    df13_tpm = pd.read_csv(GEO_DIR / "GSE130970_tpm.csv.gz", index_col=0)
    df13_tpm.columns = [str(c).strip() for c in df13_tpm.columns]
    m13 = m13[m13["sample_col"].isin(df13_tpm.columns)].copy()
    tpm13 = df13_tpm[m13["sample_col"].tolist()]
    expr13 = {sym: tpm13.loc[ent].to_numpy(dtype=float) for sym, _, ent, _ in GENE_PANEL if ent in tpm13.index}
    f13 = m13["fibrosis stage"].astype(str).str.strip()
    steat13 = pd.to_numeric(m13["steatosis grade"], errors="coerce")
    ctrl13 = ((steat13 == 0) & (f13 == "0")).to_numpy()
    cohorts["GSE130970"] = {
        "tissue": "Liver_RNAseq", "institution": "Virginia Commonwealth Univ. / HemoShear (USA)", "pmid": "31467298",
        "unit": "TPM (Salmon tximport)", "is_log2": False, "paired": False, "meta": m13,
        "sample_ids": set(m13["!Sample_geo_accession"]),
        "expr": expr13,
        "case_mask": f13.isin(["2", "3", "4"]).to_numpy(),
        "ctrl_mask": ctrl13,
        "f34_mask": f13.isin(["3", "4"]).to_numpy(),
        "f01_mask": (f13.isin(["0", "1"]) & (~ctrl13)).to_numpy(),
        "contrast_def": f"Fibrosis-stage F2-F4 NAFLD (n={int(f13.isin(['2','3','4']).sum())}; 3/25 ballooning=0, 1/25 steatosis=0) vs steatosis=0/F0 (n={int(ctrl13.sum())}) [32/78 samples]",
    }

    # --- LIVER 4: GSE213621 (Duke University, n=368, per-million-rescaled deposited FPKM) ---
    m21 = parse_series_matrix_meta(GEO_DIR / "GSE213621_series_matrix.txt.gz")
    m21["sample_col"] = m21["!Sample_title"].astype(str).apply(lambda s: "Sample_" + s.split()[-1].strip())
    df21_raw = pd.read_csv(GEO_DIR / "GSE213621_FPKMs_allsamples.txt.gz", sep="\t", index_col=0)
    df21_raw.columns = [str(c).strip() for c in df21_raw.columns]
    m21 = m21[m21["sample_col"].isin(df21_raw.columns)].copy()
    sub21 = df21_raw[m21["sample_col"].tolist()]
    cpm21 = sub21.div(sub21.sum(axis=0), axis=1) * 1e6
    expr21 = {}
    for sym, _, _, _ in GENE_PANEL:
        if sym in cpm21.index:
            val = cpm21.loc[sym]
            if isinstance(val, pd.DataFrame):
                val = val.iloc[0]
            expr21[sym] = val.to_numpy(dtype=float)
    f21 = m21["fibrotic stage"].astype(str).str.strip()
    cohorts["GSE213621"] = {
        "tissue": "Liver_RNAseq", "institution": "Duke University Medical Center (USA)", "pmid": "36535507",
        "unit": "Per-million-rescaled deposited FPKM", "is_log2": False, "paired": False, "meta": m21,
        "sample_ids": set(m21["!Sample_geo_accession"]),
        "expr": expr21,
        "case_mask": f21.isin(["F2", "F3F4"]).to_numpy(),
        "ctrl_mask": (f21 == "Control").to_numpy(),
        "f34_mask": (f21 == "F3F4").to_numpy(),
        "f01_mask": (f21 == "F0F1").to_numpy(),
        "contrast_def": f"Fibrotic-stage F2-F4 NAFLD (n={int(f21.isin(['F2','F3F4']).sum())}; fibrosis strata without individual MASH labels) vs Control (n={int((f21 == 'Control').sum())}) [271/368 samples]",
    }

    # --- PLAQUE 1: GSE100927 (Nantes Univ. Hospital, n=104, Agilent GPL17077 log2 array) ---
    m100 = parse_series_matrix_meta(GEO_DIR / "GSE100927_series_matrix.txt.gz")
    e100 = parse_series_matrix_expr(GEO_DIR / "GSE100927_series_matrix.txt.gz")
    gsms100 = m100["!Sample_geo_accession"].tolist()
    e100 = e100[gsms100]
    t17 = (GEO_DIR / "GPL17077_table.txt").read_text(encoding="utf-8", errors="replace")
    idx17 = t17.index("!platform_table_begin")
    df17 = pd.read_csv(io.StringIO(t17[idx17:].split("\n", 1)[1].split("!platform_table_end")[0]), sep="\t", dtype=str, low_memory=False)
    df17["ID"] = df17["ID"].astype(str).str.strip()
    df17["GENE_SYMBOL"] = df17["GENE_SYMBOL"].fillna("").astype(str).str.strip()
    expr100: dict[str, np.ndarray] = {}
    for sym, _, _, _ in GENE_PANEL:
        pids = [p for p in df17.loc[df17["GENE_SYMBOL"] == sym, "ID"].tolist() if p in e100.index]
        if pids:
            # Collapse multiple probes per gene by highest mean expression (standard microarray convention)
            sub_p = e100.loc[pids].apply(pd.to_numeric, errors="coerce")
            best_pid = sub_p.mean(axis=1).idxmax()
            expr100[sym] = sub_p.loc[best_pid].to_numpy(dtype=float)
    tis100 = m100["tissue"].astype(str).str.lower()
    cohorts["GSE100927"] = {
        "tissue": "Artery_Plaque_Array", "institution": "Nantes University Hospital (France)", "pmid": "29500419",
        "unit": "log2 normalized intensity (GPL17077)", "is_log2": True, "paired": False, "meta": m100,
        "sample_ids": set(gsms100),
        "expr": expr100,
        "case_mask": tis100.str.contains("atherosclerotic").to_numpy(),
        "ctrl_mask": tis100.str.contains("control").to_numpy(),
        "f34_mask": None, "f01_mask": None,
        "contrast_def": f"Atherosclerotic artery (n={int(tis100.str.contains('atherosclerotic').sum())}) vs healthy control artery (n={int(tis100.str.contains('control').sum())})",
    }

    # --- PLAQUE 2: GSE43292 (Lyon/INSERM, n=64, 32 paired carotid atheroma vs intact artery, GPL6244 log2) ---
    m43 = parse_series_matrix_meta(GEO_DIR / "GSE43292_series_matrix.txt.gz")
    e43 = parse_series_matrix_expr(GEO_DIR / "GSE43292_series_matrix.txt.gz")
    gsms43 = m43["!Sample_geo_accession"].tolist()
    e43 = e43[gsms43]
    g62_txt = gzip.decompress((GEO_DIR / "GPL6244.annot.gz").read_bytes()).decode("utf-8", errors="replace")
    idx62 = g62_txt.index("!platform_table_begin")
    df62 = pd.read_csv(io.StringIO(g62_txt[idx62:].split("\n", 1)[1].split("!platform_table_end")[0]), sep="\t", dtype=str, low_memory=False)
    sym_col62 = [c for c in df62.columns if "Gene symbol" in c or "GENE_SYMBOL" in c][0]
    df62["ID"] = df62["ID"].astype(str).str.strip()
    expr43: dict[str, np.ndarray] = {}
    for sym, _, _, _ in GENE_PANEL:
        m = df62[df62[sym_col62].fillna("").apply(lambda s: sym in [x.strip() for x in re.split(r"///|//|;|,", s)])]
        pids = [p for p in m["ID"].tolist() if p in e43.index]
        if pids:
            sub_p = e43.loc[pids].apply(pd.to_numeric, errors="coerce")
            best_pid = sub_p.mean(axis=1).idxmax()
            expr43[sym] = sub_p.loc[best_pid].to_numpy(dtype=float)
    # Build exact patient-aligned paired ordering (patient 1..32)
    tis43 = m43["tissue"].astype(str).str.lower()
    pat43 = m43["patient"].astype(str).str.strip()
    plaque_idx, intact_idx = [], []
    for p_id in sorted(pat43.unique(), key=lambda x: int(x)):
        pi = np.where((pat43 == p_id) & tis43.str.contains("atheroma"))[0]
        ii = np.where((pat43 == p_id) & tis43.str.contains("intact"))[0]
        assert len(pi) == 1 and len(ii) == 1, f"Unpaired patient {p_id} in GSE43292"
        plaque_idx.append(int(pi[0]))
        intact_idx.append(int(ii[0]))
    cohorts["GSE43292"] = {
        "tissue": "Artery_Plaque_Array", "institution": "INSERM / University of Lyon (France)", "pmid": "23660665",
        "unit": "log2 RMA intensity (GPL6244, paired)", "is_log2": True, "paired": True, "meta": m43,
        "sample_ids": set(gsms43),
        "expr": expr43,
        "case_mask": tis43.str.contains("atheroma").to_numpy(),
        "ctrl_mask": tis43.str.contains("intact").to_numpy(),
        "paired_case_idx": np.array(plaque_idx, dtype=int),
        "paired_ctrl_idx": np.array(intact_idx, dtype=int),
        "f34_mask": None, "f01_mask": None,
        "contrast_def": f"Carotid atheroma plaque (n={len(plaque_idx)}) vs paired intact carotid tissue (n={len(intact_idx)})",
    }

    # Verify zero GSM overlap across all 6 cohorts
    names = list(cohorts.keys())
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            assert len(cohorts[names[i]]["sample_ids"] & cohorts[names[j]]["sample_ids"]) == 0

    audit_rows: list[dict[str, Any]] = []
    for gse, info in cohorts.items():
        row: dict[str, Any] = {
            "cohort_gse": gse,
            "tissue_stratum": info["tissue"],
            "institution": info["institution"],
            "pmid": info["pmid"],
            "quantification_unit": info["unit"],
            "n_total_samples": len(info["meta"]),
            "n_cases": int(info["case_mask"].sum()),
            "n_controls": int(info["ctrl_mask"].sum()),
            "n_f34_cases": int(info["f34_mask"].sum()) if info["f34_mask"] is not None else 0,
            "n_f01_controls": int(info["f01_mask"].sum()) if info["f01_mask"] is not None else 0,
            "paired_design": info["paired"],
            "cross_cohort_gsm_overlap": 0,
            "contrast_definition": info["contrast_def"],
        }
        for g in ["PCSK9", "LDLR", "CAP1", "SDC1", "SORT1", "HMGCR", "MYLIP", "APOB", "LPA", "CD68"]:
            if g in info["expr"]:
                arr = info["expr"][g]
                row[f"{g}_median"] = round(float(np.median(arr)), 3)
            else:
                row[f"{g}_median"] = np.nan
        audit_rows.append(row)
    audit_df = pd.DataFrame(audit_rows)
    audit_df.to_csv(BASE_DIR / "geo_pcsk9_cohort_audit.csv", index=False)
    return cohorts, audit_df


def run_dual_tissue_meta(cohorts: dict[str, dict[str, Any]]) -> pd.DataFrame:
    liver_gses = ["GSE126848", "GSE162694", "GSE130970", "GSE213621"]
    fib_gses = ["GSE162694", "GSE130970", "GSE213621"]
    plaque_gses = ["GSE100927", "GSE43292"]
    all_gses = liver_gses + plaque_gses

    results: list[pd.DataFrame] = []
    specs = [
        ("Liver_MASH_vs_Control", "case_mask", "ctrl_mask", liver_gses),
        ("Liver_AdvFibrosis_F3F4_vs_F0F1", "f34_mask", "f01_mask", fib_gses),
        ("Artery_Plaque_vs_Control", "case_mask", "ctrl_mask", plaque_gses),
    ]
    for contrast_name, ckey, zkey, gse_list in specs:
        crows: list[dict[str, Any]] = []
        for sym, ens, ent, pathway in GENE_PANEL:
            per_coh: dict[str, dict[str, float]] = {}
            effects, ses = [], []
            n_case_tot, n_ctrl_tot = 0, 0
            for gse in gse_list:
                info = cohorts[gse]
                if sym not in info["expr"]:
                    per_coh[gse] = {"log2fc": np.nan, "se": np.nan, "p": np.nan, "case_med": np.nan, "ctrl_med": np.nan}
                    continue
                vals = info["expr"][sym]
                log2v = vals if info["is_log2"] else np.log2(vals + 1.0)
                if info["paired"] and ckey == "case_mask":
                    xc = log2v[info["paired_case_idx"]]
                    x0 = log2v[info["paired_ctrl_idx"]]
                    lfc, se, p = paired_log2fc(xc, x0)
                    c_med = float(np.median(vals[info["paired_case_idx"]]))
                    z_med = float(np.median(vals[info["paired_ctrl_idx"]]))
                else:
                    xc = log2v[info[ckey]]
                    x0 = log2v[info[zkey]]
                    lfc, se, p = welch_log2fc(xc, x0)
                    c_med = float(np.median(vals[info[ckey]]))
                    z_med = float(np.median(vals[info[zkey]]))
                per_coh[gse] = {"log2fc": lfc, "se": se, "p": p, "case_med": c_med, "ctrl_med": z_med}
                if se > 1e-6:
                    effects.append(lfc)
                    ses.append(se)
                    n_case_tot += len(xc)
                    n_ctrl_tot += len(x0)

            meta = dl_hksj_meta(effects, ses)
            rec: dict[str, Any] = {
                "contrast": contrast_name,
                "gene": sym,
                "ensembl_id": ens,
                "entrez_id": ent,
                "pathway": pathway,
                "k_cohorts": int(meta["k"]),
                "n_cases_pooled": n_case_tot,
                "n_ctrls_pooled": n_ctrl_tot,
                "n_total_pooled": n_case_tot + n_ctrl_tot,
                "meta_log2fc": round(meta["meta_log2fc"], 4) if not math.isnan(meta["meta_log2fc"]) else np.nan,
                "dl_se": round(meta["dl_se"], 4) if not math.isnan(meta["dl_se"]) else np.nan,
                "dl_ci_lo": round(meta["dl_ci_lo"], 4) if not math.isnan(meta["dl_ci_lo"]) else np.nan,
                "dl_ci_hi": round(meta["dl_ci_hi"], 4) if not math.isnan(meta["dl_ci_hi"]) else np.nan,
                "dl_p": meta["dl_p"],
                "hksj_se": round(meta["hksj_se"], 4) if not math.isnan(meta["hksj_se"]) else np.nan,
                "hksj_ci_lo": round(meta["hksj_ci_lo"], 4) if not math.isnan(meta["hksj_ci_lo"]) else np.nan,
                "hksj_ci_hi": round(meta["hksj_ci_hi"], 4) if not math.isnan(meta["hksj_ci_hi"]) else np.nan,
                "hksj_p": meta["hksj_p"],
                "I2_pct": round(meta["I2_pct"], 1) if not math.isnan(meta["I2_pct"]) else np.nan,
                "tau2": round(meta["tau2"], 5) if not math.isnan(meta["tau2"]) else np.nan,
            }
            for gse in all_gses:
                st = per_coh.get(gse, {"log2fc": np.nan, "se": np.nan, "p": np.nan, "case_med": np.nan, "ctrl_med": np.nan})
                rec[f"{gse}_log2fc"] = round(st["log2fc"], 4) if not math.isnan(st["log2fc"]) else np.nan
                rec[f"{gse}_se"] = round(st["se"], 4) if not math.isnan(st["se"]) else np.nan
                rec[f"{gse}_p"] = st["p"]
                rec[f"{gse}_case_med"] = round(st["case_med"], 3) if not math.isnan(st["case_med"]) else np.nan
                rec[f"{gse}_ctrl_med"] = round(st["ctrl_med"], 3) if not math.isnan(st["ctrl_med"]) else np.nan
            crows.append(rec)

        cdf = pd.DataFrame(crows)
        for pcol, qcol in [("dl_p", "dl_q"), ("hksj_p", "hksj_q")] + [(f"{g}_p", f"{g}_q") for g in gse_list]:
            mask = cdf[pcol].notna()
            cdf[qcol] = np.nan
            if mask.sum() > 0:
                cdf.loc[mask, qcol] = multipletests(cdf.loc[mask, pcol].to_numpy(dtype=float), method="fdr_bh")[1]
        results.append(cdf)

    out_df = pd.concat(results, ignore_index=True)
    out_df.to_csv(BASE_DIR / "geo_pcsk9_expression_results.csv", index=False)
    return out_df


def main() -> None:
    print("=== PILLAR 1: PCSK9 GENETICS, 2026 TRIALS, VARIANTS & 6-COHORT DUAL-TISSUE ATLAS ===")
    gt_df = fetch_opentargets_and_trials()
    print(f"Saved pcsk9_genetics_trials_summary.csv ({len(gt_df)} rows)")
    print("\n--- Open Targets Targets ---")
    ot_sub = gt_df[gt_df["record_type"] == "OpenTargets_Target"][
        ["symbol_or_acronym", "enrollment_or_fh_score", "cad_score", "ischemic_stroke_score", "stroke_disorder_score", "t2d_score", "mash_score", "primary_completion_or_pli", "loeuf"]
    ]
    print(ot_sub.to_string(index=False))

    var_df = fetch_pcsk9_human_variants()
    print(f"\nSaved pcsk9_human_variants.csv ({len(var_df)} allele-specific verified variants)")
    print(var_df[["canonical_variant", "legacy_literature_name", "domain", "functional_class", "rsid", "clinvar_variation_id", "gnomad_exome_af", "revel_score"]].to_string(index=False))

    cohorts, audit_df = load_six_geo_cohorts()
    print(f"\nSaved geo_pcsk9_cohort_audit.csv ({len(audit_df)} cohorts, total N={audit_df['n_total_samples'].sum()})")
    print(audit_df[["cohort_gse", "tissue_stratum", "n_total_samples", "n_cases", "n_controls", "PCSK9_median", "LDLR_median", "CAP1_median", "SDC1_median"]].to_string(index=False))

    res_df = run_dual_tissue_meta(cohorts)
    print(f"\nSaved geo_pcsk9_expression_results.csv ({len(res_df)} rows)")
    for c in ["Liver_MASH_vs_Control", "Liver_AdvFibrosis_F3F4_vs_F0F1", "Artery_Plaque_vs_Control"]:
        sub = res_df[res_df["contrast"] == c][
            ["gene", "pathway", "k_cohorts", "meta_log2fc", "dl_ci_lo", "dl_ci_hi", "dl_q", "hksj_ci_lo", "hksj_ci_hi", "hksj_p", "hksj_q", "I2_pct"]
        ]
        print(f"\n--- {c} ---")
        print(sub.to_string(index=False))


if __name__ == "__main__":
    main()
