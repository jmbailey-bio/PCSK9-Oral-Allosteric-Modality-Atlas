# PCSK9 Oral Allosteric vs. Catalytic-Domain Modality Atlas

Not yet passed internal AI review.

**Orthogonal C-Terminal Domain Allosteric vs. Catalytic-Domain Oral PCSK9 Inhibition: Multi-Modal Structural Ablation, Six-Cohort Dual-Tissue Transcriptomics, 2026 FDA Label & Official FAERS Pharmacovigilance, and Exit-Vector Analog Design**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24921866.svg)](https://doi.org/10.5281/zenodo.24921866)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Jacob M. Bailey (`Independent Researcher`, ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Preprint:** [PCSK9_Oral_Allosteric_Modality_Atlas_Preprint.pdf](PCSK9_Oral_Allosteric_Modality_Atlas_Preprint.pdf) ([Markdown](PCSK9_Oral_Allosteric_Modality_Atlas_Preprint.md))  
**Archive:** [https://doi.org/10.5281/zenodo.24921866](https://doi.org/10.5281/zenodo.24921866)

---

## Key Empirical Findings (100% Live Primary Public Data; 16 Tracked Empirical CSVs)

1. **Genetic Constraint & Dual-Tissue Human Transcriptomics (`Total N = 814`, Contrast `n = 579`, 6 GEO Cohorts):**
   - Fully paginated Open Targets Platform v4 exposes an extreme loss-of-function constraint asymmetry between `PCSK9` (`pLI = 0.000`, `LOEUF = 1.144`) and its CHRD trafficking partner `CAP1` (`pLI = 1.000`, `LOEUF = 0.313`)—alongside Golgi secretion partner `SORT1` (`LOEUF = 0.501`) and prodomain-binding HSPG `SDC1` (`LOEUF = 0.738`)—motivating the translational hypothesis that allosteric PCSK9 CTD stabilization avoids essential-gene `CAP1` toxicity.
   - Across 4 human liver RNA-seq cohorts (`Total N = 646`, primary contrast `411/646`: `GSE126848`, `GSE162694`, `GSE130970`, `GSE213621`), `ACLY` (`meta log₂FC = +0.513`, `I² = 0%`, HKSJ `p = 0.0028`, HKSJ `q = 0.0395`) survives conservative 14-gene HKSJ FDR correction, `CAP1` (`+0.166`, `I² = 0%`, DL `q = 0.0012`, nominal HKSJ `p = 0.0354`, HKSJ `q = 0.1653`) shows concordant nominal upregulation, and hepatic `PCSK9` remains preserved (`+0.162`, transcript-level target expression recognizing bulk mRNA does not directly measure secreted protein, complementing neutral Child–Pugh B hepatic-impairment PK `PMID 43139999`).
   - Across 2 human atherosclerotic artery cohorts (`N = 168`: `GSE100927`, paired `GSE43292`), plaque `PCSK9` transcription is flat (`+0.053`, DL `q = 0.127`) amidst local vascular `CAP1`/prodomain-binding `SDC1` and surging `CD68` (`+1.252`).
2. **2026 FDA DailyMed SPL XML Audits & Official 5-Quarter FAERS Forensics (`2025Q3–2026Q3`, `N = 1,899,130` Deduplicated Cases):**
   - Full untruncated 2026 SPL XML audits across `REPATHA`, `PRALUENT`, `LEQVIO`, `LIPFENDRA` (`NDA 220848`; Drugs@FDA original action & approval-letter e-signature Jul 15, 2026; Drugs@FDA letter listing date & *Drugs* review [`PMID 43007643`] Jul 16, 2026; SPL v4 `effectiveTime` Jul 15, 2026; DailyMed published Oct 30, 2026), and `NEXLETOL` show `LIPFENDRA` permits water, black coffee, or plain tea plus other oral medications with a `≥ 30 min` pre-food wait (`Section 2.2`), and lists only diarrhea (`7%` vs. `2%`) and dizziness (`9%` vs. `4%`) in HeFH `Trial 2` (`Section 6`).
   - Strictly Primary-Suspect (`ROLE_COD == "PS"`) `DRUG_SEQ`-linked head-to-head `Inclisiran` (`n = 3,308`) vs. pooled anti-PCSK9 mAbs (`n = 13,997`; `327/360` converged separation-pruned IRLS models, `max |grad| = 1.15 × 10⁻¹⁰ < 10⁻⁶`) separates reporter-confounded global excesses (`Myalgia`, `Diabetes`, `Bronchitis` collapsing to null in `HCP-Only`) from persistent `Arthralgia (Pure PT)` (`Global adjOR = 7.47`, `HCP-Only adjOR = 2.69`), while `Hepatobiliary / Transaminase [Composite]` (`Global adjOR = 4.03`, `Explicit Hyperchol/FH adjOR = 8.56`) attenuates to borderline significance in `HCP-Only` (`adjOR = 1.56 [0.96–2.52]`, `p = 0.070`; strictly hypothesis-generating), and `Neurocognitive / Memory` remains strictly null (`adjOR = 1.05`).
   - Within mAbs, statin co-reporting doubles myopathy reporting (`adjOR = 2.18 [1.58–3.01]`), while vitamin D (`adjOR = 3.54 [2.39–5.23]`) and non-myopathy negative controls reflect channeling and polypharmacy/reporting-completeness bias. First-quarter `Enlicitide` (`N = 41` PS, tracked in `faers_pcsk9_enlicitide_snapshot.csv`; receipt Aug–Sep 2026, `13/41` pre-July-16/placeholder event dates) shows `0%` injection-site events, HeFH Trial 2 label-listed `Diarrhoea 17.1%` and `Dizziness 12.2%`, unlabeled `Headache 12.2%` and `Nausea 12.2%`, and `3/41` (`7.3%`) `Inappropriate schedule` reports (`1/3` pre-July-16; PT does not specify fasting).
3. **9-Structure 160-Point Shrake–Rupley SASA Ablation & Static Native-Coordinate Variant Proximity (`2008–2026`):**
   - Oral `AZD0780` (`9HZ3` `89.45%` burial; independent `37HF` `92.60%` burial, `0.000 Å²` ASU `C+D` packing artifact, `208`-Cα static holo-vs-apo CHRD RMSD `0.158 Å`) engages exclusively the CHRD M1–M2–M3 junction (`0.00 Å²` catalytic burial; `14/14` fragment contacts conserved from `9SZY` `A1JSM`), confirming `Jaccard = 0.000` orthogonality against catalytic-domain `10SB`/`6XIE` (`ΔCHRD`), full-length `3BPS`, `8FVL`, and mAb Fabs `3H42`/`3SQO`.
   - Across `11/15` human variants resolved in `9HZ3`/`37HF` (measured on deposited native coordinates; hypothesis-generating), native `Asp374` (`D374Y`) sits `3.39 Å` from `10SB` and `3.44 Å` from `3BPS` versus `58.15 Å` from `AZD0780`, with minimum distance `10.02 Å` (`9HZ3`) / `9.42 Å` (`37HF`) at native `Cys679`.
4. **Atom-Mapped RDKit Exit-Vector Optimization (`AZD-OPT-1..6`):**
   - Guided by conserved solvent-exposed carbon exit vectors across `9HZ3` and `37HF` (`C26` `15.10–15.85 Å²`, `C13` `6.04–6.79 Å²`, `C25` `4.53–6.04 Å²`), six stereochemically verified in-silico analogs (`PAINS = 0`, `Brenk = 0`, `Ro5 = 0`) span `TPSA 93.96–137.05 Å²` and `Wager CNS MPO proxy 3.44–4.36` to probe peripheral-selectivity versus renal-excretion (`fe`) ECCS tradeoffs.

---

## Reproducible Pipeline

```bash
python3 -m venv .cache/venv
.cache/venv/bin/pip install numpy pandas scipy statsmodels matplotlib biopython rdkit requests markdown pillow pymupdf

.cache/venv/bin/python geo_pcsk9_genetics_atlas.py        # Pillar 1: Open Targets (full pagination), CT.gov, Variants, 6-cohort GEO
.cache/venv/bin/python faers_pcsk9_modality_analysis.py   # Pillar 2: DailyMed SPL XML + 5-quarter FDA FAERS ASCII (strict PS DRUG_SEQ)
.cache/venv/bin/python pdb_pcsk9_allosteric_sasa.py       # Pillar 3: 9-structure 160-pt SASA, ablation, static variant proximity
.cache/venv/bin/python validate_azd0780_analogs_rdkit.py  # Pillar 4: CCD stereo verification, live 3D C13 clearance & AZD-OPT-1..6
.cache/venv/bin/python make_pcsk9_figures.py              # Figures 1-4 (300 DPI, strictly from tracked CSVs)
.cache/venv/bin/python build_pdf.py                       # Typeset preprint PDF via Chrome headless
```

All scripts use relative `Path(__file__).resolve().parent` paths, cache raw downloads in `.cache/`, and automatically download public primary datasets when `.cache/` is absent.
