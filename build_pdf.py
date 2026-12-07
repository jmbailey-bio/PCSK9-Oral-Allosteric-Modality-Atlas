"""Compile PCSK9_Oral_Allosteric_Modality_Atlas_Preprint.md into a typeset 300-DPI preprint PDF via Chrome headless."""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "PCSK9_Oral_Allosteric_Modality_Atlas_Preprint.md"
PDF_PATH = BASE_DIR / "PCSK9_Oral_Allosteric_Modality_Atlas_Preprint.pdf"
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
    "figures/Figure1_PCSK9_Genetics_Trials_and_Transcriptomics.png": (
        "Figure 1. PCSK9 Pathway Genetic Constraint and Six-Cohort Dual-Tissue Human Transcriptomics (Total N = 814; Contrast n = 579). "
        "(A) Fully paginated Open Targets Platform v4 familial hypercholesterolemia/hypercholesterolemia and coronary artery disorder association scores "
        "paired with gnomAD LOEUF constraint across 10 cardiometabolic and PCSK9-partner genes, illustrating extreme loss-of-function intolerance "
        "in CHRD partner CAP1 (LOEUF = 0.31, pLI = 1.00) versus complete loss-of-function tolerance in PCSK9 (LOEUF = 1.14, pLI = 0.00). "
        "(B) Dual-tissue log₂FC heatmap (BH FDR *q < 0.05, **q < 0.01, ***q < 0.001; ND = absent from deposited matrix; k=1 = single-cohort plaque gene) "
        "across four human liver RNA-seq cohorts (GSE126848 [16 vs. 14], GSE162694 [47 vs. 31], GSE130970 [25 vs. 7], GSE213621 [202 vs. 69]; 411/646 contrast samples) "
        "and two human atherosclerotic artery cohorts (GSE100927 [69 vs. 35], patient-paired GSE43292 [32 pairs]; 2-cohort DL meta-analysis). "
        "(C) Random-effects forest plot comparing 4-cohort Liver (DL thick / HKSJ thin 95% CIs) against 2-cohort Artery Plaque (DL 95% CIs), "
        "showing concordant hepatic ACLY (+0.513, I² = 0%, HKSJ p = 0.0028, q = 0.0395) and nominal CAP1 (+0.166, DL q = 0.0012, HKSJ p = 0.0354, q = 0.1653) "
        "upregulation versus flat intra-plaque PCSK9 (+0.053, DL q = 0.127) alongside surging CD68 (+1.252)."
    ),
    "figures/Figure2_FAERS_PCSK9_Modality_and_Statin_Forensics.png": (
        "Figure 2. Official FDA FAERS (2025Q3–2026Q3, N = 1,899,130 Deduplicated Cases) Modality & Statin Confounding Forensics. "
        "(A) Multi-stratum forest plot (unclipped log scale, 95% CI) comparing mutually exclusive Primary-Suspect GalNAc-siRNA inclisiran (n = 3,308) "
        "versus pooled anti-PCSK9 mAbs (evolocumab + alirocumab, n = 13,997) across Global PS (crude Fisher and separation-pruned binomial IRLS adjOR excluding "
        "post-outcome hospitalization), HCP-Only (IRLS adjOR), No-Statin Co-Reported (IRLS adjOR), and strictly PS DRUG_SEQ-linked Explicit Hyperchol/FH (IRLS adjOR) strata. "
        "Global Myalgia, Bronchitis, and Diabetes signals collapse to null inside HCP-Only reports, whereas Arthralgia (Pure PT; Global adjOR = 7.47, HCP-Only adjOR = 2.69) "
        "persists robustly and Hepatobiliary / Transaminase [Composite] (Global adjOR = 4.03, Hyperchol/FH adjOR = 8.56) attenuates to borderline in HCP-Only (adjOR = 1.56, p = 0.070). "
        "(B) Within-drug co-medication models (crude open circles vs. IRLS adjOR filled squares) illustrating 2.18× statin myopathy confounding within mAbs, "
        "null myopathy negative controls (levothyroxine, pantoprazole), and 3.54× vitamin D myopathy channeling."
    ),
    "figures/Figure3_PCSK9_Orthogonal_CTD_vs_Catalytic_Ablation_and_Variants.png": (
        "Figure 3. Unified Nine-Structure PCSK9 160-Point Shrake–Rupley SASA Ablation, Static Native-Coordinate Variant Proximity, and RDKit Optimization Space. "
        "(A) Exact single-domain leave-one-out static ligand burial (% of unbound SASA) across Prodomain (purple), Catalytic (blue), CHRD M1 (teal), M2 (orange), M3 (crimson), "
        "plus distinct Joint Multi-Domain seam burial (slate): oral AZD0780 (9HZ3 89.5%, 37HF 92.6%, 0.00 Å² catalytic) and CTD fragment A1JSM (9SZY 89.0%) "
        "exhibit 0.000 contact Jaccard overlap against ΔCHRD catalytic-domain enlicitide-series peptide 21 (10SB 43.5%) and peptide 77 (6XIE 42.9%) and full-length "
        "LDLR EGF-A (3BPS 16.1%), mAb Fabs (3H42, 3SQO), and prodomain–catalytic macrocycle 8FVL (57.1%). "
        "(B) Exact static minimum 3D heavy-atom distance of resolved native human PCSK9 variant sites (11/15 resolved in 9HZ3/37HF; F216L/R218S resolved in 10SB/3H42) "
        "to 9HZ3 AZD0780 (red), 10SB (blue), 3BPS (amber), and 3H42 (teal), contrasting 58.15 Å vs. 3.39 Å at native Asp374 (D374Y; hypothesis-generating). "
        "(C) RDKit Crippen cLogP vs. TPSA colored by in-silico Wager CNS MPO proxy (lower = peripheral-selectivity hypothesis; balanced against ECCS renal fe)."
    ),
    "figures/Figure4_AZD0780_Fragment_to_Lead_and_Optimized_2D_Structures.png": (
        "Figure 4. RCSB CCD Verified Parent Scaffolds (A1JSM, AZD0780) and Six Full Connected Atom-Mapped In-Silico Analogs (AZD-OPT-1..6). "
        "2D structures rendered at 300 DPI via RDKit rdCoordGen exclusively from tracked pcsk9_analog_candidates.csv (ROUND_HALF_UP matching Table 4 "
        "verbatim) with unified horizontal alignment across all seven full-size structures (5-OCHF2-pyrimidine left, (1S,3S)-cyclopentane center, 2-pyridone/pyridazin-3-one right). "
        "Gold = conserved 9SZY 2-aminopyrimidine core; sky blue = parent solvent-exposed 2-pyridone rim; green = Series A C26 edits (15.10–15.85 Å² SASA); violet = Series B "
        "C25 (CH→N) aza-isostere, C26 carboxamide, and live 3D-verified C13-(S)-OH β-aminoalcohol (3.15 Å to Ala637.O vs. 2.87 Å to Ser564.N for (R) in 9HZ3). "
        "All six analogs satisfy PAINS = 0, Brenk = 0, and Lipinski Ro5 = 0. All physicochemical values are in-silico RDKit hypotheses, not measured pharmacology."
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
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_PCSK9_Genetics_Trials_and_Transcriptomics\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_PCSK9_Genetics_Trials_and_Transcriptomics.png", 2.82),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_FAERS_PCSK9_Modality_and_Statin_Forensics\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_FAERS_PCSK9_Modality_and_Statin_Forensics.png", 3.18),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_PCSK9_Orthogonal_CTD_vs_Catalytic_Ablation_and_Variants\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_PCSK9_Orthogonal_CTD_vs_Catalytic_Ablation_and_Variants.png", 2.95),
        ),
        (
            r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>Figure4_AZD0780_Fragment_to_Lead_and_Optimized_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure4_AZD0780_Fragment_to_Lead_and_Optimized_2D_Structures.png", 3.85),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    return html


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"(5\. Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="avail-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>\*", r'<p class="table-footnote"><em>*', html)

    idx = [0]

    def repl_tbl(_: re.Match[str]) -> str:
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    html = re.sub(r"<table>", repl_tbl, html)

    # Keep Tables 1-4 (title + table + footnote) cleanly together to prevent orphaned footnotes
    for tnum in (1, 2, 3, 4):
        pat = rf'(<p class="table-title"><strong>Table {tnum}\..*?<table class="tbl tbl-{tnum}">.*?</table>\s*<p class="table-footnote">.*?</p>)'
        html, n_wrap = re.subn(pat, r'<div class="keep-table-block">\1</div>', html, flags=re.S)
        assert n_wrap == 1, f"Failed to wrap Table {tnum} block (matches={n_wrap})"

    def wrap_short_code(m: re.Match[str]) -> str:
        inner = m.group(1)
        if len(inner) <= 22:
            return f'<code class="nowrap">{inner}</code>'
        # Prevent CIs inside longer code blocks from breaking across lines
        inner_safe = re.sub(
            r"([\[(][+\u2212\-]?\d+\.\d+[\u2013\-][+\u2212\-]?\d+\.\d+[\])])",
            r'<span class="ci-nowrap">\1</span>',
            inner,
        )
        return f"<code>{inner_safe}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)

    parts = re.split(r"(<[^>]+>)", html)
    in_code = False
    for i, tok in enumerate(parts):
        if tok.startswith("<code"):
            in_code = True
            continue
        if tok.startswith("</code"):
            in_code = False
            continue
        if tok.startswith("<") or in_code:
            continue
        tok = re.sub(
            r"\(([+\u2212\-]?\d+\.\d+[\u2013\-][+\u2212\-]?\d+\.\d+)\)",
            r'<span class="ci-nowrap">(\1)</span>',
            tok,
        )
        tok = re.sub(
            r"\[([+\u2212\-]?\d+\.\d+[\u2013\-][+\u2212\-]?\d+\.\d+)\]",
            r'<span class="ci-nowrap">[\1]</span>',
            tok,
        )
        tok = re.sub(
            r"\b((?:adjOR|OR|HR|GMR)\s*=?\s*\d+\.\d+)",
            r'<span class="ci-nowrap">\1</span>',
            tok,
        )
        tok = re.sub(
            r"(\d+\.\d+e[\u2212\-]\d+)",
            r'<span class="ci-nowrap">\1</span>',
            tok,
        )
        tok = tok.replace("(Pure PT)", '<span class="ci-nowrap">(Pure PT)</span>')
        tok = re.sub(
            r"(\b\d+(?:\.\d+)?[\u2013\-]\d+(?:\.\d+)?\s*(?:Å²?|days?|mg|%|Da))",
            r'<span class="ci-nowrap">\1</span>',
            tok,
        )
        parts[i] = tok
    return "".join(parts)


CSS = """
@page {
  size: letter;
  margin: 0.48in 0.50in 0.54in 0.50in;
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
  font-size: 8.50pt;
  line-height: 1.36;
  color: #111827;
  margin: 0;
  padding: 0 2.5pt;
}
h1 {
  font-size: 12.2pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 6pt 0;
  padding-bottom: 5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.2pt;
  color: #0f172a;
  margin: 9pt 0 4pt 0;
  padding-bottom: 2pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.0pt;
  color: #1e3a8a;
  margin: 7pt 0 2.8pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 4.8pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.38; font-size: 8.0pt; }
p.avail-block { text-align: left; hyphens: none; line-height: 1.38; }
p.table-title { margin: 6pt 0 2.2pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; font-size: 7.9pt; }
p.table-footnote { font-size: 6.9pt; line-height: 1.26; color: #334155; text-align: left; hyphens: none; margin: -2.4pt 0 6pt 0; break-before: avoid; page-break-before: avoid; }
div.keep-table-block { break-inside: avoid; page-break-inside: avoid; margin: 2pt 0 5pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 5.5pt 0; }
ul, ol { margin: 2pt 0 4.5pt 0; padding-left: 15pt; }
li { margin-bottom: 1.7pt; text-align: left; hyphens: none; font-size: 7.75pt; line-height: 1.28; padding-right: 4pt; overflow-wrap: break-word; }
ol li { font-size: 6.95pt; line-height: 1.17; margin-bottom: 1.05pt; break-inside: avoid; page-break-inside: avoid; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 6.9pt;
  background: #f1f5f9;
  padding: 0.25pt 1.4pt;
  border-radius: 2pt;
  hyphens: none;
  -webkit-hyphens: none;
  overflow-wrap: break-word;
}
code.nowrap, .ci-nowrap {
  white-space: nowrap;
  hyphens: none;
  -webkit-hyphens: none;
}
a { color: #1d4ed8; text-decoration: none; overflow-wrap: break-word; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 0 0 4pt 0;
  font-size: 6.75pt;
  line-height: 1.24;
  table-layout: auto;
}
table.tbl th, table.tbl td {
  border: 0.5pt solid #cbd5e1;
  padding: 2.1pt 3.2pt;
  vertical-align: middle;
  text-align: center;
  hyphens: none;
}
table.tbl th:first-child, table.tbl td:first-child,
table.tbl th:nth-child(2), table.tbl td:nth-child(2) {
  text-align: left;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  border-bottom: 1pt solid #94a3b8;
}
table.tbl tr:nth-child(even) td { background: #f8fafc; }
table.tbl code { font-size: 6.35pt; background: transparent; padding: 0; }
/* Per-table typographic polish preventing awkward mid-cell wraps (M2-M4) */
table.tbl-1 td:nth-child(3), table.tbl-1 td:nth-child(4), table.tbl-1 td:nth-child(6), table.tbl-1 td:nth-child(8) { white-space: nowrap; }
table.tbl-1 td:nth-child(5), table.tbl-1 td:nth-child(7) { white-space: nowrap; font-size: 6.4pt; }
table.tbl-2 td:nth-child(2), table.tbl-2 td:nth-child(3), table.tbl-2 td:nth-child(7), table.tbl-2 td:nth-child(8) { white-space: nowrap; }
table.tbl-3 td:nth-child(1), table.tbl-3 td:nth-child(3), table.tbl-3 td:nth-child(4), table.tbl-3 td:nth-child(5) { white-space: nowrap; }
table.tbl-4 td:nth-child(1), table.tbl-4 td:nth-child(3), table.tbl-4 td:nth-child(7), table.tbl-4 td:nth-child(11) { white-space: nowrap; }
figure.pub-fig {
  margin: 6pt 0 7pt 0;
  padding: 4pt;
  border: 0.5pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  break-inside: avoid;
  page-break-inside: avoid;
  text-align: center;
}
figure.pub-fig img {
  max-width: 100%;
  height: auto;
  display: block;
  margin: 0 auto 4pt auto;
}
figure.pub-fig figcaption {
  font-size: 7.15pt;
  line-height: 1.28;
  color: #334155;
  text-align: left;
  hyphens: none;
}
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return c
    raise RuntimeError("No Chrome/Chromium binary found for headless PDF compilation")


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body_html = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body_html = inject_figures(body_html)
    body_html = postprocess_html(body_html)

    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>Orthogonal C-Terminal Domain Allosteric vs. Catalytic-Domain Oral PCSK9 Inhibition</title>
<style>{CSS}</style>
</head>
<body>
{body_html}
</body>
</html>
"""
    TMP_HTML.write_text(full_html, encoding="utf-8")
    chrome = find_chrome()
    cmd = [
        chrome,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}",
        TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stderr, file=sys.stderr)
        raise RuntimeError(f"Chrome PDF build failed (rc={res.returncode})")
    print(f"[PASS] Compiled {PDF_PATH.name} ({PDF_PATH.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
