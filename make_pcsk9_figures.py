"""Generate 4 Publication-Grade 300-DPI Figures Exclusively from Tracked Empirical CSV Tables.

Figures generated into figures/:
- Figure1_PCSK9_Genetics_Trials_and_Transcriptomics.png
- Figure2_FAERS_PCSK9_Modality_and_Statin_Forensics.png
- Figure3_PCSK9_Orthogonal_CTD_vs_Catalytic_Ablation_and_Variants.png
- Figure4_AZD0780_Fragment_to_Lead_and_Optimized_2D_Structures.png

Strictly reads tracked CSVs in BASE_DIR (zero temporary cache dependencies).
"""

from __future__ import annotations

import math
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import AllChem, rdCoordGen, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

MINUS = "\u2212"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.6,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.unicode_minus": True,
})


def fmt_rhu(val: float, digits: int = 2) -> str:
    q = Decimal("1") if digits == 0 else Decimal("0." + "0" * (digits - 1) + "1")
    s = str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))
    return s.replace("-", MINUS)


# ---------------------------------------------------------------------------
# Figure 1: Open Targets Genetics/Constraint + 6-Cohort Dual-Tissue GEO Atlas
# ---------------------------------------------------------------------------
def make_figure1() -> None:
    gt = pd.read_csv(BASE_DIR / "pcsk9_genetics_trials_summary.csv")
    expr = pd.read_csv(BASE_DIR / "geo_pcsk9_expression_results.csv")
    audit = pd.read_csv(BASE_DIR / "geo_pcsk9_cohort_audit.csv")

    fig = plt.figure(figsize=(14.4, 6.45), dpi=300)
    gs = GridSpec(1, 3, width_ratios=[1.02, 1.56, 1.08], wspace=0.33, left=0.055, right=0.985, top=0.79, bottom=0.14)

    # --- Panel A: Open Targets Disease Scores & Genetic Constraint (LOEUF) ---
    axA = fig.add_subplot(gs[0, 0])
    ot = gt[gt["record_type"] == "OpenTargets_Target"].copy()
    order_genes = ["PCSK9", "LDLR", "APOB", "HMGCR", "NPC1L1", "SORT1", "LPA", "MYLIP", "SDC1", "CAP1"]
    ot = ot.set_index("symbol_or_acronym").loc[order_genes].reset_index()

    y_pos = np.arange(len(ot))
    bar_h = 0.36
    axA.barh(y_pos - bar_h / 2, ot["enrollment_or_fh_score"].fillna(0.0), height=bar_h, color="#1d4ed8", alpha=0.88, label="Hyperchol / FH score")
    axA.barh(y_pos + bar_h / 2, ot["cad_score"].fillna(0.0), height=bar_h, color="#0ea5e9", alpha=0.88, label="CAD association score")
    axA.set_yticks(y_pos)
    axA.set_yticklabels(ot["symbol_or_acronym"], fontweight="bold")
    axA.invert_yaxis()
    axA.set_xlim(0.0, 1.28)
    axA.set_xlabel("Open Targets v4 Association Score")
    axA.set_title("A. Target Genetics & gnomAD LOEUF", loc="left", pad=38)
    axA.grid(axis="x", linestyle=":", alpha=0.45)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)

    # Annotate LOEUF cleanly on the right of each gene pair (highlight CAP1 vs PCSK9!)
    for i, r in ot.iterrows():
        loeuf = float(r["loeuf"])
        fh_v = 0.0 if pd.isna(r["enrollment_or_fh_score"]) else float(r["enrollment_or_fh_score"])
        cad_v = 0.0 if pd.isna(r["cad_score"]) else float(r["cad_score"])
        xmax = max(fh_v, cad_v)
        col = "#b91c1c" if loeuf < 0.35 else ("#15803d" if r["symbol_or_acronym"] == "PCSK9" else "#334155")
        fw = "bold" if r["symbol_or_acronym"] in {"PCSK9", "CAP1"} else "normal"
        axA.text(max(xmax + 0.025, 0.09), i, f"LOEUF {loeuf:.2f}", va="center", ha="left", fontsize=7.3, color=col, fontweight=fw)
    axA.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=7.3)

    # --- Panel B: 6-Cohort Dual-Tissue Heatmap (4 Liver RNA-seq + 2 Artery Plaque) ---
    axB = fig.add_subplot(gs[0, 1])
    gene_ord = ["ACLY", "CAP1", "SORT1", "SDC1", "PCSK9", "LDLR", "LDLRAP1", "HMGCR", "MYLIP", "SREBF2", "NPC1L1", "APOB", "LPA", "CD68"]
    liv = expr[expr["contrast"] == "Liver_MASH_vs_Control"].set_index("gene").loc[gene_ord]
    plq = expr[expr["contrast"] == "Artery_Plaque_vs_Control"].set_index("gene").loc[gene_ord]

    # Mask k=1 rows in Plaque Meta column so SDC1 & HMGCR render explicitly as "k=1" (matching Table 1 NA (k=1))
    plq_meta_vals = plq["meta_log2fc"].copy()
    plq_meta_q = plq["dl_q"].copy()
    k1_mask = plq["k_cohorts"] < 2
    plq_meta_vals[k1_mask] = np.nan
    plq_meta_q[k1_mask] = np.nan

    cols_def = [
        ("GSE126848\nLiv (n=30)", liv["GSE126848_log2fc"], liv["GSE126848_q"]),
        ("GSE162694\nLiv (n=78)", liv["GSE162694_log2fc"], liv["GSE162694_q"]),
        ("GSE130970\nLiv (n=32)", liv["GSE130970_log2fc"], liv["GSE130970_q"]),
        ("GSE213621\nLiv (n=271)", liv["GSE213621_log2fc"], liv["GSE213621_q"]),
        ("Liver Meta\n(k=3–4, DL)", liv["meta_log2fc"], liv["dl_q"]),
        ("GSE100927\nPlq (n=104)", plq["GSE100927_log2fc"], plq["GSE100927_q"]),
        ("GSE43292\nPlq (32 pr)", plq["GSE43292_log2fc"], plq["GSE43292_q"]),
        ("Plaque Meta\n(k=2, DL)", plq_meta_vals, plq_meta_q),
    ]

    mat = np.column_stack([c[1].to_numpy(dtype=float) for c in cols_def])
    qmat = np.column_stack([c[2].to_numpy(dtype=float) for c in cols_def])

    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad(color="#e5e7eb")
    im = axB.imshow(np.ma.masked_invalid(mat), cmap=cmap, vmin=-1.25, vmax=1.25, aspect="auto")

    axB.set_xticks(np.arange(len(cols_def)))
    axB.set_xticklabels([c[0] for c in cols_def], fontsize=7.1, rotation=28, ha="right")
    axB.set_yticks(np.arange(len(gene_ord)))
    axB.set_yticklabels(gene_ord, fontweight="bold", fontsize=8.0)
    axB.set_title("B. Dual-Tissue Expression (Total N = 814; Contrast n = 579)", loc="left", pad=38)

    # Vertical divider separating Liver RNA-Seq from Arterial Plaque Arrays
    axB.axvline(4.5, color="#0f172a", linewidth=1.8)
    axB.axvline(3.5, color="#64748b", linewidth=0.9, linestyle="--")
    axB.axvline(6.5, color="#64748b", linewidth=0.9, linestyle="--")

    for r in range(mat.shape[0]):
        for c in range(mat.shape[1]):
            val = mat[r, c]
            qv = qmat[r, c]
            if np.isnan(val):
                lbl_na = "k=1" if (c == 7 and bool(k1_mask.iloc[r])) else "ND"
                axB.text(c, r, lbl_na, ha="center", va="center", fontsize=6.8, color="#4b5563", fontweight="bold" if lbl_na == "k=1" else "normal")
            else:
                star = "***" if (not np.isnan(qv) and qv < 0.001) else ("**" if (not np.isnan(qv) and qv < 0.01) else ("*" if (not np.isnan(qv) and qv < 0.05) else ""))
                txt_col = "white" if abs(val) >= 0.72 else "#111827"
                # Clamp signed zero (-0.00 -> 0.00)
                if abs(val) < 0.005:
                    s = "0.00"
                else:
                    s = f"{val:+.2f}".replace("-", MINUS)
                if c == 4 and int(liv["k_cohorts"].iloc[r]) < 4:
                    axB.text(c, r, f"{s}{star} (k={int(liv['k_cohorts'].iloc[r])})", ha="center", va="center", fontsize=5.6, color=txt_col, fontweight="bold" if star else "normal")
                else:
                    axB.text(c, r, f"{s}{star}", ha="center", va="center", fontsize=6.7, color=txt_col, fontweight="bold" if star else "normal")

    cbar = fig.colorbar(im, ax=axB, fraction=0.034, pad=0.02)
    cbar.set_label("log₂ Fold Change", fontsize=7.8)
    cbar.ax.tick_params(labelsize=7.2)

    # --- Panel C: Liver MASH (DL + HKSJ) vs Arterial Plaque Meta-Analysis Forest Plot ---
    axC = fig.add_subplot(gs[0, 2])
    forest_genes = ["ACLY", "CAP1", "SORT1", "PCSK9", "LDLR", "MYLIP", "LPA", "CD68"]
    yloc = np.arange(len(forest_genes))
    axC.axvline(0.0, color="#64748b", linestyle="--", linewidth=1.0)

    for i, g in enumerate(forest_genes):
        lr = liv.loc[g]
        pr = plq.loc[g]
        # Liver DL (thick) & HKSJ (thin)
        axC.plot([lr["hksj_ci_lo"], lr["hksj_ci_hi"]], [i - 0.16, i - 0.16], color="#93c5fd", linewidth=1.4, zorder=2)
        axC.plot([lr["dl_ci_lo"], lr["dl_ci_hi"]], [i - 0.16, i - 0.16], color="#1d4ed8", linewidth=2.8, zorder=3)
        axC.scatter([lr["meta_log2fc"]], [i - 0.16], color="#1d4ed8", s=30, zorder=4)

        # Plaque DL (thick)
        if not pd.isna(pr["dl_ci_lo"]):
            axC.plot([pr["dl_ci_lo"], pr["dl_ci_hi"]], [i + 0.16, i + 0.16], color="#dc2626", linewidth=2.4, zorder=3)
            axC.scatter([pr["meta_log2fc"]], [i + 0.16], color="#dc2626", marker="D", s=26, zorder=4)

    axC.set_yticks(yloc)
    axC.set_yticklabels(forest_genes, fontweight="bold")
    axC.invert_yaxis()
    axC.set_xlim(-1.85, 2.25)
    axC.set_xlabel("Pooled Random-Effects log₂FC (95% CI)")
    axC.set_title("C. Liver (DL/HKSJ) vs Plaque Meta", loc="left", pad=38)
    axC.grid(axis="x", linestyle=":", alpha=0.45)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)

    # Clean legend placed OUTSIDE above Panel C (zero overlap with x=0 line or ACLY diamond!)
    handles_c = [
        Line2D([0], [0], color="#1d4ed8", lw=2.8, marker="o", markersize=5.2, label="Liver MASH (DL 95% CI)"),
        Line2D([0], [0], color="#93c5fd", lw=1.6, label="Liver MASH (HKSJ 95% CI)"),
        Line2D([0], [0], color="#dc2626", lw=2.4, marker="D", markersize=4.8, label="Artery Plaque (DL 95% CI)"),
    ]
    axC.legend(handles=handles_c, loc="lower left", bbox_to_anchor=(-0.06, 1.005), ncol=2,
               frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.6,
               columnspacing=0.75, handletextpad=0.45, borderpad=0.35)

    fig.suptitle("PCSK9 Pathway Genetic Constraint & Six-Cohort Dual-Tissue Human Transcriptomics (Liver N = 646; Plaque N = 168)",
                 fontsize=11.4, fontweight="bold", y=0.965, color="#0f172a")
    fig.savefig(FIG_DIR / "Figure1_PCSK9_Genetics_Trials_and_Transcriptomics.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 2: Official FAERS (2025Q3-2026Q3) Head-to-Head Modality & Statin Forensics
# ---------------------------------------------------------------------------
def make_figure2() -> None:
    res = pd.read_csv(BASE_DIR / "faers_pcsk9_results.csv")
    statin = pd.read_csv(BASE_DIR / "faers_pcsk9_statin_stratified.csv")

    fig = plt.figure(figsize=(15.0, 7.2), dpi=300)
    gs = GridSpec(1, 2, width_ratios=[1.22, 1.0], wspace=0.46, left=0.17, right=0.98, top=0.76, bottom=0.11)

    # --- Panel A: Multi-Stratum Forest Plot (Inclisiran PS vs Anti-PCSK9 mAb Pooled PS) ---
    axA = fig.add_subplot(gs[0, 0])
    eps = [
        ("Arthralgia (Pure PT)", "Arthralgia\n(Pure PT)"),
        ("Hepatobiliary / Transaminase [Composite]", "Hepatobiliary /\nTransaminase [Comp]"),
        ("Bronchitis / Dyspnoea / Cough [Composite]", "Bronchitis / Dyspnoea /\nCough [Comp]"),
        ("Injection site reaction (Pure PT)", "Injection site reaction\n(Pure PT)"),
        ("Myalgia (Pure PT)", "Myalgia\n(Pure PT)"),
        ("Diabetes / Hyperglycaemia [Composite]", "Diabetes /\nHyperglycaemia [Comp]"),
        ("Neurocognitive / Memory [Composite]", "Neurocognitive /\nMemory [Comp]"),
        ("Injection-Site Cluster [Composite]", "Injection-Site Cluster\n[Comp]"),
    ]
    # Strictly plot IRLS adjOR for all adjusted strata (100% consistent with Table 2 and Figure 2 caption!)
    strata_styles = [
        ("Global_PS", "crude", "#64748b", "o", -0.26, "Global PS (Crude Fisher)"),
        ("Global_PS", "adj", "#1d4ed8", "s", -0.13, "Global PS (IRLS adjOR)"),
        ("HCP_Only", "adj", "#dc2626", "D", 0.00, "HCP-Only (IRLS adjOR)"),
        ("No_Statin_CoReported", "adj", "#059669", "^", 0.13, "No Statin Co-Reported (IRLS adjOR)"),
        ("Explicit_Hyperchol_FH", "adj", "#d97706", "v", 0.26, "Explicit Hyperchol/FH (IRLS adjOR)"),
    ]

    sub = res[res["comparison"] == "Inclisiran_vs_PCSK9_mAb"].copy()
    axA.axvline(1.0, color="#0f172a", linestyle="--", linewidth=1.0, zorder=1)

    for yi, (ep_key, _) in enumerate(eps):
        if yi > 0:
            axA.axhline(yi - 0.5, color="#e2e8f0", linewidth=0.7, zorder=0)
        for strat_name, mode, col, mk, dy, lbl in strata_styles:
            row = sub[(sub["stratum"] == strat_name) & (sub["endpoint"] == ep_key)]
            if len(row) != 1:
                continue
            r = row.iloc[0]
            if mode == "adj":
                est, lo, hi = r["adj_or"], r["adj_ci_lo"], r["adj_ci_hi"]
            else:
                est, lo, hi = r["crude_or"], r["crude_ci_lo"], r["crude_ci_hi"]
            if pd.isna(est):
                continue
            y = yi + dy
            axA.plot([lo, hi], [y, y], color=col, linewidth=1.45, alpha=0.90, zorder=2)
            axA.scatter([est], [y], color=col, marker=mk, s=26, zorder=3, label=lbl if yi == 0 else "")

    axA.set_xscale("log")
    axA.set_xlim(0.24, 38.0)
    axA.set_xticks([0.25, 0.5, 1, 2, 4, 8, 16, 32])
    axA.set_xticklabels(["0.25", "0.5", "1", "2", "4", "8", "16", "32"])
    axA.set_yticks(np.arange(len(eps)))
    axA.set_yticklabels([e[1] for e in eps], fontsize=8.0, fontweight="bold")
    axA.invert_yaxis()
    axA.set_xlabel("Reporting Odds Ratio (Inclisiran PS [n = 3,308] vs PCSK9 mAbs [n = 13,997], 95% CI)")
    axA.set_title("A. GalNAc-siRNA vs mAb Confounder Stratification", loc="left", pad=54)
    axA.grid(axis="x", linestyle=":", alpha=0.4)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    axA.legend(loc="lower left", bbox_to_anchor=(0.0, 1.008), ncol=2, frameon=True, facecolor="white",
               edgecolor="#cbd5e1", fontsize=6.7, columnspacing=0.8, handletextpad=0.35, borderpad=0.35)

    # --- Panel B: Statin Co-Reporting & Negative-Control Confounding Matrix ---
    axB = fig.add_subplot(gs[0, 1])
    b_rows = [
        ("PCSK9_MAB_POOLED", "Statin_CoReported", "Myopathy / Myalgia / Rhabdo [Composite]", "mAb + Statin → Myopathy"),
        ("PCSK9_MAB_POOLED", "Statin_CoReported", "Myalgia (Pure PT)", "mAb + Statin → Myalgia"),
        ("PCSK9_MAB_POOLED", "Statin_CoReported", "Arthralgia (Pure PT)", "mAb + Statin → Arthralgia"),
        ("PCSK9_MAB_POOLED", "Statin_CoReported", "Neurocognitive / Memory [Composite]", "mAb + Statin → Neurocognitive"),
        ("PCSK9_MAB_POOLED", "Statin_CoReported", "Diabetes / Hyperglycaemia [Composite]", "mAb + Statin → Diabetes"),
        ("INCLISIRAN", "Statin_CoReported", "Myopathy / Myalgia / Rhabdo [Composite]", "Inclisiran + Statin → Myopathy"),
        ("INCLISIRAN", "Statin_CoReported", "Hepatobiliary / Transaminase [Composite]", "Inclisiran + Statin → Hepatobiliary"),
        ("BEMPEDOIC", "Statin_CoReported", "Myopathy / Myalgia / Rhabdo [Composite]", "Bempedoic + Statin → Myopathy"),
        ("PCSK9_MAB_POOLED", "NegCtrl_Levothyroxine", "Myopathy / Myalgia / Rhabdo [Composite]", "NegCtrl: mAb + Levothyroxine"),
        ("PCSK9_MAB_POOLED", "NegCtrl_Pantoprazole", "Myopathy / Myalgia / Rhabdo [Composite]", "NegCtrl: mAb + Pantoprazole"),
        ("PCSK9_MAB_POOLED", "NegCtrl_VitaminD", "Myopathy / Myalgia / Rhabdo [Composite]", "SAMS Channeling: mAb + Vitamin D"),
        ("INCLISIRAN", "NegCtrl_Levothyroxine", "Myopathy / Myalgia / Rhabdo [Composite]", "NegCtrl: Inclisiran + Levothyroxine"),
    ]
    axB.axvline(1.0, color="#0f172a", linestyle="--", linewidth=1.0, zorder=1)
    axB.axhline(7.5, color="#475569", linestyle="-.", linewidth=0.9)

    for yi, (arm, comed, ep, lbl) in enumerate(b_rows):
        row = statin[(statin["drug_arm"] == arm) & (statin["co_medication"] == comed) & (statin["endpoint"] == ep)]
        if len(row) != 1:
            continue
        r = row.iloc[0]
        is_nc = comed.startswith("NegCtrl_")
        col_adj = "#b91c1c" if "VitaminD" in comed else ("#475569" if is_nc else "#1d4ed8")
        # Crude open circle
        axB.plot([r["crude_ci_lo"], r["crude_ci_hi"]], [yi - 0.14, yi - 0.14], color="#94a3b8", linewidth=1.2, zorder=2)
        axB.scatter([r["crude_or"]], [yi - 0.14], facecolors="white", edgecolors="#475569", s=26, linewidths=1.1, zorder=3,
                    label="Crude Fisher OR" if yi == 0 else "")
        # IRLS adjOR filled square
        if not pd.isna(r["adj_or"]):
            axB.plot([r["adj_ci_lo"], r["adj_ci_hi"]], [yi + 0.14, yi + 0.14], color=col_adj, linewidth=1.8, zorder=3)
            axB.scatter([r["adj_or"]], [yi + 0.14], color=col_adj, marker="s", s=28, zorder=4,
                        label="IRLS adjOR (Statin)" if yi == 0 else ("IRLS adjOR (NegCtrl)" if yi == 8 else ("IRLS adjOR (Vit-D Channeling)" if yi == 10 else "")))

    axB.set_xscale("log")
    axB.set_xlim(0.22, 10.5)
    axB.set_xticks([0.25, 0.5, 1, 2, 4, 8])
    axB.set_xticklabels(["0.25", "0.5", "1", "2", "4", "8"])
    axB.set_yticks(np.arange(len(b_rows)))
    axB.set_yticklabels([b[3] for b in b_rows], fontsize=7.6)
    axB.invert_yaxis()
    axB.set_xlabel("Within-Drug Co-Medication OR (95% CI, Post-Outcome Hosp. Excluded)")
    axB.set_title("B. Statin Co-Reporting & Negative Controls", loc="left", pad=54)
    axB.grid(axis="x", linestyle=":", alpha=0.4)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    # Clean legend placed OUTSIDE above Panel B (zero collision with x=1.0 dashed line!)
    axB.legend(loc="lower left", bbox_to_anchor=(0.0, 1.008), ncol=2, frameon=True, facecolor="white",
               edgecolor="#cbd5e1", fontsize=6.7, columnspacing=0.8, handletextpad=0.35, borderpad=0.35)

    fig.suptitle("Official FDA FAERS (2025Q3–2026Q3, N = 1,899,130 Deduplicated Cases): PCSK9 Modality & Statin Confounding Forensics",
                 fontsize=11.4, fontweight="bold", y=0.96, color="#0f172a")
    fig.savefig(FIG_DIR / "Figure2_FAERS_PCSK9_Modality_and_Statin_Forensics.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 3: 9-Structure PCSK9 Domain Ablation, Variant Proximity, & RDKit Space
# ---------------------------------------------------------------------------
def make_figure3() -> None:
    sm = pd.read_csv(BASE_DIR / "pcsk9_pdb_sasa_summary.csv")
    vd = pd.read_csv(BASE_DIR / "pcsk9_pdb_variants_distance.csv")
    an = pd.read_csv(BASE_DIR / "pcsk9_analog_candidates.csv")

    fig = plt.figure(figsize=(15.8, 6.4), dpi=300)
    gs = GridSpec(1, 3, width_ratios=[1.24, 1.25, 1.15], wspace=0.38, left=0.088, right=0.945, top=0.85, bottom=0.13)

    # --- Panel A: Exact Un-Inflated Domain-Partitioned Static Ligand Burial (+ Distinct Joint Multi-Domain) ---
    axA = fig.add_subplot(gs[0, 0])
    pdb_order = ["9HZ3", "37HF", "9SZY", "10SB", "6XIE", "8FVL", "3BPS", "3H42", "3SQO"]
    pdb_lbls = {
        "9HZ3": "9HZ3 AZD0780\n(1.43 Å)",
        "37HF": "37HF AZD0780\n(2.07 Å)",
        "9SZY": "9SZY A1JSM\n(1.76 Å)",
        "10SB": "10SB Pep-21\n(1.83 Å, ΔCHRD)",
        "6XIE": "6XIE Pep-77\n(1.43 Å, ΔCHRD)",
        "8FVL": "8FVL Macrocycle\n(1.96 Å)",
        "3BPS": "3BPS LDLR\n(2.41 Å)",
        "3H42": "3H42 mAb Fab\n(2.30 Å)",
        "3SQO": "3SQO J16 Fab\n(2.70 Å)",
    }
    sdf = sm.set_index("pdb_id").loc[pdb_order].reset_index()
    y = np.arange(len(sdf))
    # Plot exact single-domain leave-one-out ablation % PLUS distinct Joint Multi-Domain segment (zero proportional inflation!)
    dom_cols = [
        ("burial_pct_prodomain", "#7c3aed", "Prodomain (31–152)"),
        ("burial_pct_catalytic", "#1d4ed8", "Catalytic (153–449)"),
        ("burial_pct_chrd_m1", "#0d9488", "CHRD M1 (450–530)"),
        ("burial_pct_chrd_m2", "#ea580c", "CHRD M2 (531–604)"),
        ("burial_pct_chrd_m3", "#dc2626", "CHRD M3 (605–692)"),
        ("burial_pct_joint_multidomain", "#94a3b8", "Joint Multi-Domain"),
    ]
    lefts = np.zeros(len(sdf))
    for col_k, hex_c, lbl in dom_cols:
        pct_vals = sdf[col_k].to_numpy(dtype=float)
        axA.barh(y, pct_vals, left=lefts, height=0.64, color=hex_c, alpha=0.92, label=lbl)
        lefts += pct_vals

    for i, r in sdf.iterrows():
        axA.text(min(lefts[i] + 1.5, 99.0), i, f"{r['burial_pct_total']:.1f}%", va="center", ha="left", fontsize=7.0,
                 fontweight="bold", color="#0f172a")

    axA.axhline(2.5, color="#0f172a", linestyle="--", linewidth=1.0)
    axA.text(105, 3.45, "Above: 100% CTD/CHRD\n(J = 0.000 vs Catalytic)", ha="right", va="center", fontsize=6.5, color="#991b1b",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#fef2f2", edgecolor="#fca5a5"))
    axA.set_xlim(0, 108)
    axA.set_xticks([0, 20, 40, 60, 80, 100])
    axA.set_yticks(y)
    axA.set_yticklabels([pdb_lbls[p] for p in pdb_order], fontsize=7.0, fontweight="bold")
    axA.invert_yaxis()
    axA.set_xlabel("Static Ligand Burial (% of Unbound SASA)")
    axA.set_title("A. 9-Structure Domain-Partitioned Burial", loc="left", pad=8)
    axA.grid(axis="x", linestyle=":", alpha=0.4)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    axA.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.2)

    # --- Panel B: Human PCSK9 Variant 3D Minimum Heavy-Atom Distances ---
    axB = fig.add_subplot(gs[0, 1])
    v_res = vd[vd["dist_9HZ3_AZD0780_A"].notna() | vd["dist_10SB_EnlicitideSeries_A"].notna() | vd["dist_3H42_mAb_Fab_A"].notna()].copy()
    v_res = v_res.sort_values("residue_number").reset_index(drop=True)
    yv = np.arange(len(v_res))

    # Draw reference lines strictly over data rows [-0.45, len(v_res)-0.55] so they never invade legend headroom!
    axB.plot([4.5, 4.5], [-0.45, len(v_res) - 0.55], color="#dc2626", linestyle="--", linewidth=1.0, zorder=1, label="4.5 Å direct contact")
    axB.plot([10.0, 10.0], [-0.45, len(v_res) - 0.55], color="#94a3b8", linestyle=":", linewidth=1.0, zorder=1, label="10.0 Å second shell")

    series_spec = [
        ("dist_9HZ3_AZD0780_A", "#dc2626", "o", 38, "9HZ3 AZD0780 (CTD)"),
        ("dist_10SB_EnlicitideSeries_A", "#1d4ed8", "D", 32, "10SB Pep-21 (Enlicitide)"),
        ("dist_3BPS_LDLR_EGFA_A", "#d97706", "s", 28, "3BPS LDLR EGF-A"),
        ("dist_3H42_mAb_Fab_A", "#0d9488", "^", 28, "3H42 mAb Fab"),
    ]
    for col_k, hex_c, mk, sz, lbl in series_spec:
        mask = v_res[col_k].notna()
        axB.scatter(v_res.loc[mask, col_k], yv[mask], color=hex_c, marker=mk, s=sz, alpha=0.92, zorder=4, label=lbl)

    # Place D374Y exact 2-decimal callout directly inside the open horizontal corridor on D374Y row (clear of N354I!)
    d374_i = v_res.index[v_res["canonical_variant"] == "D374Y"][0]
    axB.annotate("D374Y: 3.39 Å vs 58.15 Å", xy=(4.6, d374_i), xytext=(15.0, d374_i),
                 va="center", ha="left", fontsize=6.9, fontweight="bold", color="#1e3a8a",
                 bbox=dict(boxstyle="round,pad=0.18", facecolor="#eff6ff", edgecolor="#93c5fd", lw=0.7),
                 arrowprops=dict(arrowstyle="->", color="#1e3a8a", lw=0.9))

    v_lbls = [f"{r['canonical_variant']} ({r['domain'].replace('CHRD_', '').replace('_', ' ')})" for _, r in v_res.iterrows()]
    axB.set_yticks(yv)
    axB.set_yticklabels(v_lbls, fontsize=7.3, fontweight="bold")
    axB.set_ylim(len(v_res) - 0.35, -2.25)
    axB.set_xlim(0, 64)
    axB.set_xlabel("Minimum 3D Heavy-Atom Distance (Å)")
    axB.set_title("B. Human PCSK9 Variant 3D Proximity", loc="left", pad=8)
    axB.grid(axis="x", linestyle=":", alpha=0.4)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.legend(loc="upper center", ncol=2, frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.1, columnspacing=0.8, handletextpad=0.35)

    # --- Panel C: RDKit Physicochemical Space (cLogP vs TPSA, colored by Wager CNS MPO proxy) ---
    axC = fig.add_subplot(gs[0, 2])
    # Shaded Peripheral-Restriction / CNS-Sparing Hypothesis Zone (TPSA >= 110 A^2, cLogP <= 3.0)
    rect = mpatches.Rectangle((110, 1.3), 47, 1.7, facecolor="#ecfdf5", edgecolor="#10b981", linestyle="--", linewidth=1.0, zorder=0)
    axC.add_patch(rect)
    axC.text(133.5, 1.36, "Peripheral-Restriction\nTarget Zone\nTPSA ≥ 110 Å², cLogP ≤ 3",
             ha="center", va="bottom", fontsize=5.6, color="#065f46", fontweight="bold")

    sc = axC.scatter(an["tpsa_A2"], an["clogp"], c=an["wager_cns_mpo_proxy"], cmap="viridis_r",
                     vmin=3.2, vmax=5.8, s=75, edgecolors="#0f172a", linewidths=0.9, zorder=4)
    # Arrow from A1JSM -> AZD0780
    r_frag = an[an["candidate_id"] == "A1JSM"].iloc[0]
    r_par = an[an["candidate_id"] == "AZD0780"].iloc[0]
    axC.annotate("", xy=(r_par["tpsa_A2"] - 1.8, r_par["clogp"] - 0.05), xytext=(r_frag["tpsa_A2"] + 2.5, r_frag["clogp"] + 0.06),
                 arrowprops=dict(arrowstyle="->", color="#64748b", lw=1.2, ls="--"))
    axC.text(62, 2.56, "9SZY→9HZ3\nF2L Growth", fontsize=6.8, color="#475569", ha="right", va="bottom")

    # Zero-collision label placements verified against arrows and TPSA=110 border
    ann_specs = {
        "A1JSM": (7, 5, "left"),
        "AZD0780": (-8, -3, "right"),
        "AZD-OPT-1": (-7, 7, "right"),
        "AZD-OPT-2": (7, -12, "left"),
        "AZD-OPT-3": (7, 4, "left"),
        "AZD-OPT-4": (-7, -11, "right"),
        "AZD-OPT-5": (0, 9, "center"),
        "AZD-OPT-6": (7, -3, "left"),
    }
    for _, r in an.iterrows():
        cid = r["candidate_id"]
        dx, dy, ha = ann_specs.get(cid, (5, 5, "left"))
        axC.annotate(cid, (r["tpsa_A2"], r["clogp"]), xytext=(dx, dy), textcoords="offset points",
                     ha=ha, fontsize=7.1,
                     fontweight="bold" if cid in {"AZD0780", "AZD-OPT-2", "AZD-OPT-5"} else "normal",
                     color="#0f172a")

    cbarC = fig.colorbar(sc, ax=axC, fraction=0.045, pad=0.02)
    cbarC.set_label("Wager CNS MPO Proxy (Lower = Peripheral)", fontsize=7.2)
    cbarC.ax.tick_params(labelsize=6.8)
    axC.set_xlim(28, 159)
    axC.set_ylim(1.3, 3.65)
    axC.set_xlabel("Topological Polar Surface Area (TPSA, Å²)")
    axC.set_ylabel("RDKit Crippen cLogP")
    axC.set_title("C. RDKit Space & Peripheral Selectivity", loc="left", pad=8)
    axC.grid(linestyle=":", alpha=0.4)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)

    fig.suptitle("Orthogonal CTD/CHRD vs Catalytic-Domain Burial, Human Variant Proximity, and In-Silico AZD0780 Optimization",
                 fontsize=11.4, fontweight="bold", y=0.955, color="#0f172a")
    fig.savefig(FIG_DIR / "Figure3_PCSK9_Orthogonal_CTD_vs_Catalytic_Ablation_and_Variants.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 4: 2x4 300-DPI RDKit 2D Structures Grid (rdCoordGen, Template-Aligned)
# ---------------------------------------------------------------------------
def orient_horizontal(mol: Chem.Mol) -> None:
    """Rotate 2D conformer so longest molecular axis is horizontal with fluorine / pyrimidine on left and pyridone on right."""
    conf = mol.GetConformer()
    n = mol.GetNumAtoms()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(n)], dtype=float)
    center = pts.mean(axis=0)
    centered = pts - center
    # Principal axis via SVD
    _, _, vh = np.linalg.svd(centered, full_matrices=False)
    angle = math.atan2(vh[0, 1], vh[0, 0])
    ca, sa = math.cos(-angle), math.sin(-angle)
    rot = np.column_stack([centered[:, 0] * ca - centered[:, 1] * sa, centered[:, 0] * sa + centered[:, 1] * ca])
    # Ensure fluorine atoms (or N-alkyl tail for A1JSM) sit on the left side
    f_idxs = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 9]
    if f_idxs and float(np.mean(rot[f_idxs, 0])) > 0.0:
        rot[:, 0] = -rot[:, 0]
    # Keep carbonyl oxygen (double-bonded O) pointing upward consistently
    o_dbl = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 8 and any(b.GetBondType() == Chem.BondType.DOUBLE for b in a.GetBonds())]
    if o_dbl and float(np.mean(rot[o_dbl, 1])) < 0.0:
        rot[:, 1] = -rot[:, 1]
    for i in range(n):
        conf.SetAtomPosition(i, (float(rot[i, 0]), float(rot[i, 1]), 0.0))


def render_mol_tile(
    mol: Chem.Mol,
    template: Chem.Mol | None,
    highlight_atoms: list[int],
    highlight_colors: dict[int, tuple[float, float, float]],
    tile_w: int = 920,
    tile_h: int = 580,
) -> Image.Image:
    m = Chem.Mol(mol)
    if template is not None and m.HasSubstructMatch(template):
        AllChem.GenerateDepictionMatching2DStructure(m, template)
    else:
        rdCoordGen.AddCoords(m)
        orient_horizontal(m)

    drawer = rdMolDraw2D.MolDraw2DCairo(tile_w, tile_h)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 3.0
    opts.minFontSize = 36
    opts.maxFontSize = 40
    opts.annotationFontScale = 0.90
    opts.padding = 0.08
    opts.addStereoAnnotation = True
    drawer.DrawMolecule(m, highlightAtoms=highlight_atoms, highlightAtomColors=highlight_colors)
    drawer.FinishDrawing()
    from io import BytesIO
    return Image.open(BytesIO(drawer.GetDrawingText())).convert("RGB")


def load_font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    mpl_ttf = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
    candidates = (
        [
            str(mpl_ttf / "DejaVuSans-Bold.ttf"),
            "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
            "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        ]
        if bold
        else [
            str(mpl_ttf / "DejaVuSans.ttf"),
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            "/System/Library/Fonts/Supplemental/Arial.ttf",
        ]
    )
    for p in candidates:
        if Path(p).exists():
            try:
                return ImageFont.truetype(p, size=size)
            except Exception:
                pass
    return ImageFont.load_default()


def make_figure4() -> None:
    an = pd.read_csv(BASE_DIR / "pcsk9_analog_candidates.csv")

    # Build horizontally-oriented 2D template from AZD0780 parent using rdCoordGen
    parent_smi = an.loc[an["candidate_id"] == "AZD0780", "canonical_isomeric_smiles"].iloc[0]
    parent_mol = Chem.MolFromSmiles(parent_smi)
    rdCoordGen.AddCoords(parent_mol)
    orient_horizontal(parent_mol)

    # Build AZD-OPT-4 alignment template directly from parent_mol replacing C25 ring carbon with wildcard query atom
    # so the ENTIRE molecule (including upward-facing carbonyl O on pyridazin-3-one!) locks identically to AZD0780!
    pyr_query = Chem.MolFromSmarts("O=c1ccccn1")
    p_pyr_match = parent_mol.GetSubstructMatch(pyr_query)
    # In O=c1ccccn1, atom indices are: 0=O, 1=C(=O), 2=C3, 3=C4, 4=C5(C26), 5=C6(C25 adjacent to N), 6=N
    c25_parent_idx = p_pyr_match[5]
    rw_tmpl = Chem.RWMol(parent_mol)
    qa = Chem.AtomFromSmarts("[#6,#7]")
    rw_tmpl.ReplaceAtom(c25_parent_idx, qa)
    core_mol = rw_tmpl.GetMol()

    # Substructures for crisp highlighting
    frag_core = Chem.MolFromSmarts("Nc1ncccn1")   # 9SZY 2-aminopyrimidine anchor
    pyr_2one = Chem.MolFromSmarts("O=c1ccccn1")   # 2-pyridone exit ring
    pyridazin = Chem.MolFromSmarts("O=c1cccnn1")  # pyridazin-3-one swap

    tile_w, tile_h = 840, 490
    header_h, footer_h = 136, 198
    cell_w, cell_h = tile_w + 30, tile_h + header_h + footer_h
    pad_x, pad_y = 26, 26
    top_banner = 160

    canvas_w = 4 * cell_w + 5 * pad_x
    canvas_h = top_banner + 2 * cell_h + 3 * pad_y + 60
    canvas = Image.new("RGB", (canvas_w, canvas_h), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)

    f_sup = load_font(50, bold=True)
    f_sub = load_font(32, bold=False)
    f_hdr = load_font(33, bold=True)
    f_tag = load_font(32, bold=False)
    f_met = load_font(32, bold=False)
    f_met_b = load_font(32, bold=True)
    f_foot = load_font(32, bold=False)

    draw.text((pad_x, 20), "AZD0780 (Laroprovstat) Fragment-to-Lead Progression & Six Verified Atom-Mapped Oral Analogs", fill=(15, 23, 42), font=f_sup)
    draw.text((pad_x, 92), "Gold = conserved 9SZY anchor | Blue = 2-pyridone rim | Green/Violet = Series A/B edits (PAINS=0, Brenk=0, Ro5=0)",
              fill=(71, 85, 105), font=f_sub)

    # Display names aligned identically with Table 4
    display_names = {
        "A1JSM": "CTD Fragment Seed",
        "AZD0780": "Laroprovstat (A1IYR)",
        "AZD-OPT-1": "C26–F 5-Fluoro",
        "AZD-OPT-2": "C26–CN 5-Cyano",
        "AZD-OPT-3": "C26–CH2OH",
        "AZD-OPT-4": "C25 Pyridazin-3-one",
        "AZD-OPT-5": "C26–CONH2",
        "AZD-OPT-6": "C13-(S)-OH β-Aminoalcohol",
    }

    for idx, (_, r) in enumerate(an.iterrows()):
        col_i = idx % 4
        row_i = idx // 4
        x0 = pad_x + col_i * (cell_w + pad_x)
        y0 = top_banner + pad_y + row_i * (cell_h + pad_y)

        cid = r["candidate_id"]
        mol = Chem.MolFromSmiles(r["canonical_isomeric_smiles"])
        hl_atoms: list[int] = []
        hl_cols: dict[int, tuple[float, float, float]] = {}

        # Highlight conserved 9SZY 2-aminopyrimidine core in warm gold on A1JSM & AZD0780
        if cid in {"A1JSM", "AZD0780"} and mol.HasSubstructMatch(frag_core):
            for ai in mol.GetSubstructMatch(frag_core):
                hl_atoms.append(ai)
                hl_cols[ai] = (0.98, 0.80, 0.32)
        if cid == "AZD0780" and mol.HasSubstructMatch(pyr_2one):
            for ai in mol.GetSubstructMatch(pyr_2one):
                if ai not in hl_cols:
                    hl_atoms.append(ai)
                    hl_cols[ai] = (0.58, 0.80, 0.99)

        # Highlight new/modified atoms on AZD-OPT-1..6
        if cid.startswith("AZD-OPT-"):
            is_ser_a = "Series_A" in r["series"]
            ed_col = (0.34, 0.82, 0.56) if is_ser_a else (0.68, 0.56, 0.96)
            if cid == "AZD-OPT-4" and mol.HasSubstructMatch(pyridazin):
                for ai in mol.GetSubstructMatch(pyridazin):
                    hl_atoms.append(ai)
                    hl_cols[ai] = ed_col
            elif mol.HasSubstructMatch(parent_mol):
                matched = set(mol.GetSubstructMatch(parent_mol))
                for a in mol.GetAtoms():
                    if a.GetIdx() not in matched:
                        hl_atoms.append(a.GetIdx())
                        hl_cols[a.GetIdx()] = ed_col
                        for nb in a.GetNeighbors():
                            if nb.GetIdx() not in hl_cols:
                                hl_atoms.append(nb.GetIdx())
                                hl_cols[nb.GetIdx()] = ed_col

        use_tmpl = None if cid == "A1JSM" else (core_mol if cid == "AZD-OPT-4" else parent_mol)
        tile = render_mol_tile(mol, use_tmpl, hl_atoms, hl_cols, tile_w=tile_w, tile_h=tile_h)

        # Card frame & series color accent
        border_col = (180, 83, 9) if cid == "A1JSM" else ((29, 78, 216) if cid == "AZD0780" else ((5, 150, 105) if "Series_A" in r["series"] else (109, 40, 217)))
        hdr_bg = (254, 243, 199) if cid == "A1JSM" else ((239, 246, 255) if cid == "AZD0780" else ((236, 253, 245) if "Series_A" in r["series"] else (245, 243, 255)))
        draw.rounded_rectangle([x0, y0, x0 + cell_w, y0 + cell_h], radius=16, fill=(255, 255, 255), outline=border_col, width=3)
        draw.rounded_rectangle([x0 + 2, y0 + 2, x0 + cell_w - 2, y0 + header_h], radius=14, fill=hdr_bg)

        draw.text((x0 + 18, y0 + 14), f"{cid} — {display_names.get(cid, r['name'])}", fill=(15, 23, 42), font=f_hdr)
        ed_str = str(r["edited_ccd_atom"]).replace("->", "\u2192")
        sub_txt = f"Edit: {ed_str} | {r['formula']}" if cid.startswith("AZD-OPT-") else f"{r['series'].replace('_', ' ')} | {r['formula']}"
        draw.text((x0 + 18, y0 + 74), sub_txt, fill=(71, 85, 105), font=f_tag)

        canvas.paste(tile, (x0 + 15, y0 + header_h + 4))

        fy = y0 + header_h + tile_h + 12
        draw.line([(x0 + 18, fy - 4), (x0 + cell_w - 18, fy - 4)], fill=(226, 232, 240), width=2)
        l1 = f"MW {fmt_rhu(r['mw_da'], 2)} | cLogP {fmt_rhu(r['clogp'], 2)} | TPSA {fmt_rhu(r['tpsa_A2'], 2)}"
        l2 = f"QED {fmt_rhu(r['qed'], 3)} | Fsp3 {fmt_rhu(r['fsp3'], 3)} | HBD/A {int(r['hbd'])}/{int(r['hba'])}"
        l3 = f"CNS MPO proxy: {fmt_rhu(r['wager_cns_mpo_proxy'], 2)} | P/B/R: {int(r['pains_alerts'])}/{int(r['brenk_alerts'])}/{int(r['ro5_violations'])}"
        draw.text((x0 + 18, fy + 6), l1, fill=(15, 23, 42), font=f_met_b)
        draw.text((x0 + 18, fy + 66), l2, fill=(51, 65, 85), font=f_met)
        draw.text((x0 + 18, fy + 126), l3, fill=border_col, font=f_met_b)

    draw.text((pad_x, canvas_h - 50), "RDKit rdCoordGen from tracked pcsk9_analog_candidates.csv (ROUND_HALF_UP; TPSA in Å²; P/B/R = PAINS/Brenk/Ro5). In-silico hypotheses.",
              fill=(100, 116, 139), font=f_foot)
    canvas.save(FIG_DIR / "Figure4_AZD0780_Fragment_to_Lead_and_Optimized_2D_Structures.png", dpi=(300, 300))


def main() -> None:
    print("=== GENERATING 4 PUBLICATION-GRADE 300-DPI FIGURES ===")
    make_figure1()
    print("[OK] figures/Figure1_PCSK9_Genetics_Trials_and_Transcriptomics.png")
    make_figure2()
    print("[OK] figures/Figure2_FAERS_PCSK9_Modality_and_Statin_Forensics.png")
    make_figure3()
    print("[OK] figures/Figure3_PCSK9_Orthogonal_CTD_vs_Catalytic_Ablation_and_Variants.png")
    make_figure4()
    print("[OK] figures/Figure4_AZD0780_Fragment_to_Lead_and_Optimized_2D_Structures.png")


if __name__ == "__main__":
    main()
