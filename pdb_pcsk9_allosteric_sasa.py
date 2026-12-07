"""Pillar 3: Unified 9-Structure 2008-2026 PCSK9 160-Point Shrake-Rupley SASA, Domain-Partitioned Ablation,
Fragment-to-Lead (9SZY -> 9HZ3/37HF) Growth Forensics, and Human Variant 3D Proximity Atlas.

Live-fetches mmCIF coordinates directly from RCSB PDB for 9 PCSK9 complexes spanning all therapeutic modalities:
- CTD/CHRD Allosteric Small-Molecule Class (2026):
    9HZ3 (1.432 A, AZD0780 / laroprovstat A1IYR; PMID 42137960)
    9SZY (1.759 A, CTD fragment seed A1JSM; PMID 42137960)
    37HF (2.072 A, full-length PCSK9 holo A+B [A1IYR] & apo C+D in same ASU; bioRxiv 10.64898/2026.08.03.742480)
- Catalytic-Domain Oral Macrocyclic Peptide Interface:
    10SB (1.828 A, Merck enlicitide-series cyclic peptide 21; PMID 42201324)
    6XIE (1.430 A, Merck cyclic peptide 77; PMID 33170686)
    8FVL (1.961 A, full-length PCSK9 macrocyclic peptide inhibitor; PMID 39437016)
- Catalytic-Domain Physiological & Biologic Interfaces:
    3BPS (2.410 A, PCSK9 + LDLR EGF-A domain; PMID 18250299)
    3H42 (2.300 A, PCSK9 + LDLR-competitive mAb Fab; PMID 19443683)
    3SQO (2.700 A, PCSK9 + J16 mAb Fab; PMID 22019884)

Computes:
1. Unified static 160-point Fibonacci-sphere Shrake-Rupley SASA (1.40 A water probe, heavy atoms only,
   excluding waters, ions, and crystallization buffers).
2. Domain-partitioned coordinate ablation across disulfide-defined PCSK9 domains:
   Prodomain (31-152), Catalytic (153-449), CHRD M1 (450-530), CHRD M2 (531-604), CHRD M3 (605-692),
   plus crystal-packing ASU ablation in 37HF (biological monomer A+B vs full ASU A+B+C+D).
3. Pairwise contact-residue (<=4.5 A) Jaccard overlap matrix across all 9 structures.
4. Atom-resolved SASA for A1IYR (9HZ3 & 37HF) and A1JSM (9SZY), identifying conserved buried core vs solvent-exposed exit vectors.
5. Structural Ca RMSD between 9HZ3 and 37HF holo (B) and apo (D) CHRD pockets, plus resolution/missing-loop/B-factor disclosure.
6. Minimum 3D heavy-atom distances from all 15 allele-specific curated human PCSK9 variants to AZD0780, 10SB peptide, LDLR EGF-A, and mAb Fabs.

Tracked CSV outputs:
- pcsk9_pdb_sasa_summary.csv
- pcsk9_pdb_atom_sasa.csv
- pcsk9_pdb_pocket_contacts.csv
- pcsk9_pdb_variants_distance.csv
"""

from __future__ import annotations

import math
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from Bio.PDB import Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.MMCIFParser import MMCIFParser

BASE_DIR = Path(__file__).resolve().parent
PDB_DIR = BASE_DIR / ".cache" / "pdb"
PDB_DIR.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "PCSK9OralAllostericAtlas/1.0 (academic)"})

VDW_RADII: dict[str, float] = {
    "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "P": 1.80,
    "S": 1.80, "CL": 1.75, "BR": 1.85, "I": 1.98, "B": 1.92, "SE": 1.90,
}

# Disulfide-verified PCSK9 structural domains (UniProt Q8NBP7 / 9HZ3 _struct_conn)
DOMAIN_RANGES: list[tuple[str, int, int]] = [
    ("Prodomain", 31, 152),
    ("Catalytic", 153, 449),
    ("CHRD_M1", 450, 530),
    ("CHRD_M2", 531, 604),
    ("CHRD_M3", 605, 692),
]

STRUCTURES: list[dict[str, Any]] = [
    {
        "pdb_id": "9HZ3", "modality": "Oral_SmallMol_CTD", "ligand_label": "AZD0780 (Laroprovstat, A1IYR)",
        "resolution_A": 1.432, "release_date": "2026-05-27", "pmid_or_doi": "PMID:42137960",
        "pcsk9_chains": ["A", "B"], "lig_mode": "het", "lig_chain": "B", "lig_resname": "A1IYR", "lig_resseq": 801,
        "extra_asu_chains": [],
    },
    {
        "pdb_id": "9SZY", "modality": "CTD_Fragment_Seed", "ligand_label": "CTD Fragment Seed (A1JSM)",
        "resolution_A": 1.759, "release_date": "2026-05-27", "pmid_or_doi": "PMID:42137960",
        "pcsk9_chains": ["A", "B"], "lig_mode": "het", "lig_chain": "B", "lig_resname": "A1JSM", "lig_resseq": 701,
        "extra_asu_chains": [],
    },
    {
        "pdb_id": "37HF", "modality": "Oral_SmallMol_CTD", "ligand_label": "AZD0780 (Laroprovstat, A1IYR, DeepOrigin)",
        "resolution_A": 2.072, "release_date": "2026-08-12", "pmid_or_doi": "10.64898/2026.08.03.742480",
        "pcsk9_chains": ["A", "B"], "lig_mode": "het", "lig_chain": "B", "lig_resname": "A1IYR", "lig_resseq": 1502,
        "extra_asu_chains": ["C", "D"],
    },
    {
        "pdb_id": "10SB", "modality": "Oral_Macrocycle_Catalytic", "ligand_label": "Enlicitide-Series Cyclic Peptide 21 (Chain D)",
        "resolution_A": 1.828, "release_date": "2026-06-03", "pmid_or_doi": "PMID:42201324",
        "pcsk9_chains": ["A", "B"], "lig_mode": "chain", "lig_chains": ["D"],
        "extra_asu_chains": [],
    },
    {
        "pdb_id": "6XIE", "modality": "Macrocycle_Catalytic", "ligand_label": "Merck Cyclic Peptide 77 (Chain I)",
        "resolution_A": 1.430, "release_date": "2020-11-18", "pmid_or_doi": "PMID:33170686",
        "pcsk9_chains": ["A", "B"], "lig_mode": "chain", "lig_chains": ["I"],
        "extra_asu_chains": [],
    },
    {
        "pdb_id": "8FVL", "modality": "Macrocycle_Catalytic", "ligand_label": "Macrocyclic Peptide Inhibitor (Chain L)",
        "resolution_A": 1.961, "release_date": "2024-10-16", "pmid_or_doi": "PMID:39437016",
        "pcsk9_chains": ["A", "B"], "lig_mode": "chain", "lig_chains": ["L"],
        "extra_asu_chains": [],
    },
    {
        "pdb_id": "3BPS", "modality": "Physiological_LDLR", "ligand_label": "LDLR EGF-A Domain (Chain E)",
        "resolution_A": 2.410, "release_date": "2008-02-12", "pmid_or_doi": "PMID:18250299",
        "pcsk9_chains": ["P", "A"], "lig_mode": "chain", "lig_chains": ["E"],
        "extra_asu_chains": [],
    },
    {
        "pdb_id": "3H42", "modality": "Biologic_mAb_Fab", "ligand_label": "LDLR-Competitive mAb Fab (Chains H+L)",
        "resolution_A": 2.300, "release_date": "2009-05-05", "pmid_or_doi": "PMID:19443683",
        "pcsk9_chains": ["A", "B"], "lig_mode": "chain", "lig_chains": ["H", "L"],
        "extra_asu_chains": [],
    },
    {
        "pdb_id": "3SQO", "modality": "Biologic_mAb_Fab", "ligand_label": "J16 Anti-PCSK9 mAb Fab (Chains H+L)",
        "resolution_A": 2.700, "release_date": "2012-05-16", "pmid_or_doi": "PMID:22019884",
        "pcsk9_chains": ["P", "A"], "lig_mode": "chain", "lig_chains": ["H", "L"],
        "extra_asu_chains": [],
    },
]

EXCLUDED_BUFFER_RES = {"HOH", "DOD", "GOL", "EDO", "SO4", "PO4", "ACT", "CL", "NA", "K", "MG", "CA", "ZN", "DMS", "PEG", "MPD"}


def fibonacci_sphere(n_points: int = 160) -> np.ndarray:
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    idx = np.arange(n_points, dtype=float)
    y = 1.0 - (idx / float(n_points - 1)) * 2.0
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = golden_angle * idx
    return np.stack([np.cos(theta) * r, y, np.sin(theta) * r], axis=1)


UNIT_PTS = fibonacci_sphere(160)


def compute_sasa_vectorized(
    target_coords: np.ndarray,
    target_elements: list[str],
    env_coords: np.ndarray,
    env_elements: list[str],
    probe_radius: float = 1.40,
) -> np.ndarray:
    """Exact 160-point Fibonacci-sphere Shrake-Rupley SASA for target heavy atoms against env heavy atoms
    (excluding exact self-overlap when env includes target atoms via identical-coordinate self check).
    """
    n_t = len(target_coords)
    t_rad = np.array([VDW_RADII.get(el.strip().upper(), 1.70) + probe_radius for el in target_elements], dtype=float)
    e_rad = np.array([VDW_RADII.get(el.strip().upper(), 1.70) + probe_radius for el in env_elements], dtype=float)
    e_rad2 = e_rad ** 2
    n_pts = len(UNIT_PTS)
    areas = np.zeros(n_t, dtype=float)

    for i in range(n_t):
        c0 = target_coords[i]
        r0 = t_rad[i]
        diff = env_coords - c0
        d2 = np.einsum("ij,ij->i", diff, diff)
        max_d2 = (r0 + e_rad) ** 2
        # Exclude self (d2 < 1e-8) and non-overlapping atoms
        mask = (d2 > 1e-8) & (d2 < max_d2)
        if not np.any(mask):
            areas[i] = 4.0 * math.pi * (r0 * r0)
            continue
        nb_c = env_coords[mask]
        nb_r2 = e_rad2[mask]
        pts = c0 + r0 * UNIT_PTS  # (160, 3)
        # Distance squared from each Fibonacci point to each neighbor
        pdiff = pts[:, None, :] - nb_c[None, :, :]
        pd2 = np.einsum("ijk,ijk->ij", pdiff, pdiff)
        buried = np.any(pd2 < nb_r2[None, :], axis=1)
        exposed = n_pts - int(np.sum(buried))
        areas[i] = 4.0 * math.pi * (r0 * r0) * (exposed / float(n_pts))
    return areas


def residue_domain(resseq: int) -> str:
    for dname, lo, hi in DOMAIN_RANGES:
        if lo <= resseq <= hi:
            return dname
    return "Other"


def fetch_cif(pdb_id: str) -> Path:
    dest = PDB_DIR / f"{pdb_id}.cif"
    if not dest.exists() or dest.stat().st_size < 10_000:
        r = SESSION.get(f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=60)
        r.raise_for_status()
        dest.write_bytes(r.content)
        time.sleep(0.15)
    return dest


def extract_heavy_atoms(residues: list[Any], keep_het: bool = False) -> list[dict[str, Any]]:
    atoms: list[dict[str, Any]] = []
    for res in residues:
        if res.resname in EXCLUDED_BUFFER_RES:
            continue
        if not keep_het and res.id[0] != " ":
            continue
        for atom in res.get_atoms():
            el = (atom.element or atom.get_name()[0]).strip().upper()
            if el in {"H", "D"}:
                continue
            # BioPython automatically selects highest-occupancy altloc on iteration, verify cleanly
            atoms.append({
                "chain": res.get_parent().id,
                "resname": res.resname.strip(),
                "resseq": int(res.id[1]),
                "atom_name": atom.get_name().strip(),
                "element": el,
                "coord": atom.get_coord().astype(float),
                "bfactor": float(atom.get_bfactor()),
                "occupancy": float(atom.get_occupancy()) if atom.get_occupancy() is not None else 1.0,
            })
    return atoms


def get_domain_missing_loops(residues: list[Any], lo: int, hi: int) -> str:
    present = sorted({int(r.id[1]) for r in residues if r.id[0] == " " and lo <= int(r.id[1]) <= hi})
    if not present:
        return f"Entire region {lo}-{hi} absent"
    missing = [x for x in range(present[0], present[-1] + 1) if x not in set(present)]
    if not missing:
        return "None"
    # Group contiguous ranges
    ranges = []
    s = prev = missing[0]
    for x in missing[1:]:
        if x == prev + 1:
            prev = x
        else:
            ranges.append(f"{s}-{prev}" if s != prev else str(s))
            s = prev = x
    ranges.append(f"{s}-{prev}" if s != prev else str(s))
    return "; ".join(ranges)


def compute_ca_rmsd(model1: Any, ch1: str, model2: Any, ch2: str, res_lo: int, res_hi: int) -> tuple[float, int]:
    ca1 = {r.id[1]: r["CA"] for r in model1[ch1] if r.id[0] == " " and "CA" in r and res_lo <= r.id[1] <= res_hi}
    ca2 = {r.id[1]: r["CA"] for r in model2[ch2] if r.id[0] == " " and "CA" in r and res_lo <= r.id[1] <= res_hi}
    common = sorted(set(ca1) & set(ca2))
    if len(common) < 5:
        return np.nan, len(common)
    sup = Superimposer()
    sup.set_atoms([ca1[i] for i in common], [ca2[i] for i in common])
    return round(float(sup.rms), 3), len(common)


def main() -> None:
    print("=== PILLAR 3: 9-STRUCTURE PCSK9 160-POINT SHRAKE-RUPLEY SASA, ABLATION & VARIANT DISTANCE ===")
    parser = MMCIFParser(QUIET=True)

    summary_rows: list[dict[str, Any]] = []
    atom_sasa_rows: list[dict[str, Any]] = []
    contact_rows: list[dict[str, Any]] = []
    contact_sets: dict[str, set[int]] = {}
    parsed_models: dict[str, Any] = {}
    lig_coords_by_pdb: dict[str, np.ndarray] = {}
    pcsk9_atoms_by_pdb: dict[str, list[dict[str, Any]]] = {}

    for spec in STRUCTURES:
        pid = spec["pdb_id"]
        cif_path = fetch_cif(pid)
        st = parser.get_structure(pid, str(cif_path))
        model = st[0]
        parsed_models[pid] = model

        # Extract PCSK9 receptor heavy atoms (standard amino acids only)
        pcsk9_res = []
        for ch_id in spec["pcsk9_chains"]:
            pcsk9_res.extend(list(model[ch_id].get_residues()))
        pcsk9_atoms = extract_heavy_atoms(pcsk9_res, keep_het=False)
        pcsk9_atoms_by_pdb[pid] = pcsk9_atoms

        # Extract ligand heavy atoms
        if spec["lig_mode"] == "het":
            lig_res = [
                r for r in model[spec["lig_chain"]].get_residues()
                if r.resname.strip() == spec["lig_resname"] and int(r.id[1]) == spec["lig_resseq"]
            ]
            assert len(lig_res) == 1, f"Expected 1 {spec['lig_resname']} in {pid}, found {len(lig_res)}"
            lig_atoms = extract_heavy_atoms(lig_res, keep_het=True)
        else:
            lig_res = []
            for lch in spec["lig_chains"]:
                lig_res.extend(list(model[lch].get_residues()))
            lig_atoms = extract_heavy_atoms(lig_res, keep_het=True)

        assert len(lig_atoms) > 0, f"No ligand atoms in {pid}"
        lig_coords = np.array([a["coord"] for a in lig_atoms], dtype=float)
        lig_elems = [a["element"] for a in lig_atoms]
        lig_coords_by_pdb[pid] = lig_coords

        rec_coords = np.array([a["coord"] for a in pcsk9_atoms], dtype=float)
        rec_elems = [a["element"] for a in pcsk9_atoms]

        # 1. Isolated ligand SASA (unbound)
        sasa_unbound = compute_sasa_vectorized(lig_coords, lig_elems, lig_coords, lig_elems)
        tot_unbound = float(np.sum(sasa_unbound))

        # 2. Bound SASA against full PCSK9 biological monomer (Prodomain + Catalytic + CHRD)
        all_coords = np.vstack([lig_coords, rec_coords])
        all_elems = lig_elems + rec_elems
        sasa_bound = compute_sasa_vectorized(lig_coords, lig_elems, all_coords, all_elems)
        tot_bound = float(np.sum(sasa_bound))
        tot_buried = tot_unbound - tot_bound
        burial_pct = (tot_buried / tot_unbound * 100.0) if tot_unbound > 0 else 0.0

        # 3. Direct Domain-Partitioned Coordinate Ablation (drop each domain independently from bound complex!)
        dom_delta: dict[str, float] = {}
        dom_pct: dict[str, float] = {}
        for dname, lo, hi in DOMAIN_RANGES:
            keep_rec = [a for a in pcsk9_atoms if not (lo <= a["resseq"] <= hi)]
            if len(keep_rec) == len(pcsk9_atoms):
                dom_delta[dname] = 0.0
                dom_pct[dname] = 0.0
                continue
            ab_coords = np.vstack([lig_coords, np.array([a["coord"] for a in keep_rec], dtype=float)]) if keep_rec else lig_coords
            ab_elems = lig_elems + [a["element"] for a in keep_rec]
            sasa_ab = compute_sasa_vectorized(lig_coords, lig_elems, ab_coords, ab_elems)
            ds = max(0.0, float(np.sum(sasa_ab)) - tot_bound)
            dom_delta[dname] = ds
            dom_pct[dname] = (ds / tot_unbound * 100.0) if tot_unbound > 0 else 0.0

        # 4. Crystal-packing ASU ablation (for 37HF: compare biological monomer A+B vs full ASU A+B+C+D)
        asu_extra_delta = 0.0
        if spec["extra_asu_chains"]:
            ex_res = []
            for ech in spec["extra_asu_chains"]:
                ex_res.extend(list(model[ech].get_residues()))
            ex_atoms = extract_heavy_atoms(ex_res, keep_het=False)
            ex_coords = np.vstack([all_coords, np.array([a["coord"] for a in ex_atoms], dtype=float)])
            ex_elems = all_elems + [a["element"] for a in ex_atoms]
            sasa_asu = compute_sasa_vectorized(lig_coords, lig_elems, ex_coords, ex_elems)
            asu_extra_delta = max(0.0, tot_bound - float(np.sum(sasa_asu)))

        # 5. Contact residues (<=4.5 A heavy-atom distance) + Polar H-bond candidates (N/O <= 3.5 A)
        res_min_dist: dict[tuple[str, int, str], float] = {}
        res_min_polar: dict[tuple[str, int, str], float] = {}
        res_closest_lig_atom: dict[tuple[str, int, str], str] = {}
        for ra in pcsk9_atoms:
            key = (ra["chain"], ra["resseq"], ra["resname"])
            dvec = np.linalg.norm(lig_coords - ra["coord"], axis=1)
            idx_min = int(np.argmin(dvec))
            dmin = float(dvec[idx_min])
            if dmin <= 4.5:
                if key not in res_min_dist or dmin < res_min_dist[key]:
                    res_min_dist[key] = dmin
                    res_closest_lig_atom[key] = f"{lig_atoms[idx_min]['resname']}:{lig_atoms[idx_min]['atom_name']}"
                if ra["element"] in {"N", "O"}:
                    for li, la in enumerate(lig_atoms):
                        if la["element"] in {"N", "O", "F"} and dvec[li] <= 3.5:
                            if key not in res_min_polar or float(dvec[li]) < res_min_polar[key]:
                                res_min_polar[key] = float(dvec[li])

        contact_sets[pid] = {k[1] for k in res_min_dist}
        for (ch, rseq, rname), dmin in sorted(res_min_dist.items(), key=lambda x: x[0][1]):
            contact_rows.append({
                "pdb_id": pid, "modality": spec["modality"], "ligand_label": spec["ligand_label"],
                "pcsk9_chain": ch, "resseq": rseq, "resname": rname, "domain": residue_domain(rseq),
                "min_heavy_dist_A": round(dmin, 3),
                "closest_ligand_atom": res_closest_lig_atom[(ch, rseq, rname)],
                "polar_contact_le3_5A": (ch, rseq, rname) in res_min_polar,
                "min_polar_dist_A": round(res_min_polar[(ch, rseq, rname)], 3) if (ch, rseq, rname) in res_min_polar else np.nan,
            })

        # Export atom-resolved SASA for small-molecule CTD complexes (9HZ3, 37HF, 9SZY)
        if spec["lig_mode"] == "het":
            for i, la in enumerate(lig_atoms):
                # Nearest PCSK9 residue
                d_to_rec = np.linalg.norm(rec_coords - la["coord"], axis=1)
                j_min = int(np.argmin(d_to_rec))
                nearest_r = pcsk9_atoms[j_min]
                atom_sasa_rows.append({
                    "pdb_id": pid, "ccd_id": spec["lig_resname"], "atom_name": la["atom_name"],
                    "element": la["element"],
                    "sasa_unbound_A2": round(float(sasa_unbound[i]), 3),
                    "sasa_bound_A2": round(float(sasa_bound[i]), 3),
                    "delta_sasa_A2": round(float(sasa_unbound[i] - sasa_bound[i]), 3),
                    "atom_burial_pct": round(float((sasa_unbound[i] - sasa_bound[i]) / sasa_unbound[i] * 100.0), 1) if sasa_unbound[i] > 0 else 0.0,
                    "bfactor": round(la["bfactor"], 2),
                    "nearest_pcsk9_res": f"{nearest_r['resname']}{nearest_r['resseq']}",
                    "nearest_pcsk9_domain": residue_domain(nearest_r["resseq"]),
                    "nearest_heavy_dist_A": round(float(d_to_rec[j_min]), 3),
                })

        # Missing loops, construct span, CHRD truncation flag & ligand B-factor audit
        missing_cat = get_domain_missing_loops(pcsk9_res, 153, 449)
        missing_chrd = get_domain_missing_loops(pcsk9_res, 450, 682)
        all_rseqs = sorted({a["resseq"] for a in pcsk9_atoms})
        chrd_present = any(450 <= r <= 692 for r in all_rseqs)
        construct_span = f"{all_rseqs[0]}-{all_rseqs[-1]}" + ("" if chrd_present else " (delta-CHRD)")
        lig_b_mean = round(float(np.mean([a["bfactor"] for a in lig_atoms])), 2)
        rec_b_mean = round(float(np.mean([a["bfactor"] for a in pcsk9_atoms])), 2)
        single_dom_sum = sum(dom_delta.values())
        joint_multidomain_sasa = max(0.0, tot_buried - single_dom_sum)
        joint_multidomain_pct = (joint_multidomain_sasa / tot_unbound * 100.0) if tot_unbound > 0 else 0.0

        summary_rows.append({
            "pdb_id": pid,
            "modality": spec["modality"],
            "ligand_label": spec["ligand_label"],
            "resolution_A": spec["resolution_A"],
            "release_date": spec["release_date"],
            "pmid_or_doi": spec["pmid_or_doi"],
            "receptor_construct_span": construct_span,
            "chrd_present_in_structure": chrd_present,
            "pcsk9_heavy_atoms": len(pcsk9_atoms),
            "ligand_heavy_atoms": len(lig_atoms),
            "sasa_unbound_A2": round(tot_unbound, 2),
            "sasa_bound_A2": round(tot_bound, 2),
            "delta_sasa_total_A2": round(tot_buried, 2),
            "burial_pct_total": round(burial_pct, 2),
            "delta_sasa_prodomain_A2": round(dom_delta["Prodomain"], 2),
            "delta_sasa_catalytic_A2": round(dom_delta["Catalytic"], 2),
            "delta_sasa_chrd_m1_A2": round(dom_delta["CHRD_M1"], 2),
            "delta_sasa_chrd_m2_A2": round(dom_delta["CHRD_M2"], 2),
            "delta_sasa_chrd_m3_A2": round(dom_delta["CHRD_M3"], 2),
            "delta_sasa_joint_multidomain_A2": round(joint_multidomain_sasa, 2),
            "burial_pct_prodomain": round(dom_pct["Prodomain"], 2),
            "burial_pct_catalytic": round(dom_pct["Catalytic"], 2),
            "burial_pct_chrd_m1": round(dom_pct["CHRD_M1"], 2),
            "burial_pct_chrd_m2": round(dom_pct["CHRD_M2"], 2),
            "burial_pct_chrd_m3": round(dom_pct["CHRD_M3"], 2),
            "burial_pct_joint_multidomain": round(joint_multidomain_pct, 2),
            "burial_pct_chrd_total": round(dom_pct["CHRD_M1"] + dom_pct["CHRD_M2"] + dom_pct["CHRD_M3"], 2),
            "asu_crystal_packing_delta_A2": round(asu_extra_delta, 3),
            "n_contact_residues_4_5A": len(contact_sets[pid]),
            "ligand_mean_bfactor": lig_b_mean,
            "receptor_mean_bfactor": rec_b_mean,
            "missing_catalytic_loops": missing_cat,
            "missing_chrd_loops": missing_chrd,
        })

    # Add pairwise Jaccard overlaps vs 9HZ3 (AZD0780) and vs 3BPS (LDLR EGF-A) and vs 10SB (Enlicitide-series)
    sum_df = pd.DataFrame(summary_rows)
    for ref_pid, col_name in [("9HZ3", "jaccard_vs_9HZ3_AZD0780"), ("3BPS", "jaccard_vs_3BPS_LDLR"), ("10SB", "jaccard_vs_10SB_EnlicitideSeries")]:
        ref_set = contact_sets[ref_pid]
        jvals = []
        for pid in sum_df["pdb_id"]:
            s = contact_sets[pid]
            j = len(s & ref_set) / len(s | ref_set) if (s | ref_set) else 0.0
            jvals.append(round(j, 3))
        sum_df[col_name] = jvals

    # RMSD comparisons: 9HZ3(B) vs 37HF_Holo(B) and 37HF_Holo(B) vs 37HF_Apo(D)
    rmsd_full, n_full = compute_ca_rmsd(parsed_models["9HZ3"], "B", parsed_models["37HF"], "B", 153, 682)
    rmsd_chrd, n_chrd = compute_ca_rmsd(parsed_models["9HZ3"], "B", parsed_models["37HF"], "B", 450, 682)
    rmsd_apo_chrd, n_apo_chrd = compute_ca_rmsd(parsed_models["37HF"], "B", parsed_models["37HF"], "D", 450, 682)
    rmsd_9szy_chrd, n_9szy_chrd = compute_ca_rmsd(parsed_models["9HZ3"], "B", parsed_models["9SZY"], "B", 450, 682)
    print(f"C-alpha RMSDs:")
    print(f"  9HZ3 vs 37HF (Holo B) Full (153-682): {rmsd_full} A (n={n_full} Ca)")
    print(f"  9HZ3 vs 37HF (Holo B) CHRD (450-682): {rmsd_chrd} A (n={n_chrd} Ca)")
    print(f"  37HF Holo(B) vs 37HF Apo(D) CHRD (450-682): {rmsd_apo_chrd} A (n={n_apo_chrd} Ca)")
    print(f"  9HZ3 vs 9SZY (Fragment) CHRD (450-682): {rmsd_9szy_chrd} A (n={n_9szy_chrd} Ca)")

    # Store RMSD annotations cleanly into summary CSV
    sum_df["chrd_ca_rmsd_vs_9HZ3_A"] = [
        0.0 if p == "9HZ3" else (rmsd_9szy_chrd if p == "9SZY" else (rmsd_chrd if p == "37HF" else np.nan))
        for p in sum_df["pdb_id"]
    ]
    sum_df["holo_vs_apo_chrd_rmsd_A"] = [rmsd_apo_chrd if p == "37HF" else np.nan for p in sum_df["pdb_id"]]

    sum_df.to_csv(BASE_DIR / "pcsk9_pdb_sasa_summary.csv", index=False)
    atom_df = pd.DataFrame(atom_sasa_rows)
    atom_df.to_csv(BASE_DIR / "pcsk9_pdb_atom_sasa.csv", index=False)
    cont_df = pd.DataFrame(contact_rows)
    cont_df.to_csv(BASE_DIR / "pcsk9_pdb_pocket_contacts.csv", index=False)

    # 6. Human Variant 3D Proximity Map (all 15 curated variants from pcsk9_human_variants.csv!)
    var_df = pd.read_csv(BASE_DIR / "pcsk9_human_variants.csv")
    vdist_rows: list[dict[str, Any]] = []
    for _, vrow in var_df.iterrows():
        rnum = int(vrow["residue_number"])

        def min_dist_in_pdb(pid: str) -> float:
            ratoms = [a["coord"] for a in pcsk9_atoms_by_pdb[pid] if a["resseq"] == rnum]
            if not ratoms:
                return np.nan
            rc = np.array(ratoms, dtype=float)
            lc = lig_coords_by_pdb[pid]
            dmat = np.linalg.norm(rc[:, None, :] - lc[None, :, :], axis=2)
            return round(float(np.min(dmat)), 2)

        def native_res_in_pdb(pid: str) -> str:
            rnames = sorted({a["resname"] for a in pcsk9_atoms_by_pdb[pid] if a["resseq"] == rnum})
            return f"{rnames[0]}{rnum}" if rnames else "UNRESOLVED"

        d_9hz3 = min_dist_in_pdb("9HZ3")
        d_37hf = min_dist_in_pdb("37HF")
        d_9szy = min_dist_in_pdb("9SZY")
        d_10sb = min_dist_in_pdb("10SB")
        d_8fvl = min_dist_in_pdb("8FVL")
        d_3bps = min_dist_in_pdb("3BPS")
        d_3h42 = min_dist_in_pdb("3H42")
        d_3sqo = min_dist_in_pdb("3SQO")
        nat_9hz3 = native_res_in_pdb("9HZ3")

        # Classify strictly static crystallographic structural proximity (hypothesis-generating; no mutant side-chain modeling)
        if rnum < 61:
            prox_note = "Unresolved N-terminal prodomain tail (<61 in all structures)"
        elif pd.isna(d_9hz3) and rnum >= 450:
            prox_note = "Unresolved CHRD M3 loop (659-670 in 9HZ3/37HF; resolved as GLU670 in 3SQO)"
        elif pd.isna(d_9hz3) and 210 <= rnum <= 220 and (not pd.isna(d_3h42) and d_3h42 <= 6.0):
            prox_note = "Direct mAb Fab epitope (<=6 A; furin loop 212-219 unresolved in 9HZ3/37HF)"
        elif pd.isna(d_9hz3) and 210 <= rnum <= 220:
            prox_note = "Furin cleavage loop (212-219 unresolved in 9HZ3/37HF; resolved in 10SB/3H42)"
        elif not pd.isna(d_9hz3) and d_9hz3 <= 6.0:
            prox_note = "Direct CTD/CHRD AZD0780 pocket shell (<=6 A)"
        elif not pd.isna(d_9hz3) and d_9hz3 <= 12.0:
            prox_note = "Second-shell CTD/CHRD AZD0780 neighborhood (6-12 A; static native coordinates)"
        elif (not pd.isna(d_10sb) and d_10sb <= 6.0) or (not pd.isna(d_3bps) and d_3bps <= 6.0):
            prox_note = "Direct Catalytic/LDLR EGF-A/Enlicitide-series interface (<=6 A; distal to AZD0780)"
        elif not pd.isna(d_3h42) and d_3h42 <= 6.0:
            prox_note = "Direct mAb Fab epitope (<=6 A; distal to AZD0780)"
        else:
            prox_note = "Distal (>12 A from allosteric CTD & >6 A from EGF-A; static native coordinates)"

        vdist_rows.append({
            "canonical_variant": vrow["canonical_variant"],
            "legacy_literature_name": vrow["legacy_literature_name"],
            "residue_number": rnum,
            "native_res_in_9HZ3": nat_9hz3,
            "resolved_in_9HZ3_37HF": (not pd.isna(d_9hz3)) and (not pd.isna(d_37hf)),
            "domain": vrow["domain"],
            "functional_class": vrow["functional_class"],
            "rsid": vrow["rsid"],
            "clinvar_variation_id": vrow["clinvar_variation_id"],
            "dist_9HZ3_AZD0780_A": d_9hz3,
            "dist_37HF_AZD0780_A": d_37hf,
            "dist_9SZY_A1JSM_A": d_9szy,
            "dist_10SB_EnlicitideSeries_A": d_10sb,
            "dist_8FVL_Macrocycle_A": d_8fvl,
            "dist_3BPS_LDLR_EGFA_A": d_3bps,
            "dist_3H42_mAb_Fab_A": d_3h42,
            "dist_3SQO_J16_Fab_A": d_3sqo,
            "structural_proximity_class": prox_note,
        })

    vd_df = pd.DataFrame(vdist_rows)
    vd_df.to_csv(BASE_DIR / "pcsk9_pdb_variants_distance.csv", index=False)

    print("\n--- 9-Structure PCSK9 SASA & Domain Ablation Summary ---")
    print(sum_df[[
        "pdb_id", "modality", "resolution_A", "burial_pct_total",
        "delta_sasa_catalytic_A2", "delta_sasa_chrd_m1_A2", "delta_sasa_chrd_m2_A2", "delta_sasa_chrd_m3_A2",
        "jaccard_vs_9HZ3_AZD0780", "jaccard_vs_3BPS_LDLR", "jaccard_vs_10SB_EnlicitideSeries"
    ]].to_string(index=False))

    print("\n--- Fragment-to-Lead Contact Growth (9SZY A1JSM vs 9HZ3 A1IYR vs 37HF A1IYR) ---")
    s_9szy = contact_sets["9SZY"]
    s_9hz3 = contact_sets["9HZ3"]
    s_37hf = contact_sets["37HF"]
    print(f"  9SZY A1JSM contacts ({len(s_9szy)}): {sorted(s_9szy)}")
    print(f"  9HZ3 A1IYR contacts ({len(s_9hz3)}): {sorted(s_9hz3)}")
    print(f"  37HF A1IYR contacts ({len(s_37hf)}): {sorted(s_37hf)}")
    new_9hz3_df = cont_df[(cont_df["pdb_id"] == "9HZ3") & (cont_df["resseq"].isin(s_9hz3 - s_9szy))].sort_values("resseq")
    new_9hz3_lbls = [f"{r['resname']}{int(r['resseq'])}" for _, r in new_9hz3_df.iterrows()]
    print(f"  Conserved 9SZY -> 9HZ3 ({len(s_9szy & s_9hz3)}/{len(s_9szy)}): {sorted(s_9szy & s_9hz3)}")
    print(f"  Newly engaged in 9HZ3 ({len(new_9hz3_lbls)}): {new_9hz3_lbls}")
    print(f"  Conserved 9HZ3 & 37HF ({len(s_9hz3 & s_37hf)}/{len(s_9hz3 | s_37hf)}, Jaccard={len(s_9hz3 & s_37hf)/len(s_9hz3 | s_37hf):.3f})")
    n_res_9hz3 = int(vd_df["resolved_in_9HZ3_37HF"].sum())
    print(f"  Human variants resolved in 9HZ3 & 37HF: {n_res_9hz3}/{len(vd_df)} | min dist 9HZ3={vd_df['dist_9HZ3_AZD0780_A'].min():.2f} A, 37HF={vd_df['dist_37HF_AZD0780_A'].min():.2f} A")

    print("\n--- Top Solvent-Exposed Exit Vectors on AZD0780 (A1IYR) across 9HZ3 & 37HF ---")
    a9 = atom_df[atom_df["pdb_id"] == "9HZ3"].set_index("atom_name")
    a37 = atom_df[atom_df["pdb_id"] == "37HF"].set_index("atom_name")
    merged = pd.DataFrame({
        "element": a9["element"],
        "sasa_9HZ3_bound": a9["sasa_bound_A2"],
        "sasa_37HF_bound": a37["sasa_bound_A2"],
        "mean_bound_A2": (a9["sasa_bound_A2"] + a37["sasa_bound_A2"]) / 2.0,
        "burial_9HZ3_pct": a9["atom_burial_pct"],
        "nearest_9HZ3": a9["nearest_pcsk9_res"],
    }).sort_values("mean_bound_A2", ascending=False)
    print(merged.head(12).to_string())

    print("\n--- Human PCSK9 Variant 3D Proximity Table ---")
    print(vd_df[[
        "canonical_variant", "domain", "functional_class",
        "dist_9HZ3_AZD0780_A", "dist_10SB_EnlicitideSeries_A", "dist_3BPS_LDLR_EGFA_A", "dist_3H42_mAb_Fab_A",
        "structural_proximity_class"
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
