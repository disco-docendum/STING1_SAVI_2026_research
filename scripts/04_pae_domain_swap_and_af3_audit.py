#!/usr/bin/env python3
"""Phase 2A: Monomer vs. AF3-dimer/tetramer PAE domain-swap & mutant delta-pLDDT analysis."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import cdist, squareform

ROOT = Path(__file__).resolve().parent.parent
RAW_PDB = ROOT / "data" / "raw" / "pdb"
RAW_AFDB = ROOT / "data" / "raw" / "afdb"
RAW_AF_SERVER = ROOT / "data" / "raw" / "af_server"
CURATED = ROOT / "data" / "curated"
OUT = ROOT / "data" / "phase2"
OUT.mkdir(parents=True, exist_ok=True)

PAE_THRESHOLD = 6.0  # Optimal threshold from Homework Part 1

# Structural region slices (1-based canonical Q86WV6 numbering)
REGIONS = {
    "N_term": (1, 20),
    "TM1": (1, 42),
    "TM2_TM4": (43, 135),
    "Connector": (136, 154),
    "CBD_LBD": (155, 338),
    "CTT": (339, 379),
}


def load_wt_seq() -> str:
    lines = (CURATED / "Q86WV6_canonical.fasta").read_text(encoding="utf-8").splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">"))


def load_afdb_pae(path: Path) -> np.ndarray:
    raw = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(raw, list):
        raw = raw[0]
    if "predicted_aligned_error" in raw:
        return np.asarray(raw["predicted_aligned_error"], dtype=float)
    if "pae" in raw:
        return np.asarray(raw["pae"], dtype=float)
    raise ValueError(f"Unrecognized AFDB PAE JSON schema in {path}")


def load_af3_full_pae(jdir: Path) -> tuple[np.ndarray, list[str], list[int]]:
    full_jsons = sorted(jdir.glob("*_full_data_0.json"))
    if not full_jsons:
        raise FileNotFoundError(f"No *_full_data_0.json found in {jdir}")
    data = json.loads(full_jsons[0].read_text(encoding="utf-8"))
    pae = np.asarray(data["pae"], dtype=float)
    chains = data.get("token_chain_ids", [])
    res_ids = data.get("token_res_ids", [])
    return pae, chains, res_ids


def cluster_pae(pae: np.ndarray, threshold: float = PAE_THRESHOLD) -> np.ndarray:
    sym = 0.5 * (pae + pae.T)
    np.fill_diagonal(sym, 0.0)
    Z = linkage(squareform(sym, checks=False), method="average")
    return fcluster(Z, t=threshold, criterion="distance")


def kabsch(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    c_m = mobile.mean(axis=0)
    c_t = target.mean(axis=0)
    H = (mobile - c_m).T @ (target - c_t)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = Vt.T @ D @ U.T
    t = c_t - c_m @ R.T
    aligned = mobile @ R.T + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=1))))
    return R, t, aligned, rmsd


def parse_af_chains(cif_path: Path) -> dict[str, dict[int, dict]]:
    """Return {chain_id: {resseq: {'ca': xyz, 'plddt': float, 'heavy': Nx3}}}."""
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure(cif_path.stem, str(cif_path))
    model = next(struct.get_models())
    out: dict[str, dict[int, dict]] = {}
    for chain in model:
        cdict: dict[int, dict] = {}
        for res in chain:
            if res.id[0] != " " or "CA" not in res:
                continue
            rnum = int(res.id[1])
            heavy = np.asarray(
                [a.get_coord() for a in res if (a.element or "").strip().upper() != "H"],
                dtype=float,
            )
            cdict[rnum] = {
                "ca": np.asarray(res["CA"].get_coord(), dtype=float),
                "plddt": float(res["CA"].get_bfactor()),
                "heavy": heavy,
            }
        if cdict:
            out[chain.id] = cdict
    return out


def parse_pdb_canonical_chains(cif_path: Path, wt_seq: str) -> dict[str, dict[int, dict]]:
    """Map experimental cryo-EM STING chains onto canonical 1..379 numbering."""
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure(cif_path.stem, str(cif_path))
    model = next(struct.get_models())

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -0.5

    mapped: dict[str, dict[int, dict]] = {}
    for chain in model:
        std_res = [r for r in chain if r.id[0] == " " and "CA" in r]
        if len(std_res) < 150:
            continue
        cseq = "".join(seq1(r.get_resname(), custom_map={"MSE": "M"}) for r in std_res)
        aln = aligner.align(wt_seq, cseq)[0]
        matches, aligned_len = 0, 0
        res_map: dict[int, dict] = {}
        for (t0, t1), (q0, q1) in zip(*aln.aligned):
            for k in range(t1 - t0):
                aligned_len += 1
                if wt_seq[t0 + k] == cseq[q0 + k]:
                    matches += 1
                r = std_res[q0 + k]
                heavy = np.asarray(
                    [a.get_coord() for a in r if (a.element or "").strip().upper() != "H"],
                    dtype=float,
                )
                res_map[t0 + k + 1] = {
                    "ca": np.asarray(r["CA"].get_coord(), dtype=float),
                    "heavy": heavy,
                }
        if aligned_len > 0 and (matches / aligned_len) >= 0.85:
            mapped[chain.id] = res_map
    return mapped


def pick_primary_dimer(chains: dict[str, dict[int, dict]]) -> tuple[str, str]:
    cids = sorted(chains.keys())
    if len(cids) == 2:
        return cids[0], cids[1]
    best_pair, best_contacts = (cids[0], cids[1]), -1
    for i in range(len(cids)):
        for j in range(i + 1, len(cids)):
            a_pts = np.vstack([v["ca"] for v in chains[cids[i]].values()])
            b_pts = np.vstack([v["ca"] for v in chains[cids[j]].values()])
            n_c = int(np.sum(cdist(a_pts, b_pts) <= 8.0))
            if n_c > best_contacts:
                best_contacts = n_c
                best_pair = (cids[i], cids[j])
    return best_pair


def count_region_heavy_contacts(
    chain1: dict[int, dict],
    reg1: tuple[int, int],
    chain2: dict[int, dict],
    reg2: tuple[int, int],
    cutoff: float = 4.5,
) -> int:
    """Count residue-pair contacts (min heavy-atom distance <= cutoff) between two regions."""
    r1_list = [r for r in range(reg1[0], reg1[1] + 1) if r in chain1]
    r2_list = [r for r in range(reg2[0], reg2[1] + 1) if r in chain2]
    contacts = 0
    for r1 in r1_list:
        h1 = chain1[r1]["heavy"]
        for r2 in r2_list:
            if chain1 is chain2 and abs(r1 - r2) <= 2:
                continue
            h2 = chain2[r2]["heavy"]
            if np.min(cdist(h1, h2)) <= cutoff:
                contacts += 1
    return contacts


def dimer_rmsd_best_perm(
    mob: dict[str, dict[int, dict]],
    mob_pair: tuple[str, str],
    ref: dict[str, dict[int, dict]],
    ref_pair: tuple[str, str],
    fit_range: tuple[int, int] = (45, 135),
    eval_range: tuple[int, int] = (20, 335),
) -> tuple[float, float, float]:
    """Return (fit_RMSD, eval_RMSD_in_fit_frame, global_RMSD_on_eval_range) using best chain permutation."""
    best = None
    for m_a, m_b in [mob_pair, (mob_pair[1], mob_pair[0])]:
        r_a, r_b = ref_pair
        fit_m, fit_r = [], []
        eval_m, eval_r = [], []
        for m_id, r_id in [(m_a, r_a), (m_b, r_b)]:
            common = sorted(set(mob[m_id]).intersection(ref[r_id]))
            for pos in common:
                if fit_range[0] <= pos <= fit_range[1]:
                    fit_m.append(mob[m_id][pos]["ca"])
                    fit_r.append(ref[r_id][pos]["ca"])
                if eval_range[0] <= pos <= eval_range[1]:
                    eval_m.append(mob[m_id][pos]["ca"])
                    eval_r.append(ref[r_id][pos]["ca"])
        fit_m, fit_r = np.asarray(fit_m), np.asarray(fit_r)
        eval_m, eval_r = np.asarray(eval_m), np.asarray(eval_r)
        R, t, _, fit_rmsd = kabsch(fit_m, fit_r)
        eval_in_fit = eval_m @ R.T + t
        eval_fit_rmsd = float(np.sqrt(np.mean(np.sum((eval_in_fit - eval_r) ** 2, axis=1))))
        _, _, _, glob_rmsd = kabsch(eval_m, eval_r)
        cand = (fit_rmsd, eval_fit_rmsd, glob_rmsd)
        if best is None or cand[2] < best[2]:
            best = cand
    return best


def summarize_pae_block(pae: np.ndarray, idx1: list[int], idx2: list[int]) -> tuple[float, float]:
    sub = pae[np.ix_(idx1, idx2)]
    return round(float(np.mean(sub)), 2), round(float(np.median(sub)), 2)


def main() -> None:
    wt_seq = load_wt_seq()
    variants_df = pd.read_csv(CURATED / "variant_panel_curated.csv")
    var_positions = sorted(variants_df["Canonical_Pos"].unique())

    # 1. Monomer PAE clustering (Homework Part 1 baseline)
    afdb_pae_files = sorted(RAW_AFDB.glob("*predicted_aligned_error*.json"))
    if not afdb_pae_files:
        afdb_pae_files = sorted(RAW_AFDB.glob("*.json"))
    mono_pae = load_afdb_pae(afdb_pae_files[0])
    mono_labels = cluster_pae(mono_pae, PAE_THRESHOLD)

    # 2. AF3 WT dimer & tetramer PAE
    af_dirs = {p.name.lower(): p for p in sorted(RAW_AF_SERVER.iterdir()) if p.is_dir()}
    wt_dimer_dir = next(p for k, p in af_dirs.items() if "wt_dimer" in k)
    wt_tetra_dir = next((p for k, p in af_dirs.items() if "wt_tetramer" in k), None)

    dim_pae, dim_chains, dim_res = load_af3_full_pae(wt_dimer_dir)
    dim_labels = cluster_pae(dim_pae, PAE_THRESHOLD)
    dim_struct = parse_af_chains(sorted(wt_dimer_dir.glob("*_model_0.cif"))[0])

    # Load experimental references for contact & state benchmarking
    exp_6nt5 = parse_pdb_canonical_chains(RAW_PDB / "6NT5.cif", wt_seq)
    exp_7sii = parse_pdb_canonical_chains(RAW_PDB / "7SII.cif", wt_seq)
    exp_8gt6 = parse_pdb_canonical_chains(RAW_PDB / "8GT6.cif", wt_seq)
    p_6nt5 = pick_primary_dimer(exp_6nt5)
    p_7sii = pick_primary_dimer(exp_7sii)
    p_8gt6 = pick_primary_dimer(exp_8gt6)

    # Save monomer vs dimer PAE cluster assignments per residue (1..379)
    n_res = len(wt_seq)
    df_blocks = pd.DataFrame(
        {
            "Canonical_Pos": np.arange(1, n_res + 1),
            "Monomer_PAE_Cluster_6A": mono_labels[:n_res],
            "AF3_WT_Dimer_ChainA_Cluster_6A": dim_labels[:n_res],
            "AF3_WT_Dimer_ChainB_Cluster_6A": dim_labels[n_res : 2 * n_res],
        }
    )
    df_blocks.to_csv(OUT / "pae_blocks_monomer_vs_dimer.csv", index=False)

    # 3. Quantify TM1 domain-swap paradox (PAE + 3D heavy-atom contacts)
    def idx_range(offset: int, r: tuple[int, int]) -> list[int]:
        return list(range(offset + r[0] - 1, offset + r[1]))

    tm1_a, tm24_a, conn_a, cbd_a = (
        idx_range(0, REGIONS["TM1"]),
        idx_range(0, REGIONS["TM2_TM4"]),
        idx_range(0, REGIONS["Connector"]),
        idx_range(0, REGIONS["CBD_LBD"]),
    )
    tm1_b, tm24_b, conn_b, cbd_b = (
        idx_range(n_res, REGIONS["TM1"]),
        idx_range(n_res, REGIONS["TM2_TM4"]),
        idx_range(n_res, REGIONS["Connector"]),
        idx_range(n_res, REGIONS["CBD_LBD"]),
    )

    cA_af, cB_af = sorted(dim_struct.keys())[:2]
    swap_rows = []
    comparisons = [
        ("Monomer_AFDB", "TM1(A) vs TM2-4(A) [intra]", mono_pae, tm1_a, tm24_a, None, None),
        ("Monomer_AFDB", "TM1(A) vs Connector(A) [intra]", mono_pae, tm1_a, conn_a, None, None),
        ("Monomer_AFDB", "TM2-4(A) vs Connector(A) [intra]", mono_pae, tm24_a, conn_a, None, None),
        ("AF3_WT_Dimer", "TM1(A) vs TM2-4(A) [intra]", dim_pae, tm1_a, tm24_a, (dim_struct[cA_af], REGIONS["TM1"], dim_struct[cA_af], REGIONS["TM2_TM4"]), (exp_6nt5[p_6nt5[0]], REGIONS["TM1"], exp_6nt5[p_6nt5[0]], REGIONS["TM2_TM4"])),
        ("AF3_WT_Dimer", "TM1(A) vs TM2-4(B) [inter-chain swap]", dim_pae, tm1_a, tm24_b, (dim_struct[cA_af], REGIONS["TM1"], dim_struct[cB_af], REGIONS["TM2_TM4"]), (exp_6nt5[p_6nt5[0]], REGIONS["TM1"], exp_6nt5[p_6nt5[1]], REGIONS["TM2_TM4"])),
        ("AF3_WT_Dimer", "TM1(A) vs Connector(A) [intra]", dim_pae, tm1_a, conn_a, (dim_struct[cA_af], REGIONS["TM1"], dim_struct[cA_af], REGIONS["Connector"]), (exp_6nt5[p_6nt5[0]], REGIONS["TM1"], exp_6nt5[p_6nt5[0]], REGIONS["Connector"])),
        ("AF3_WT_Dimer", "TM1(A) vs Connector(B) [inter-chain]", dim_pae, tm1_a, conn_b, (dim_struct[cA_af], REGIONS["TM1"], dim_struct[cB_af], REGIONS["Connector"]), (exp_6nt5[p_6nt5[0]], REGIONS["TM1"], exp_6nt5[p_6nt5[1]], REGIONS["Connector"])),
        ("AF3_WT_Dimer", "CBD(A) vs CBD(B) [intra-dimer LBD]", dim_pae, cbd_a, cbd_b, (dim_struct[cA_af], REGIONS["CBD_LBD"], dim_struct[cB_af], REGIONS["CBD_LBD"]), (exp_6nt5[p_6nt5[0]], REGIONS["CBD_LBD"], exp_6nt5[p_6nt5[1]], REGIONS["CBD_LBD"])),
        ("AF3_WT_Dimer", "TM2-4(A) vs CBD(A) [intra-chain TM-LBD]", dim_pae, tm24_a, cbd_a, (dim_struct[cA_af], REGIONS["TM2_TM4"], dim_struct[cA_af], REGIONS["CBD_LBD"]), (exp_6nt5[p_6nt5[0]], REGIONS["TM2_TM4"], exp_6nt5[p_6nt5[0]], REGIONS["CBD_LBD"])),
    ]
    for model_lbl, pair_lbl, mat, i1, i2, af_c, exp_c in comparisons:
        mean_p, med_p = summarize_pae_block(mat, i1, i2)
        n_af = count_region_heavy_contacts(*af_c) if af_c else None
        n_6nt5 = count_region_heavy_contacts(*exp_c) if exp_c else None
        swap_rows.append(
            {
                "Model": model_lbl,
                "Region_Pair": pair_lbl,
                "Mean_PAE_A": mean_p,
                "Median_PAE_A": med_p,
                "AF3_WT_Contacts_4p5A": n_af,
                "Exp_6NT5_Contacts_4p5A": n_6nt5,
            }
        )

    # Add tetramer inter-dimer PAE check if present
    if wt_tetra_dir:
        tet_pae, _, _ = load_af3_full_pae(wt_tetra_dir)
        # Measure min inter-chain CBD PAE across all 6 chain pairs to separate intra- vs inter-dimer
        pair_paes = []
        for ci in range(4):
            for cj in range(ci + 1, 4):
                m_p, med_p = summarize_pae_block(
                    tet_pae,
                    idx_range(ci * n_res, REGIONS["CBD_LBD"]),
                    idx_range(cj * n_res, REGIONS["CBD_LBD"]),
                )
                pair_paes.append((m_p, med_p, ci, cj))
        pair_paes.sort()
        # Lowest 2 pairs are intra-dimer; 3rd lowest is closest inter-dimer oligomer interface
        swap_rows.append(
            {
                "Model": "AF3_WT_Tetramer",
                "Region_Pair": f"Closest intra-dimer CBD (ch{pair_paes[0][2]}-ch{pair_paes[0][3]})",
                "Mean_PAE_A": pair_paes[0][0],
                "Median_PAE_A": pair_paes[0][1],
                "AF3_WT_Contacts_4p5A": None,
                "Exp_6NT5_Contacts_4p5A": None,
            }
        )
        swap_rows.append(
            {
                "Model": "AF3_WT_Tetramer",
                "Region_Pair": f"Closest inter-dimer CBD (ch{pair_paes[2][2]}-ch{pair_paes[2][3]})",
                "Mean_PAE_A": pair_paes[2][0],
                "Median_PAE_A": pair_paes[2][1],
                "AF3_WT_Contacts_4p5A": None,
                "Exp_6NT5_Contacts_4p5A": None,
            }
        )

    df_swap = pd.DataFrame(swap_rows)
    df_swap.to_csv(OUT / "pae_domain_swap_summary.csv", index=False)
    print("\n=== PAE Domain-Swap Summary ===")
    print(df_swap.to_string(index=False))

    # 4. Benchmark all AF3 dimers against 6NT5 (apo), 8GT6 (active), 7SII (active) + mutant vs WT delta-pLDDT
    dimer_dirs = sorted(p for k, p in af_dirs.items() if "dimer" in k)
    wt_pair = (cA_af, cB_af)
    wt_plddt_avg = np.array(
        [0.5 * (dim_struct[cA_af][r]["plddt"] + dim_struct[cB_af][r]["plddt"]) for r in range(1, n_res + 1)]
    )

    state_rows = []
    mut_summary_rows = []
    per_res_records = []

    for jdir in dimer_dirs:
        m_struct = parse_af_chains(sorted(jdir.glob("*_model_0.cif"))[0])
        m_pair = tuple(sorted(m_struct.keys())[:2])

        # Benchmark against experimental states
        for exp_name, exp_dict, exp_pair in [
            ("6NT5_apo", exp_6nt5, p_6nt5),
            ("8GT6_active_dimer", exp_8gt6, p_8gt6),
            ("7SII_active_tetramer_unit", exp_7sii, p_7sii),
        ]:
            tm_rmsd, tm_frame_all_rmsd, glob_rmsd = dimer_rmsd_best_perm(
                m_struct, m_pair, exp_dict, exp_pair
            )
            state_rows.append(
                {
                    "AF3_Model": jdir.name,
                    "Reference_CryoEM": exp_name,
                    "TM_Core_RMSD_A": round(tm_rmsd, 2),
                    "All_20_335_RMSD_in_TM_Frame_A": round(tm_frame_all_rmsd, 2),
                    "Global_20_335_RMSD_A": round(glob_rmsd, 2),
                }
            )

        if jdir == wt_dimer_dir:
            continue

        # Mutant vs WT comparison
        tm_r, all_in_tm_r, glob_wt_r = dimer_rmsd_best_perm(m_struct, m_pair, dim_struct, wt_pair)
        m_plddt = np.array(
            [0.5 * (m_struct[m_pair[0]][r]["plddt"] + m_struct[m_pair[1]][r]["plddt"]) for r in range(1, n_res + 1)]
        )
        d_plddt = m_plddt - wt_plddt_avg

        # Per-residue CA shift after global core superposition (20..335)
        best_shifts = None
        best_r = 1e9
        for ma, mb in [m_pair, (m_pair[1], m_pair[0])]:
            pts_m = np.asarray([m_struct[ma][r]["ca"] for r in range(20, 336)] + [m_struct[mb][r]["ca"] for r in range(20, 336)])
            pts_w = np.asarray([dim_struct[cA_af][r]["ca"] for r in range(20, 336)] + [dim_struct[cB_af][r]["ca"] for r in range(20, 336)])
            R, t, _, r_val = kabsch(pts_m, pts_w)
            if r_val < best_r:
                best_r = r_val
                s_list = []
                for r in range(1, n_res + 1):
                    d1 = np.linalg.norm((m_struct[ma][r]["ca"] @ R.T + t) - dim_struct[cA_af][r]["ca"])
                    d2 = np.linalg.norm((m_struct[mb][r]["ca"] @ R.T + t) - dim_struct[cB_af][r]["ca"])
                    s_list.append(0.5 * (d1 + d2))
                best_shifts = np.asarray(s_list)

        for r in range(1, n_res + 1):
            per_res_records.append(
                {
                    "AF3_Model": jdir.name,
                    "Canonical_Pos": r,
                    "WT_pLDDT": round(float(wt_plddt_avg[r - 1]), 2),
                    "Mutant_pLDDT": round(float(m_plddt[r - 1]), 2),
                    "Delta_pLDDT": round(float(d_plddt[r - 1]), 2),
                    "CA_Shift_vs_WT_A": round(float(best_shifts[r - 1]), 3),
                }
            )

        # Regional delta-pLDDT summary
        row_s = {
            "AF3_Model": jdir.name,
            "Global_RMSD_vs_WT_A": round(glob_wt_r, 3),
            "TM_RMSD_vs_WT_A": round(tm_r, 3),
            "Mean_Delta_pLDDT_All": round(float(np.mean(d_plddt)), 2),
            "Min_Delta_pLDDT_Pos": int(np.argmin(d_plddt) + 1),
            "Min_Delta_pLDDT_Val": round(float(np.min(d_plddt)), 2),
            "Max_CA_Shift_Core20_335_A": round(float(np.max(best_shifts[19:335])), 2),
        }
        for reg_name, (r0, r1) in REGIONS.items():
            row_s[f"dPLDDT_{reg_name}"] = round(float(np.mean(d_plddt[r0 - 1 : r1])), 2)
        mut_summary_rows.append(row_s)

    df_state = pd.DataFrame(state_rows)
    df_state.to_csv(OUT / "af3_vs_cryoem_state_rmsd.csv", index=False)

    df_mut_sum = pd.DataFrame(mut_summary_rows)
    df_mut_sum.to_csv(OUT / "af3_mutant_vs_wt_summary.csv", index=False)

    pd.DataFrame(per_res_records).to_csv(OUT / "af3_mutant_vs_wt_per_residue.csv", index=False)

    print("\n=== AF3 Dimers vs. Experimental Cryo-EM States ===")
    print(df_state[df_state["AF3_Model"] == wt_dimer_dir.name].to_string(index=False))
    print("\n=== AF3 Mutant Dimers vs. WT Dimer ===")
    print(df_mut_sum.to_string(index=False))


if __name__ == "__main__":
    main()