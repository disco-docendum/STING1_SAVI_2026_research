#!/usr/bin/env python3
"""Phase 2B: Cryo-EM conformational shifts, LBD rotation, Shrake-Rupley RSA/dBSA, and contact rewiring."""

from __future__ import annotations

import copy
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parent.parent
RAW_PDB = ROOT / "data" / "raw" / "pdb"
CURATED = ROOT / "data" / "curated"
OUT = ROOT / "data" / "phase2"
OUT.mkdir(parents=True, exist_ok=True)

PDB_LIST = ["6NT5", "7SII", "8GT6", "8FLM"]

# Tien et al. (2013) PLoS ONE 8(11):e80635 theoretical maximum SASA (A^2)
TIEN_MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

STANDARD_AA3 = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}

POS_RES = {"ARG", "LYS", "HIS"}
NEG_RES = {"ASP", "GLU"}
SOLVENT_HET = {"HOH", "WAT", "NA", "CL", "K", "MG", "CA", "ZN", "SO4", "PO4", "GOL", "EDO"}


def load_wt_seq() -> str:
    lines = (CURATED / "Q86WV6_canonical.fasta").read_text(encoding="utf-8").splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">"))


def kabsch(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float]:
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
    angle_deg = float(np.degrees(np.arccos(np.clip((np.trace(R) - 1.0) / 2.0, -1.0, 1.0))))
    return R, t, rmsd, angle_deg


def parse_cryoem_entry(pdb_id: str, wt_seq: str) -> dict:
    """Parse cryo-EM mmCIF, map STING chains to canonical Q86WV6, and extract organic ligands."""
    cif_path = RAW_PDB / f"{pdb_id}.cif"
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure(pdb_id, str(cif_path))
    model = next(struct.get_models())

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -0.5

    sting_chains: dict[str, dict] = {}
    chain_audit: list[dict] = []
    ligands: list[dict] = []

    for chain in model:
        # Collect non-solvent hetero ligands across all chains
        for res in chain:
            hetflag = res.id[0]
            rname = res.get_resname().strip().upper()
            if hetflag.startswith("H_") and rname not in SOLVENT_HET:
                heavy = np.asarray(
                    [a.get_coord() for a in res if (a.element or "").strip().upper() != "H"],
                    dtype=float,
                )
                if len(heavy) >= 4:
                    ligands.append(
                        {"chain": chain.id, "resname": rname, "resseq": int(res.id[1]), "heavy": heavy}
                    )

        std_res = [r for r in chain if r.id[0] == " " and r.get_resname().strip() in STANDARD_AA3 and "CA" in r]
        if len(std_res) < 150:
            continue

        cseq = "".join(seq1(r.get_resname()) for r in std_res)
        aln = aligner.align(wt_seq, cseq)[0]

        matches, aligned_len = 0, 0
        mismatches = []
        canon_to_res: dict[int, object] = {}
        canon_to_data: dict[int, dict] = {}

        for (t0, t1), (q0, q1) in zip(*aln.aligned):
            for k in range(t1 - t0):
                aligned_len += 1
                wt_aa, ch_aa = wt_seq[t0 + k], cseq[q0 + k]
                cpos = t0 + k + 1
                r = std_res[q0 + k]
                if wt_aa == ch_aa:
                    matches += 1
                else:
                    mismatches.append(f"{wt_aa}{cpos}{ch_aa}")

                atoms_heavy = [a for a in r if (a.element or "").strip().upper() != "H"]
                coords = np.asarray([a.get_coord() for a in atoms_heavy], dtype=float)
                elems = [(a.element or a.get_name()[0]).strip().upper() for a in atoms_heavy]
                canon_to_res[cpos] = r
                canon_to_data[cpos] = {
                    "resname": r.get_resname().strip(),
                    "aa1": ch_aa,
                    "pdb_resseq": int(r.id[1]),
                    "ca": np.asarray(r["CA"].get_coord(), dtype=float),
                    "heavy": coords,
                    "elems": elems,
                }

        pct_id = 100.0 * matches / aligned_len if aligned_len else 0.0
        if pct_id >= 85.0:
            pos_sorted = sorted(canon_to_data.keys())
            sting_chains[chain.id] = {
                "chain_obj": chain,
                "canon_to_res": canon_to_res,
                "canon_to_data": canon_to_data,
            }
            chain_audit.append(
                {
                    "PDB": pdb_id,
                    "Chain": chain.id,
                    "Resolved_Residues": len(pos_sorted),
                    "Min_Canon_Pos": pos_sorted[0],
                    "Max_Canon_Pos": pos_sorted[-1],
                    "Seq_Identity_pct": round(pct_id, 2),
                    "Construct_Substitutions": ";".join(mismatches) if mismatches else "None",
                }
            )

    return {"pdb_id": pdb_id, "chains": sting_chains, "chain_audit": chain_audit, "ligands": ligands}


def detect_chain_pairing(entry: dict) -> tuple[list[tuple[str, str]], list[tuple[str, str]], list[dict]]:
    """Partition STING chains into intra-dimer pairs and inter-dimer oligomer pairs."""
    pdb_id = entry["pdb_id"]
    cids = sorted(entry["chains"].keys())
    pair_contacts: dict[tuple[str, str], int] = {}

    for i in range(len(cids)):
        for j in range(i + 1, len(cids)):
            ca, cb = cids[i], cids[j]
            da = entry["chains"][ca]["canon_to_data"]
            db = entry["chains"][cb]["canon_to_data"]
            # Fast residue-level contact count using CA prefilter (<=14 A) then heavy atoms (<=4.5 A)
            ka, kb = sorted(da.keys()), sorted(db.keys())
            ca_a = np.asarray([da[p]["ca"] for p in ka])
            ca_b = np.asarray([db[p]["ca"] for p in kb])
            ca_dist = cdist(ca_a, ca_b)
            ii, jj = np.where(ca_dist <= 14.0)
            n_res_contacts = 0
            for idx_a, idx_b in zip(ii, jj):
                if np.min(cdist(da[ka[idx_a]]["heavy"], db[kb[idx_b]]["heavy"])) <= 4.5:
                    n_res_contacts += 1
            pair_contacts[(ca, cb)] = n_res_contacts

    # Greedy matching of highest-contact pairs -> obligate intra-dimers
    used: set[str] = set()
    intra_dimers: list[tuple[str, str]] = []
    for (ca, cb), cnt in sorted(pair_contacts.items(), key=lambda x: -x[1]):
        if ca not in used and cb not in used and cnt >= 25:
            intra_dimers.append((ca, cb))
            used.add(ca)
            used.add(cb)

    intra_set = set(intra_dimers)
    inter_pairs = [
        pair for pair, cnt in sorted(pair_contacts.items(), key=lambda x: -x[1])
        if pair not in intra_set and cnt >= 5
    ]

    audit_rows = []
    for (ca, cb), cnt in sorted(pair_contacts.items(), key=lambda x: -x[1]):
        if (ca, cb) in intra_set:
            cls = "Intra-dimer"
        elif cnt >= 5:
            cls = "Inter-dimer (oligomer)"
        else:
            cls = "Non-contacting"
        audit_rows.append(
            {"PDB": pdb_id, "Chain_1": ca, "Chain_2": cb, "Residue_Contacts_4p5A": cnt, "Interface_Type": cls}
        )

    return intra_dimers, inter_pairs, audit_rows


def build_clean_model(entry: dict, chain_ids: list[str]) -> tuple[Model, dict[tuple[str, int], object]]:
    """Build a protein-only Bio.PDB Model (heavy atoms of standard AA) for ShrakeRupley SASA."""
    model = Model(0)
    lookup: dict[tuple[str, int], object] = {}
    for cid in chain_ids:
        new_chain = Chain(cid)
        for cpos, orig_res in sorted(entry["chains"][cid]["canon_to_res"].items()):
            res_copy = copy.deepcopy(orig_res)
            # Strip hydrogens so SASA matches heavy-atom cryo-EM convention uniformly
            for atom_id in [a.get_id() for a in res_copy if (a.element or "").strip().upper() == "H"]:
                res_copy.detach_child(atom_id)
            new_chain.add(res_copy)
            lookup[(cid, cpos)] = res_copy
        model.add(new_chain)
    return model, lookup


def compute_sasa_table(entry: dict, intra_dimers: list[tuple[str, str]]) -> pd.DataFrame:
    """Compute SASA_mono, SASA_dimer, SASA_oligomer, RSA, dBSA_intra, dBSA_inter per residue."""
    pdb_id = entry["pdb_id"]
    sr = ShrakeRupley(probe_radius=1.40, n_points=100)
    all_cids = sorted(entry["chains"].keys())

    # 1. Isolated monomer SASA per chain
    sasa_mono: dict[tuple[str, int], float] = {}
    for cid in all_cids:
        m_mono, lkp = build_clean_model(entry, [cid])
        sr.compute(m_mono, level="R")
        for key, res in lkp.items():
            sasa_mono[key] = float(res.sasa)

    # 2. Intra-dimer SASA per dimer pair
    sasa_dimer: dict[tuple[str, int], float] = {}
    for ca, cb in intra_dimers:
        m_dim, lkp = build_clean_model(entry, [ca, cb])
        sr.compute(m_dim, level="R")
        for key, res in lkp.items():
            sasa_dimer[key] = float(res.sasa)

    # 3. Full oligomer SASA (if > 2 STING chains present)
    has_oligomer = len(all_cids) > 2
    sasa_oligo: dict[tuple[str, int], float] = {}
    if has_oligomer:
        m_oligo, lkp = build_clean_model(entry, all_cids)
        sr.compute(m_oligo, level="R")
        for key, res in lkp.items():
            sasa_oligo[key] = float(res.sasa)

    rows = []
    for cid in all_cids:
        for cpos, rdata in sorted(entry["chains"][cid]["canon_to_data"].items()):
            sm = sasa_mono[(cid, cpos)]
            sd = sasa_dimer.get((cid, cpos), sm)
            so = sasa_oligo.get((cid, cpos), sd)
            max_asa = TIEN_MAX_ASA[rdata["aa1"]]
            dbsa_intra = max(0.0, sm - sd)
            dbsa_inter = max(0.0, sd - so) if has_oligomer else np.nan
            rsa_dimer = sd / max_asa
            rsa_oligo = so / max_asa
            rows.append(
                {
                    "PDB": pdb_id,
                    "Chain": cid,
                    "Canonical_Pos": cpos,
                    "AA": rdata["aa1"],
                    "SASA_Mono_A2": round(sm, 2),
                    "SASA_Dimer_A2": round(sd, 2),
                    "SASA_Oligomer_A2": round(so, 2) if has_oligomer else np.nan,
                    "RSA_Dimer": round(rsa_dimer, 3),
                    "RSA_Oligomer": round(rsa_oligo, 3) if has_oligomer else np.nan,
                    "dBSA_IntraDimer_A2": round(dbsa_intra, 2),
                    "dBSA_InterDimer_A2": round(dbsa_inter, 2) if has_oligomer else np.nan,
                }
            )
    return pd.DataFrame(rows)


def compute_apo_to_active_shifts(
    ref_entry: dict,
    ref_dimer: tuple[str, str],
    act_entry: dict,
    act_dimer: tuple[str, str],
) -> tuple[pd.DataFrame, dict]:
    """Superimpose active dimer onto 6NT5 apo dimer on TM2-4 core, plus local TM and LBD fits."""
    rA, rB = ref_dimer
    ref_A = ref_entry["chains"][rA]["canon_to_data"]
    ref_B = ref_entry["chains"][rB]["canon_to_data"]

    # Pick chain permutation minimizing TM2-4 (45..135) RMSD
    best_perm = None
    for aA, aB in [act_dimer, (act_dimer[1], act_dimer[0])]:
        act_A = act_entry["chains"][aA]["canon_to_data"]
        act_B = act_entry["chains"][aB]["canon_to_data"]
        tm_m, tm_t = [], []
        for d_m, d_t in [(act_A, ref_A), (act_B, ref_B)]:
            for p in range(45, 136):
                if p in d_m and p in d_t:
                    tm_m.append(d_m[p]["ca"])
                    tm_t.append(d_t[p]["ca"])
        R_tm, t_tm, tm_rmsd, _ = kabsch(np.asarray(tm_m), np.asarray(tm_t))
        if best_perm is None or tm_rmsd < best_perm[0]:
            best_perm = (tm_rmsd, aA, aB, R_tm, t_tm)

    tm_rmsd, aA, aB, R_tm, t_tm = best_perm
    act_A = act_entry["chains"][aA]["canon_to_data"]
    act_B = act_entry["chains"][aB]["canon_to_data"]

    # Compute LBD rigid-body rotation angle (155..335) IN THE TM-SUPERIMPOSED FRAME
    lbd_act_in_tm, lbd_ref = [], []
    for d_m, d_t in [(act_A, ref_A), (act_B, ref_B)]:
        for p in range(155, 336):
            if p in d_m and p in d_t:
                lbd_act_in_tm.append(d_m[p]["ca"] @ R_tm.T + t_tm)
                lbd_ref.append(d_t[p]["ca"])
    R_lbd_in_tm, t_lbd_in_tm, lbd_local_rmsd, lbd_rot_deg = kabsch(
        np.asarray(lbd_act_in_tm), np.asarray(lbd_ref)
    )

    # Also compute direct LBD-to-LBD local alignment (testing both chain perms for symmetric LBD)
    best_lbd_local = None
    for d_mA, d_mB in [(act_A, act_B), (act_B, act_A)]:
        lm, lt = [], []
        for dm, dt in [(d_mA, ref_A), (d_mB, ref_B)]:
            for p in range(155, 336):
                if p in dm and p in dt:
                    lm.append(dm[p]["ca"])
                    lt.append(dt[p]["ca"])
        Rl, tl, l_rmsd, _ = kabsch(np.asarray(lm), np.asarray(lt))
        if best_lbd_local is None or l_rmsd < best_lbd_local[0]:
            best_lbd_local = (l_rmsd, d_mA, d_mB, Rl, tl)
    lbd_sym_rmsd, lbd_mA, lbd_mB, R_lbd_loc, t_lbd_loc = best_lbd_local

    # Per-residue CA displacements
    all_pos = sorted(set(ref_A).union(ref_B).intersection(set(act_A).union(act_B)))
    rows = []
    for p in all_pos:
        tm_shifts = []
        lbd_shifts = []
        for dm, dt in [(act_A, ref_A), (act_B, ref_B)]:
            if p in dm and p in dt:
                tm_shifts.append(float(np.linalg.norm((dm[p]["ca"] @ R_tm.T + t_tm) - dt[p]["ca"])))
        for dm, dt in [(lbd_mA, ref_A), (lbd_mB, ref_B)]:
            if p in dm and p in dt:
                lbd_shifts.append(float(np.linalg.norm((dm[p]["ca"] @ R_lbd_loc.T + t_lbd_loc) - dt[p]["ca"])))
        if not tm_shifts:
            continue
        rows.append(
            {
                "Transition": f"{ref_entry['pdb_id']}_to_{act_entry['pdb_id']}",
                "Canonical_Pos": p,
                "CA_Shift_TM_Aligned_Mean_A": round(float(np.mean(tm_shifts)), 2),
                "CA_Shift_LBD_Local_Mean_A": round(float(np.mean(lbd_shifts)), 2) if lbd_shifts else np.nan,
            }
        )

    summary = {
        "Transition": f"{ref_entry['pdb_id']}_to_{act_entry['pdb_id']}",
        "Ref_Dimer": f"{rA}-{rB}",
        "Active_Dimer_Matched": f"{aA}-{aB}",
        "TM_Core_45_135_RMSD_A": round(tm_rmsd, 2),
        "LBD_Rigid_Rotation_Angle_deg": round(lbd_rot_deg, 1),
        "LBD_Local_RMSD_155_335_A": round(lbd_sym_rmsd, 2),
    }
    return pd.DataFrame(rows), summary


def extract_site_contacts(
    entry: dict,
    intra_dimers: list[tuple[str, str]],
    target_pos: int,
    heavy_cutoff: float = 4.5,
    polar_cutoff: float = 3.5,
) -> list[dict]:
    """Extract intra-chain, intra-dimer, inter-dimer, and ligand contacts for one canonical residue."""
    pdb_id = entry["pdb_id"]
    partner_map: dict[str, str] = {}
    for ca, cb in intra_dimers:
        partner_map[ca] = cb
        partner_map[cb] = ca

    results = []
    for cid, cinfo in sorted(entry["chains"].items()):
        cdata = cinfo["canon_to_data"]
        if target_pos not in cdata:
            continue
        src = cdata[target_pos]
        intra_chain_c, intra_dim_c, inter_dim_c, polar_c, lig_c = [], [], [], [], []

        for ocid, ocinfo in sorted(entry["chains"].items()):
            odata = ocinfo["canon_to_data"]
            for opos, osrc in odata.items():
                if ocid == cid and abs(opos - target_pos) <= 1:
                    continue
                if np.linalg.norm(src["ca"] - osrc["ca"]) > 15.0:
                    continue
                dmat = cdist(src["heavy"], osrc["heavy"])
                dmin = float(np.min(dmat))
                if dmin > heavy_cutoff:
                    continue

                tag = f"{osrc['aa1']}{opos}({dmin:.1f}A)"
                if ocid == cid:
                    intra_chain_c.append(tag)
                    rel = "intra"
                elif partner_map.get(cid) == ocid:
                    intra_dim_c.append(tag)
                    rel = "dimer"
                else:
                    inter_dim_c.append(tag)
                    rel = "oligomer"

                # Check polar / salt-bridge pairs (N/O heavy atoms <= 3.5 A)
                pol_pairs = []
                for i_a, e_a in enumerate(src["elems"]):
                    if e_a not in ("N", "O"):
                        continue
                    for i_b, e_b in enumerate(osrc["elems"]):
                        if e_b not in ("N", "O"):
                            continue
                        if dmat[i_a, i_b] <= polar_cutoff:
                            pol_pairs.append(dmat[i_a, i_b])
                if pol_pairs:
                    sb = ""
                    if (src["resname"] in POS_RES and osrc["resname"] in NEG_RES) or (
                        src["resname"] in NEG_RES and osrc["resname"] in POS_RES
                    ):
                        sb = "[SB]"
                    polar_c.append(f"{rel}:{osrc['aa1']}{opos}({min(pol_pairs):.1f}A){sb}")

        # Organic ligand contacts
        for lig in entry["ligands"]:
            dmin = float(np.min(cdist(src["heavy"], lig["heavy"])))
            if dmin <= heavy_cutoff:
                lig_c.append(f"{lig['resname']}({dmin:.1f}A)")

        results.append(
            {
                "PDB": pdb_id,
                "Chain": cid,
                "Canonical_Pos": target_pos,
                "AA": src["aa1"],
                "N_IntraChain_4p5A": len(intra_chain_c),
                "N_IntraDimer_4p5A": len(intra_dim_c),
                "N_InterDimer_4p5A": len(inter_dim_c),
                "IntraDimer_Partners": ";".join(sorted(intra_dim_c)),
                "InterDimer_Partners": ";".join(sorted(inter_dim_c)),
                "Polar_SaltBridge_3p5A": ";".join(sorted(polar_c)),
                "Ligand_Contacts_4p5A": ";".join(sorted(set(lig_c))),
            }
        )
    return results


def classify_compartment(rsa_dim: float, dbsa_intra: float, dbsa_inter: float) -> str:
    if pd.notna(dbsa_inter) and dbsa_inter >= 15.0:
        return "Inter-dimer oligomer interface"
    if pd.notna(dbsa_intra) and dbsa_intra >= 15.0:
        return "Intra-dimer interface"
    if pd.notna(rsa_dim) and rsa_dim < 0.20:
        return "Buried core"
    return "Solvent-exposed surface"


def main() -> None:
    wt_seq = load_wt_seq()
    vp = pd.read_csv(CURATED / "variant_panel_curated.csv")
    var_positions = sorted(vp["Canonical_Pos"].unique())

    entries: dict[str, dict] = {}
    dimers_map: dict[str, list[tuple[str, str]]] = {}
    all_chain_audit = []
    all_pair_audit = []
    all_sasa = []
    all_contacts = []

    for pdb_id in PDB_LIST:
        entry = parse_cryoem_entry(pdb_id, wt_seq)
        intra_dimers, inter_pairs, pair_audit = detect_chain_pairing(entry)
        entries[pdb_id] = entry
        dimers_map[pdb_id] = intra_dimers
        all_chain_audit.extend(entry["chain_audit"])
        all_pair_audit.extend(pair_audit)

        df_sasa = compute_sasa_table(entry, intra_dimers)
        all_sasa.append(df_sasa)

        for pos in var_positions:
            all_contacts.extend(extract_site_contacts(entry, intra_dimers, pos))

        print(
            f"[OK] {pdb_id}: {len(entry['chains'])} STING chains | "
            f"intra-dimers={intra_dimers} | inter-dimer pairs={len(inter_pairs)} | "
            f"organic ligands={sorted({l['resname'] for l in entry['ligands']})}"
        )

    pd.DataFrame(all_chain_audit).to_csv(OUT / "cryoem_chain_audit.csv", index=False)
    pd.DataFrame(all_pair_audit).to_csv(OUT / "cryoem_chain_pairing_audit.csv", index=False)

    df_sasa_all = pd.concat(all_sasa, ignore_index=True)
    df_sasa_all.to_csv(OUT / "cryoem_interface_bsa_per_residue.csv", index=False)

    df_contacts = pd.DataFrame(all_contacts)
    df_contacts.to_csv(OUT / "phase2_variant_contact_rewiring.csv", index=False)

    # Conformational shifts: 6NT5 apo -> 7SII, 8GT6, 8FLM
    shift_frames = []
    trans_summaries = []
    ref_dim = dimers_map["6NT5"][0]
    for act_id in ["7SII", "8GT6", "8FLM"]:
        if not dimers_map[act_id]:
            continue
        df_sh, tsum = compute_apo_to_active_shifts(entries["6NT5"], ref_dim, entries[act_id], dimers_map[act_id][0])
        shift_frames.append(df_sh)
        trans_summaries.append(tsum)

    df_shifts = pd.concat(shift_frames, ignore_index=True)
    df_shifts.to_csv(OUT / "cryoem_conformation_shifts_per_residue.csv", index=False)
    df_tsum = pd.DataFrame(trans_summaries)
    df_tsum.to_csv(OUT / "cryoem_transition_summary.csv", index=False)

    # Build master variant-level structural table (averaging across symmetric chains, taking max for inter-dimer interface)
    sasa_summary = (
        df_sasa_all.groupby(["PDB", "Canonical_Pos"], as_index=False)
        .agg(
            RSA_Dimer=("RSA_Dimer", "mean"),
            dBSA_Intra=("dBSA_IntraDimer_A2", "mean"),
            dBSA_Inter_Max=("dBSA_InterDimer_A2", "max"),  # max captures the chain participating in lateral oligomer contact
        )
    )

    master_rows = []
    for _, v in vp.iterrows():
        pos = int(v["Canonical_Pos"])
        row = {
            "Short_Name": v["Short_Name"],
            "Canonical_Pos": pos,
            "MOI": v["MOI"],
            "Clinical_Group": v["Clinical_Group"],
        }
        for pdb_id in ["6NT5", "7SII", "8GT6"]:
            sub = sasa_summary[(sasa_summary["PDB"] == pdb_id) & (sasa_summary["Canonical_Pos"] == pos)]
            if sub.empty:
                row[f"{pdb_id}_RSA"] = np.nan
                row[f"{pdb_id}_dBSA_Intra"] = np.nan
                row[f"{pdb_id}_dBSA_InterMax"] = np.nan
                row[f"{pdb_id}_Compartment"] = "Unresolved"
            else:
                r = sub.iloc[0]
                row[f"{pdb_id}_RSA"] = round(float(r["RSA_Dimer"]), 3)
                row[f"{pdb_id}_dBSA_Intra"] = round(float(r["dBSA_Intra"]), 1)
                row[f"{pdb_id}_dBSA_InterMax"] = (
                    round(float(r["dBSA_Inter_Max"]), 1) if pd.notna(r["dBSA_Inter_Max"]) else np.nan
                )
                row[f"{pdb_id}_Compartment"] = classify_compartment(
                    r["RSA_Dimer"], r["dBSA_Intra"], r["dBSA_Inter_Max"]
                )

        # Add 6NT5 -> 7SII and 6NT5 -> 8GT6 CA shifts
        for tr in ["6NT5_to_7SII", "6NT5_to_8GT6"]:
            sh = df_shifts[(df_shifts["Transition"] == tr) & (df_shifts["Canonical_Pos"] == pos)]
            row[f"{tr}_TM_Shift_A"] = float(sh["CA_Shift_TM_Aligned_Mean_A"].iloc[0]) if not sh.empty else np.nan
            row[f"{tr}_LBD_Local_A"] = float(sh["CA_Shift_LBD_Local_Mean_A"].iloc[0]) if not sh.empty else np.nan

        master_rows.append(row)

    df_master = pd.DataFrame(master_rows)
    df_master.to_csv(OUT / "phase2_variant_structural_master.csv", index=False)

    print("\n=== Apo -> Active Conformational Transition Summary ===")
    print(df_tsum.to_string(index=False))
    print("\n=== Master Variant Structural Partitioning (6NT5 vs. 7SII vs. 8GT6) ===")
    print(df_master.to_string(index=False))


if __name__ == "__main__":
    main()