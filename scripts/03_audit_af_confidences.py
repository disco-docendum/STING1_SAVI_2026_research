#!/usr/bin/env python3
"""Phase 1C: Audit pLDDT 4-band distributions, seeds, pTM, and ipTM for all AF models."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser

ROOT = Path(__file__).resolve().parent.parent
RAW_AFDB = ROOT / "data" / "raw" / "afdb"
RAW_AF_SERVER = ROOT / "data" / "raw" / "af_server"
CURATED = ROOT / "data" / "curated"


def extract_ca_plddt(cif_path: Path) -> np.ndarray:
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(cif_path.stem, str(cif_path))
    model = next(structure.get_models())
    plddts = []
    for chain in model:
        for res in chain:
            if res.id[0] == " " and "CA" in res:
                plddts.append(float(res["CA"].get_bfactor()))
    if not plddts:
        raise RuntimeError(f"No CA atoms parsed from {cif_path}")
    return np.asarray(plddts, dtype=float)


def summarize_plddt_bands(plddts: np.ndarray) -> dict[str, float | int]:
    n = len(plddts)
    very_high = int(np.sum(plddts > 90.0))
    confident = int(np.sum((plddts >= 70.0) & (plddts <= 90.0)))
    low = int(np.sum((plddts > 50.0) & (plddts < 70.0)))
    very_low = int(np.sum(plddts <= 50.0))
    return {
        "N_Residues": n,
        "Mean_pLDDT": round(float(np.mean(plddts)), 2),
        "pLDDT_gt90_pct": round(100.0 * very_high / n, 1),
        "pLDDT_70_90_pct": round(100.0 * confident / n, 1),
        "pLDDT_50_70_pct": round(100.0 * low / n, 1),
        "pLDDT_le50_pct": round(100.0 * very_low / n, 1),
    }


def main() -> None:
    rows = []

    # 1. AFDB monomer
    afdb_cifs = sorted(RAW_AFDB.glob("*.cif"))
    for cif in afdb_cifs:
        bands = summarize_plddt_bands(extract_ca_plddt(cif))
        rows.append(
            {
                "Model_Name": cif.stem,
                "Source": "AlphaFold DB (monomer)",
                "Model_Rank": "F1 (single)",
                "Seed": "N/A",
                "pTM": None,
                "ipTM": None,
                "Ranking_Score": None,
                "Has_Clash": None,
                **bands,
            }
        )

    # 2. AlphaFold Server complex models (rank 0 = top-ranked sample)
    job_dirs = sorted(p for p in RAW_AF_SERVER.iterdir() if p.is_dir())
    if not job_dirs:
        print(f"[WARN] No unzipped job folders found in {RAW_AF_SERVER.relative_to(ROOT)} yet.")

    for jdir in job_dirs:
        cif_list = sorted(jdir.glob("*_model_0.cif"))
        conf_list = sorted(jdir.glob("*_summary_confidences_0.json"))
        req_list = sorted(jdir.glob("*_job_request.json"))

        if not cif_list or not conf_list:
            print(f"[SKIP] Missing model_0.cif or summary_confidences_0.json in {jdir.name}")
            continue

        conf = json.loads(conf_list[0].read_text(encoding="utf-8"))
        seed = "unknown"
        if req_list:
            req = json.loads(req_list[0].read_text(encoding="utf-8"))
            req_obj = req[0] if isinstance(req, list) else req
            seed = ",".join(str(s) for s in req_obj.get("modelSeeds", [])) or "auto"

        bands = summarize_plddt_bands(extract_ca_plddt(cif_list[0]))
        rows.append(
            {
                "Model_Name": jdir.name,
                "Source": "AlphaFold Server (AF3)",
                "Model_Rank": "model_0 (top of 5)",
                "Seed": seed,
                "pTM": conf.get("ptm"),
                "ipTM": conf.get("iptm"),
                "Ranking_Score": conf.get("ranking_score"),
                "Has_Clash": conf.get("has_clash"),
                **bands,
            }
        )

    df = pd.DataFrame(rows)
    out = CURATED / "af_models_confidence_audit.csv"
    df.to_csv(out, index=False)
    print(df.to_string(index=False))
    print(f"\n[OK] Saved confidence audit to {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()