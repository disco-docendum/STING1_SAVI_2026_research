#!/usr/bin/env python3
"""Phase 2C (Optional): FoldX 5 RepairPDB + BuildModel ddG on 6NT5 (apo) and 7SII (active)."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBIO

ROOT = Path(__file__).resolve().parent.parent
RAW_PDB = ROOT / "data" / "raw" / "pdb"
CURATED = ROOT / "data" / "curated"
WORK = ROOT / "data" / "phase2" / "foldx_work"
OUT = ROOT / "data" / "phase2"
WORK.mkdir(parents=True, exist_ok=True)

FOLDX_BIN = shutil.which("foldx") or "/mnt/d/foldx/foldx"
NUMBER_OF_RUNS = 5


def cif_to_clean_pdb(pdb_id: str, keep_chains: list[str], dest: Path) -> dict[str, set[int]]:
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure(pdb_id, str(RAW_PDB / f"{pdb_id}.cif"))
    model = next(struct.get_models())
    present: dict[str, set[int]] = {}
    for ch in list(model):
        if ch.id not in keep_chains:
            model.detach_child(ch.id)
            continue
        present[ch.id] = set()
        for res in list(ch):
            if res.id[0] != " ":
                ch.detach_child(res.id)
            else:
                present[ch.id].add(int(res.id[1]))
    io = PDBIO()
    io.set_structure(struct)
    io.save(str(dest))
    return present


def run_foldx(cmd: list[str], cwd: Path) -> None:
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"FoldX failed:\n{res.stderr}\n{res.stdout}")


def main() -> None:
    if not Path(FOLDX_BIN).exists():
        raise FileNotFoundError(f"Set FOLDX_BIN to your local FoldX 5 executable (got: {FOLDX_BIN})")

    vp = pd.read_csv(CURATED / "variant_panel_curated.csv")
    # Update chain IDs from cryoem_chain_pairing_audit.csv if 7SII's primary dimer is not A,B
    targets = [("6NT5", ["A", "B"]), ("7SII", ["A", "B"])]
    rows = []

    for pdb_id, chains in targets:
        tdir = WORK / pdb_id
        tdir.mkdir(exist_ok=True)
        pdb_file = tdir / f"{pdb_id}_dimer.pdb"
        present = cif_to_clean_pdb(pdb_id, chains, pdb_file)

        # 1. RepairPDB
        repaired = tdir / f"{pdb_id}_dimer_Repair.pdb"
        if not repaired.exists():
            run_foldx([FOLDX_BIN, "--command=RepairPDB", f"--pdb={pdb_file.name}"], cwd=tdir)

        # 2. Build individual_list.txt (mutate both dimer subunits symmetrically)
        valid_variants = []
        mut_lines = []
        for _, v in vp.iterrows():
            s = v["Short_Name"]
            wt_aa, pos, mut_aa = s[0], int(v["Canonical_Pos"]), s[-1]
            if all(pos in present[c] for c in chains):
                mut_lines.append(",".join(f"{wt_aa}{c}{pos}{mut_aa}" for c in chains) + ";")
                valid_variants.append((s, pos))

        (tdir / "individual_list.txt").write_text("\n".join(mut_lines) + "\n", encoding="utf-8")

        # 3. BuildModel (5 runs)
        run_foldx(
            [
                FOLDX_BIN,
                "--command=BuildModel",
                f"--pdb={repaired.name}",
                "--mutant-file=individual_list.txt",
                f"--numberOfRuns={NUMBER_OF_RUNS}",
            ],
            cwd=tdir,
        )

        # Parse Average_*.fxout (total energy ddG per dimer -> divide by 2 for per-monomer comparison)
        avg_file = tdir / f"Average_{pdb_id}_dimer_Repair.fxout"
        data_lines = [ln for ln in avg_file.read_text().splitlines() if ln.startswith(f"{pdb_id}_dimer_Repair")]
        for (sname, pos), ln in zip(valid_variants, data_lines):
            parts = ln.split("\t")
            ddg_dimer = float(parts[2])
            sd_dimer = float(parts[1])
            rows.append(
                {
                    "PDB": pdb_id,
                    "Short_Name": sname,
                    "Canonical_Pos": pos,
                    "ddG_Dimer_kcal_mol": round(ddg_dimer, 2),
                    "SD_Dimer_kcal_mol": round(sd_dimer, 2),
                    "ddG_PerSubunit_kcal_mol": round(ddg_dimer / 2.0, 2),
                    "FoldX_Uncertainty_Note": "RMSE ~1.0 kcal/mol; rigid backbone, vacuum/implicit-solvent",
                }
            )

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "foldx_ddg_apo_vs_active.csv", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()