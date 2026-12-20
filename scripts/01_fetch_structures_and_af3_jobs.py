#!/usr/bin/env python3
"""Phase 1A: Fetch STING1 cryo-EM structures, AFDB monomer, and build AF3 Server jobs."""

from __future__ import annotations

import json
import platform
import time
from datetime import datetime, timezone
from pathlib import Path

import Bio
import pandas as pd
import requests

# Anchor all paths to repository root
ROOT = Path(__file__).resolve().parent.parent
RAW_PDB = ROOT / "data" / "raw" / "pdb"
RAW_AFDB = ROOT / "data" / "raw" / "afdb"
AF_IN = ROOT / "data" / "af_server_inputs"
CURATED = ROOT / "data" / "curated"

for d in (RAW_PDB, RAW_AFDB, AF_IN, CURATED):
    d.mkdir(parents=True, exist_ok=True)

UNIPROT_ACC = "Q86WV6"
PDB_ENTRIES = {
    "6NT5": "Apo full-length homodimer (inactive state)",
    "7SII": "Active homotetramer bound to cGAMP + Compound 53",
    "8GT6": "Non-rotating active homodimer bound to agonist HB3089 (crossover preserved)",
    "8FLM": "High-res active oligomer bound to cGAMP + NVS-STG2 + C53",
}

# Variant constructs for AlphaFold Server dimer tests: (label, [(1-based pos, ref_aa, alt_aa), ...])
AF3_MUTANT_DIMERS = [
    ("STING1_H72N_dimer", [(72, "H", "N")]),
    ("STING1_N154S_dimer", [(154, "N", "S")]),
    ("STING1_V155M_dimer", [(155, "V", "M")]),
    ("STING1_R281Q_dimer", [(281, "R", "Q")]),
    ("STING1_R281W_dimer", [(281, "R", "W")]),
    ("STING1_AQ_dimer", [(230, "G", "A"), (293, "R", "Q")]),
]

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "STING1-ISBR-Coursework/1.0"})
RATE_LIMIT_SEC = 0.35


def get_json(url: str) -> dict | list:
    time.sleep(RATE_LIMIT_SEC)
    r = SESSION.get(url, timeout=45)
    r.raise_for_status()
    return r.json()


def download_file(url: str, dest: Path) -> None:
    time.sleep(RATE_LIMIT_SEC)
    r = SESSION.get(url, timeout=60)
    r.raise_for_status()
    dest.write_bytes(r.content)


def mutate_sequence(wt_seq: str, edits: list[tuple[int, str, str]]) -> str:
    seq = list(wt_seq)
    for pos, expected_ref, alt in edits:
        actual = seq[pos - 1]
        if actual != expected_ref:
            raise ValueError(
                f"Reference mismatch at canonical position {pos}: "
                f"expected {expected_ref}, found {actual}"
            )
        seq[pos - 1] = alt
    return "".join(seq)


def main() -> None:
    access_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    access_date = access_utc[:10]
    inventory_rows = []

    # 1. UniProt canonical sequence and audit metadata
    up = get_json(f"https://rest.uniprot.org/uniprotkb/{UNIPROT_ACC}.json")
    wt_seq = up["sequence"]["value"]
    assert len(wt_seq) == 379, f"Expected 379 aa for {UNIPROT_ACC}, got {len(wt_seq)}"
    (CURATED / f"{UNIPROT_ACC}_canonical.fasta").write_text(
        f">{UNIPROT_ACC}|STING1_HUMAN length={len(wt_seq)}\n{wt_seq}\n",
        encoding="utf-8",
    )
    print(f"[OK] UniProt {UNIPROT_ACC}: {len(wt_seq)} aa fetched.")

    # 2. AlphaFold DB monomer (dynamic latest version)
    af_meta = get_json(f"https://alphafold.ebi.ac.uk/api/prediction/{UNIPROT_ACC}")[0]
    af_cif = RAW_AFDB / Path(af_meta["cifUrl"]).name
    af_pae = RAW_AFDB / Path(af_meta["paeDocUrl"]).name
    download_file(af_meta["cifUrl"], af_cif)
    download_file(af_meta["paeDocUrl"], af_pae)

    inventory_rows.append(
        {
            "ID": af_meta["entryId"],
            "Type": "Predicted monomer (AFDB)",
            "Role": "Baseline monomer PAE blocks (Homework Part 1)",
            "Method_or_Predictor": f"AlphaFold DB v{af_meta.get('latestVersion')}",
            "Resolution_A": "N/A (predicted)",
            "Modeled_Residues": len(wt_seq),
            "Release_or_Created": (af_meta.get("modelCreatedDate") or "")[:10],
            "Revision_Date": "N/A",
            "DOI_or_PMID": "10.1093/nar/gkab1061",
            "Access_Date": access_date,
            "Local_File": str(af_cif.relative_to(ROOT)),
        }
    )
    print(f"[OK] AFDB monomer downloaded: {af_cif.name} + {af_pae.name}")

    # 3. Experimental cryo-EM structures from RCSB PDB
    for pdb_id, role in PDB_ENTRIES.items():
        meta = get_json(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}")
        cif_path = RAW_PDB / f"{pdb_id}.cif"
        download_file(f"https://files.rcsb.org/download/{pdb_id}.cif", cif_path)

        info = meta.get("rcsb_entry_info", {})
        acc_info = meta.get("rcsb_accession_info", {})
        cit = meta.get("rcsb_primary_citation", {})
        res_list = info.get("resolution_combined") or [None]

        inventory_rows.append(
            {
                "ID": pdb_id,
                "Type": "Experimental structure (cryo-EM)",
                "Role": role,
                "Method_or_Predictor": ", ".join(info.get("experimental_method", []))
                if isinstance(info.get("experimental_method"), list)
                else info.get("experimental_method", "EM"),
                "Resolution_A": res_list[0],
                "Modeled_Residues": info.get("deposited_modeled_polymer_monomer_count"),
                "Release_or_Created": (acc_info.get("initial_release_date") or "")[:10],
                "Revision_Date": (acc_info.get("revision_date") or "")[:10],
                "DOI_or_PMID": (
                    f"DOI:{cit.get('pdbx_database_id_DOI')} | "
                    f"PMID:{cit.get('pdbx_database_id_PubMed')}"
                ),
                "Access_Date": access_date,
                "Local_File": str(cif_path.relative_to(ROOT)),
            }
        )
        print(f"[OK] RCSB {pdb_id}: {res_list[0]} Å -> {cif_path.name}")

    df_inv = pd.DataFrame(inventory_rows)
    df_inv.to_csv(CURATED / "table2_structure_inventory.csv", index=False)
    print("\n" + df_inv[["ID", "Resolution_A", "Release_or_Created", "DOI_or_PMID"]].to_string(index=False))

    # 4. Generate AlphaFold Server JSON batch upload (dialect: alphafoldserver, v1)
    af3_jobs = [
        {
            "name": "STING1_WT_dimer",
            "modelSeeds": [],
            "sequences": [{"proteinChain": {"sequence": wt_seq, "count": 2}}],
            "dialect": "alphafoldserver",
            "version": 1,
        },
        {
            "name": "STING1_WT_tetramer",
            "modelSeeds": [],
            "sequences": [{"proteinChain": {"sequence": wt_seq, "count": 4}}],
            "dialect": "alphafoldserver",
            "version": 1,
        },
    ]

    for job_name, edits in AF3_MUTANT_DIMERS:
        mut_seq = mutate_sequence(wt_seq, edits)
        af3_jobs.append(
            {
                "name": job_name,
                "modelSeeds": [],
                "sequences": [{"proteinChain": {"sequence": mut_seq, "count": 2}}],
                "dialect": "alphafoldserver",
                "version": 1,
            }
        )

    af3_json_path = AF_IN / "sting1_af3_server_jobs.json"
    af3_json_path.write_text(json.dumps(af3_jobs, indent=2), encoding="utf-8")
    print(f"\n[OK] Wrote {len(af3_jobs)} AlphaFold Server jobs to {af3_json_path.relative_to(ROOT)}")

    # 5. Reproducibility / provenance log (ISBR §6)
    provenance = {
        "access_utc": access_utc,
        "python_version": platform.python_version(),
        "packages": {
            "requests": requests.__version__,
            "pandas": pd.__version__,
            "biopython": Bio.__version__,
        },
        "uniprot_entry_version": up.get("entryAudit", {}).get("entryVersion"),
        "uniprot_last_annotation_update": up.get("entryAudit", {}).get(
            "lastAnnotationUpdateDate"
        ),
        "afdb_latest_version": af_meta.get("latestVersion"),
    }
    (CURATED / "provenance_phase1a.json").write_text(
        json.dumps(provenance, indent=2), encoding="utf-8"
    )


if __name__ == "__main__":
    main()