#!/usr/bin/env python3
"""Phase 3B: Fetch GTEx & HPA expression profiles and build Master Table 1."""

from __future__ import annotations

import json
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
CURATED = ROOT / "data" / "curated"
PHASE2 = ROOT / "data" / "phase2"
OUT = ROOT / "data" / "phase3"
OUT.mkdir(parents=True, exist_ok=True)

ENSG_ID = "ENSG00000184584"
GENE_SYMBOL = "STING1"

SAVI_KEY_TISSUES = [
    "Lung",
    "Whole_Blood",
    "Spleen",
    "Artery_Aorta",
    "Artery_Tibial",
    "Artery_Coronary",
    "Skin_Sun_Exposed_Lower_leg",
    "Skin_Not_Sun_Exposed_Suprapubic",
    "Cells_EBV-transformed_lymphocytes",
]

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "STING1-ISBR-Coursework/1.0"})


def fetch_gtex_expression() -> tuple[pd.DataFrame, dict]:
    """Resolve versioned GENCODE ID from GTEx v2 API and fetch median TPM across tissues."""
    time.sleep(0.30)
    r_ref = SESSION.get(
        "https://gtexportal.org/api/v2/reference/gene",
        params={"geneId": ENSG_ID, "pageSize": 10},
        timeout=45,
    )
    r_ref.raise_for_status()
    ref_data = r_ref.json().get("data") or []
    if not ref_data:
        raise RuntimeError(f"GTEx reference/gene returned no hit for {ENSG_ID}")

    df_expr = pd.DataFrame()
    chosen_dataset = None
    chosen_gencode = None

    for dataset_id in ("gtex_v10", "gtex_v8"):
        for rec in ref_data:
            gid = rec.get("gencodeId")
            if not gid:
                continue
            time.sleep(0.30)
            r_exp = SESSION.get(
                "https://gtexportal.org/api/v2/expression/medianGeneExpression",
                params={"gencodeId": gid, "datasetId": dataset_id, "itemsPerPage": 100},
                timeout=45,
            )
            if r_exp.status_code != 200:
                continue
            items = r_exp.json().get("data") or []
            if items:
                df_expr = pd.DataFrame(items)
                chosen_dataset = dataset_id
                chosen_gencode = gid
                break
        if not df_expr.empty:
            break

    if df_expr.empty:
        raise RuntimeError(f"Could not fetch GTEx medianGeneExpression for {ENSG_ID}")

    df_expr = df_expr.sort_values("median", ascending=False).reset_index(drop=True)
    df_expr["Rank"] = df_expr.index + 1
    df_expr["Is_SAVI_Target_Tissue"] = df_expr["tissueSiteDetailId"].isin(SAVI_KEY_TISSUES)
    meta = {
        "gtex_dataset": chosen_dataset,
        "gencode_id": chosen_gencode,
        "n_tissues": len(df_expr),
        "top_tissue": str(df_expr.iloc[0]["tissueSiteDetailId"]),
        "top_median_tpm": round(float(df_expr.iloc[0]["median"]), 2),
    }
    return df_expr, meta


def extract_ntpm_dict(obj: dict, key_substring: str) -> list[tuple[str, float]]:
    """Safely extract tissue/cell -> nTPM pairs from HPA JSON regardless of minor key shifts."""
    pairs = []
    for k, v in obj.items():
        if key_substring.lower() in k.lower() and isinstance(v, dict):
            for name, val in v.items():
                try:
                    pairs.append((str(name), float(val)))
                except (TypeError, ValueError):
                    continue
    return pairs


def fetch_hpa_expression() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Fetch Human Protein Atlas JSON for ENSG00000184584 (STING1)."""
    time.sleep(0.30)
    url = f"https://www.proteinatlas.org/{ENSG_ID}.json"
    r = SESSION.get(url, timeout=60)
    r.raise_for_status()
    raw = r.json()
    (OUT / f"hpa_{ENSG_ID}_raw.json").write_text(json.dumps(raw, indent=2), encoding="utf-8")

    sc_pairs = extract_ntpm_dict(raw, "RNA single cell type specific nTPM")
    if not sc_pairs:
        sc_pairs = extract_ntpm_dict(raw, "RNA single cell")

    imm_pairs = extract_ntpm_dict(raw, "RNA blood cell specific nTPM")
    if not imm_pairs:
        imm_pairs = extract_ntpm_dict(raw, "RNA blood cell")

    tis_pairs = extract_ntpm_dict(raw, "RNA tissue specific nTPM")
    if not tis_pairs:
        tis_pairs = extract_ntpm_dict(raw, "RNA tissue")

    df_sc = pd.DataFrame(sc_pairs, columns=["Cell_Type", "nTPM"]).drop_duplicates()
    if not df_sc.empty:
        df_sc = df_sc.sort_values("nTPM", ascending=False).reset_index(drop=True)

    df_imm = pd.DataFrame(imm_pairs, columns=["Immune_Cell", "nTPM"]).drop_duplicates()
    if not df_imm.empty:
        df_imm = df_imm.sort_values("nTPM", ascending=False).reset_index(drop=True)

    df_tis = pd.DataFrame(tis_pairs, columns=["Tissue", "nTPM"]).drop_duplicates()
    if not df_tis.empty:
        df_tis = df_tis.sort_values("nTPM", ascending=False).reset_index(drop=True)
        df_tis.to_csv(OUT / "hpa_tissue_ntpm.csv", index=False)

    meta = {
        "hpa_url": url,
        "gene": raw.get("Gene"),
        "ensembl": raw.get("Ensembl"),
        "rna_tissue_specificity": raw.get("RNA tissue specificity"),
        "rna_tissue_distribution": raw.get("RNA tissue distribution"),
        "rna_single_cell_specificity": raw.get("RNA single cell type specificity"),
        "rna_blood_cell_specificity": raw.get("RNA blood cell specificity"),
        "subcellular_main_location": raw.get("Subcellular main location"),
        "subcellular_additional_location": raw.get("Subcellular additional location"),
        "discovered_ntpm_keys": [k for k in raw.keys() if "ntpm" in k.lower() or "rna" in k.lower()],
    }
    return df_sc, df_imm, meta


def build_master_table1(access_date: str) -> pd.DataFrame:
    """Merge Phase 1 (clinical/HPO) + Phase 2 (structure/FoldX) + Phase 3 (exons/gnomAD)."""
    vp = pd.read_csv(CURATED / "variant_panel_curated.csv")
    p2 = pd.read_csv(PHASE2 / "phase2_variant_structural_master.csv")
    fx = pd.read_csv(PHASE2 / "foldx_ddg_apo_vs_active.csv")
    p3 = pd.read_csv(OUT / "phase3_variants_exons_gnomad.csv")

    p3_12 = p3[p3["Panel_Set"] == "Curated_12"].copy()

    fx_piv = fx.pivot(index="Short_Name", columns="PDB", values="ddG_PerSubunit_kcal_mol").reset_index()
    fx_piv = fx_piv.rename(columns={"6NT5": "FoldX_ddG_6NT5_sub", "7SII": "FoldX_ddG_7SII_sub"})

    m = vp.merge(
        p3_12[
            [
                "Short_Name",
                "Exon_Rank",
                "GRCh38_Pos",
                "gnomAD_Variant_ID",
                "Total_AC",
                "Total_AF",
                "Total_Hom",
                "Max_Pop_Group",
                "Max_Pop_AF",
                "AF_afr",
                "AF_eas",
                "AF_nfe",
            ]
        ],
        on="Short_Name",
        how="left",
    ).merge(
        p2[
            [
                "Short_Name",
                "6NT5_Compartment",
                "6NT5_dBSA_Intra",
                "7SII_Compartment",
                "7SII_dBSA_Intra",
                "7SII_dBSA_InterMax",
                "6NT5_to_7SII_TM_Shift_A",
                "6NT5_to_7SII_LBD_Local_A",
            ]
        ],
        on="Short_Name",
        how="left",
    ).merge(fx_piv, on="Short_Name", how="left")

    m["Master_Generated_Date"] = access_date
    return m


def main() -> None:
    access_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    # 1. GTEx expression
    df_gtex, gtex_meta = fetch_gtex_expression()
    df_gtex["Access_Date"] = access_date
    df_gtex.to_csv(OUT / "gtex_sting1_median_tpm.csv", index=False)
    print("\n=== GTEx STING1 Expression: Top 10 & SAVI-Relevant Tissues ===")
    show_gtex = df_gtex[(df_gtex["Rank"] <= 10) | (df_gtex["Is_SAVI_Target_Tissue"])]
    print(show_gtex[["Rank", "tissueSiteDetailId", "median", "Is_SAVI_Target_Tissue"]].to_string(index=False))

    # 2. Human Protein Atlas expression
    df_sc, df_imm, hpa_meta = fetch_hpa_expression()
    if not df_sc.empty:
        df_sc["Access_Date"] = access_date
        df_sc.to_csv(OUT / "hpa_single_cell_ntpm.csv", index=False)
        print("\n=== HPA Single-Cell Expression (Top 12 Cell Types) ===")
        print(df_sc.head(12).to_string(index=False))
    else:
        print("\n[WARN] HPA single-cell nTPM dictionary empty — inspect hpa_ENSG00000184584_raw.json keys.")

    if not df_imm.empty:
        df_imm["Access_Date"] = access_date
        df_imm.to_csv(OUT / "hpa_immune_cell_ntpm.csv", index=False)
        print("\n=== HPA Immune-Cell Expression (Top 10) ===")
        print(df_imm.head(10).to_string(index=False))

    # 3. Merge Master Table 1
    df_master = build_master_table1(access_date)
    df_master.to_csv(OUT / "table1_master_variant_structure_phenotype.csv", index=False)
    print(f"\n[OK] Master Table 1 saved ({len(df_master)} rows, {df_master.shape[1]} cols).")

    # 4. Save Phase 3 provenance
    prov = {
        "access_date": access_date,
        "gtex": gtex_meta,
        "hpa": hpa_meta,
    }
    (OUT / "provenance_phase3.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")
    print("[OK] Phase 3 provenance saved to data/phase3/provenance_phase3.json")


if __name__ == "__main__":
    main()