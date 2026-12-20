#!/usr/bin/env python3
"""Phase 3A: Ensembl exon/NMD mapping, GRCh38 verification, and gnomAD v4.1 stratification."""

from __future__ import annotations

import json
import re
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
CURATED = ROOT / "data" / "curated"
OUT = ROOT / "data" / "phase3"
OUT.mkdir(parents=True, exist_ok=True)

ENSEMBL_TX = "ENST00000330794"
GENE_SYMBOL = "STING1"
GNOMAD_URL = "https://gnomad.broadinstitute.org/api"
GNOMAD_DATASET = "gnomad_r4"

# Common population reference alleles to track alongside the 12-variant panel
EXTRA_POP_ALLELES = [
    ("R71H", 71, "c.212G>A", "(p.Arg71His)", "rs11554776", "HAQ haplotype founder allele"),
    ("H232R", 232, "c.695A>G", "(p.His232Arg)", "rs1131769", "Common reference allele (present in 7SII/8FLM)"),
]

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
POP_ORDER = ["afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas"]

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "STING1-ISBR-Coursework/1.0"})


def ensembl_get(path: str, params: dict | None = None, sleep_sec: float = 0.25) -> dict | str:
    time.sleep(sleep_sec)
    r = SESSION.get(
        f"https://rest.ensembl.org{path}",
        params=params,
        headers={"Accept": "application/json"},
        timeout=45,
    )
    r.raise_for_status()
    return r.json()

def parse_cdna_snv(hgvs_c: str) -> tuple[int, str, str]:
    m = re.search(r"c\.(\d+)([ACGT])>([ACGT])", hgvs_c)
    if not m:
        raise ValueError(f"Cannot parse SNV from HGVS cDNA: {hgvs_c}")
    return int(m.group(1)), m.group(2), m.group(3)

def compute_coding_exon_architecture(tx_data: dict) -> tuple[pd.DataFrame, dict]:
    """Compute coding intervals (CDS nt) per exon and the 50-55 nt NMD escape boundary."""
    strand = int(tx_data["strand"])
    tr = tx_data["Translation"]
    cds_g_start, cds_g_end = int(tr["start"]), int(tr["end"])
    exons = tx_data["Exon"]

    rows = []
    cds_cursor = 1
    coding_exons = []

    for rank, ex in enumerate(exons, start=1):
        es, ee = int(ex["start"]), int(ex["end"])
        ov_s, ov_e = max(es, cds_g_start), min(ee, cds_g_end)
        if ov_s <= ov_e:
            cds_len = ov_e - ov_s + 1
            c_start = cds_cursor
            c_end = cds_cursor + cds_len - 1
            cds_cursor += cds_len
            coding_exons.append((rank, c_start, c_end, cds_len))
        else:
            cds_len, c_start, c_end = 0, None, None

        rows.append(
            {
                "Transcript_ID": f"{tx_data['id']}.{tx_data['version']}",
                "Assembly": tx_data.get("assembly_name"),
                "Chrom": str(tx_data.get("seq_region_name")),
                "Strand": strand,
                "Exon_Rank": rank,
                "Exon_ID": ex["id"],
                "Genomic_Start": es,
                "Genomic_End": ee,
                "Exon_Len_bp": ee - es + 1,
                "CDS_Len_bp": cds_len,
                "CDS_Start_nt": c_start,
                "CDS_End_nt": c_end,
                "Is_Coding": cds_len > 0,
            }
        )

    df_arch = pd.DataFrame(rows)
    total_cds_bp = sum(x[3] for x in coding_exons)
    last_ex_rank, last_c_start, last_c_end, _ = coding_exons[-1]
    penult_ex_rank, penult_c_start, penult_c_end, _ = coding_exons[-2]

    # Last exon-exon junction lies immediately after penult_c_end (= last_c_start - 1)
    # Canonical NMD escape zone: <=50-55 nt upstream of the last exon-exon junction + entire last exon
    nmd_escape_55_nt = penult_c_end - 55 + 1
    nmd_escape_50_nt = penult_c_end - 50 + 1

    nmd_meta = {
        "transcript_id": f"{tx_data['id']}.{tx_data['version']}",
        "total_exons": len(exons),
        "coding_exons": [x[0] for x in coding_exons],
        "total_cds_bp_incl_stop": total_cds_bp,
        "penultimate_coding_exon": penult_ex_rank,
        "last_coding_exon": last_ex_rank,
        "last_exon_exon_junction_after_c_nt": penult_c_end,
        "nmd_escape_start_55nt_rule_c_nt": nmd_escape_55_nt,
        "nmd_escape_start_50nt_rule_c_nt": nmd_escape_50_nt,
        "nmd_escape_start_55nt_rule_aa": (nmd_escape_55_nt - 1) // 3 + 1,
        "nmd_escape_start_50nt_rule_aa": (nmd_escape_50_nt - 1) // 3 + 1,
    }
    return df_arch, nmd_meta

def map_cds_to_grch38(cpos: int, c_ref: str, c_alt: str, strand: int) -> dict:
    """Map 1-based CDS nt to GRCh38 coordinate and verify genomic reference base via Ensembl."""
    m = ensembl_get(f"/map/cds/{ENSEMBL_TX}/{cpos}..{cpos}")
    mappings = m.get("mappings") or []
    if not mappings:
        raise RuntimeError(f"Ensembl map/cds returned no mapping for {ENSEMBL_TX} c.{cpos}")
    mp = mappings[0]
    chrom = str(mp["seq_region_name"])
    gpos = int(mp["start"])

    g_ref = COMPLEMENT[c_ref] if strand == -1 else c_ref
    g_alt = COMPLEMENT[c_alt] if strand == -1 else c_alt

    # Fail-fast verification of GRCh38 forward-strand reference nucleotide
    seq_resp = ensembl_get(f"/sequence/region/human/{chrom}:{gpos}..{gpos}:1")
    actual_ref = str(seq_resp.get("seq", "")).upper()
    if actual_ref != g_ref:
        raise ValueError(
            f"GRCh38 reference mismatch at chr{chrom}:{gpos} for c.{cpos}{c_ref}>{c_alt}: "
            f"expected {g_ref}, Ensembl returned {actual_ref}"
        )

    return {
        "Chrom": chrom,
        "GRCh38_Pos": gpos,
        "GRCh38_Ref": g_ref,
        "GRCh38_Alt": g_alt,
        "gnomAD_Variant_ID": f"{chrom}-{gpos}-{g_ref}-{g_alt}",
    }

def gnomad_post(query: str, variables: dict, sleep_sec: float = 0.50) -> dict:
    time.sleep(sleep_sec)
    r = SESSION.post(
        GNOMAD_URL,
        json={"query": query, "variables": variables},
        headers={"Content-Type": "application/json"},
        timeout=60,
    )
    try:
        payload = r.json()
    except ValueError:
        payload = {}
    if r.status_code >= 400:
        err_msg = payload.get("errors") or r.text[:400]
        raise RuntimeError(f"gnomAD HTTP {r.status_code}: {err_msg}")
    if payload.get("errors"):
        msgs = "; ".join(e.get("message", str(e)) for e in payload["errors"])
        raise RuntimeError(f"gnomAD GraphQL error: {msgs}")
    return payload.get("data", {})

def fetch_gnomad_constraint(gene_symbol: str) -> dict:
    query = """
    query GeneConstraint($gene_symbol: String!, $reference_genome: ReferenceGenomeId!) {
      gene(gene_symbol: $gene_symbol, reference_genome: $reference_genome) {
        gene_id
        symbol
        canonical_transcript_id
        gnomad_constraint {
          exp_lof
          obs_lof
          oe_lof
          oe_lof_lower
          oe_lof_upper
          pli
          lof_z
          exp_mis
          obs_mis
          oe_mis
          oe_mis_lower
          oe_mis_upper
          mis_z
          exp_syn
          obs_syn
          oe_syn
          syn_z
          flags
        }
      }
    }
    """
    data = gnomad_post(query, {"gene_symbol": gene_symbol, "reference_genome": "GRCh38"})
    gene = data.get("gene") or {}
    con = gene.get("gnomad_constraint") or {}
    return {
        "gene_id": gene.get("gene_id"),
        "gene_symbol": gene.get("symbol"),
        "canonical_transcript_id": gene.get("canonical_transcript_id"),
        **con,
    }

def fetch_gnomad_variant(variant_id: str) -> dict | None:
    """Query gnomAD v4.1 exome + genome counts (computing AF from AC/AN)."""
    query = """
    query VariantCounts($variantId: String!, $dataset: DatasetId!) {
      variant(variantId: $variantId, dataset: $dataset) {
        variant_id
        rsids
        exome {
          ac
          an
          homozygote_count
          filters
          populations {
            id
            ac
            an
          }
        }
        genome {
          ac
          an
          homozygote_count
          filters
          populations {
            id
            ac
            an
          }
        }
      }
    }
    """
    try:
        data = gnomad_post(query, {"variantId": variant_id, "dataset": GNOMAD_DATASET})
    except RuntimeError as exc:
        if "not found" in str(exc).lower():
            return None
        raise
    return data.get("variant")

def summarize_gnomad_record(rec: dict | None) -> dict:
    if rec is None:
        out = {
            "Observed_in_gnomAD_v4": False,
            "gnomAD_rsIDs": "",
            "Exome_AC": 0,
            "Exome_AN": 0,
            "Genome_AC": 0,
            "Genome_AN": 0,
            "Total_AC": 0,
            "Total_AN": 0,
            "Total_AF": 0.0,
            "Total_Hom": 0,
            "Max_Pop_Group": "Absent",
            "Max_Pop_AF": 0.0,
            "Filter_Flags": "Absent",
        }
        for p in POP_ORDER:
            out[f"AF_{p}"] = 0.0
        return out

    ex = rec.get("exome") or {}
    ge = rec.get("genome") or {}
    ex_ac, ex_an, ex_hom = int(ex.get("ac") or 0), int(ex.get("an") or 0), int(ex.get("homozygote_count") or 0)
    ge_ac, ge_an, ge_hom = int(ge.get("ac") or 0), int(ge.get("an") or 0), int(ge.get("homozygote_count") or 0)
    tot_ac = ex_ac + ge_ac
    tot_an = ex_an + ge_an
    tot_hom = ex_hom + ge_hom
    tot_af = (tot_ac / tot_an) if tot_an > 0 else 0.0

    # Aggregate major ancestry groups (ignoring sex-stratified sub-IDs like "afr_XX")
    pop_ac = {p: 0 for p in POP_ORDER}
    pop_an = {p: 0 for p in POP_ORDER}
    for callset in (ex, ge):
        for pop in callset.get("populations") or []:
            pid = str(pop.get("id", "")).lower()
            if pid in pop_ac:
                pop_ac[pid] += int(pop.get("ac") or 0)
                pop_an[pid] += int(pop.get("an") or 0)

    pop_afs = {p: (pop_ac[p] / pop_an[p]) if pop_an[p] > 0 else 0.0 for p in POP_ORDER}
    max_pop = max(POP_ORDER, key=lambda p: pop_afs[p])
    filters = sorted(set((ex.get("filters") or []) + (ge.get("filters") or [])))

    out = {
        "Observed_in_gnomAD_v4": True,
        "gnomAD_rsIDs": ";".join(rec.get("rsids") or []),
        "Exome_AC": ex_ac,
        "Exome_AN": ex_an,
        "Genome_AC": ge_ac,
        "Genome_AN": ge_an,
        "Total_AC": tot_ac,
        "Total_AN": tot_an,
        "Total_AF": round(tot_af, 7),
        "Total_Hom": tot_hom,
        "Max_Pop_Group": max_pop if pop_afs[max_pop] > 0 else "None",
        "Max_Pop_AF": round(pop_afs[max_pop], 6),
        "Filter_Flags": ";".join(filters) if filters else "PASS",
    }
    for p in POP_ORDER:
        out[f"AF_{p}"] = round(pop_afs[p], 6)
    return out


def main() -> None:
    access_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    # 1. Ensembl coding exon architecture & NMD 50-55 nt boundary
    tx_data = ensembl_get(f"/lookup/id/{ENSEMBL_TX}", params={"expand": 1})
    strand = int(tx_data["strand"])
    df_arch, nmd_meta = compute_coding_exon_architecture(tx_data)
    df_arch["Access_Date"] = access_date
    df_arch.to_csv(OUT / "sting1_coding_exon_architecture.csv", index=False)
    (OUT / "sting1_nmd_boundary_audit.json").write_text(
        json.dumps(nmd_meta | {"access_date": access_date}, indent=2),
        encoding="utf-8",
    )
    print(
        f"[OK] Coding exon architecture saved ({len(df_arch)} exons; "
        f"NMD escape >= c.{nmd_meta['nmd_escape_start_55nt_rule_c_nt']} / aa {nmd_meta['nmd_escape_start_55nt_rule_aa']})."
    )

    # 2. gnomAD v4.1 gene-level constraint
    constraint = fetch_gnomad_constraint(GENE_SYMBOL)
    constraint["dataset"] = GNOMAD_DATASET
    constraint["access_date"] = access_date
    (OUT / "gnomad_sting1_constraint.json").write_text(json.dumps(constraint, indent=2), encoding="utf-8")
    print(
        f"[OK] gnomAD constraint: pLI={constraint.get('pLI')}, "
        f"LOEUF(oe_lof_upper)={constraint.get('oe_lof_upper')}, "
        f"oe_mis_upper={constraint.get('oe_mis_upper')}"
    )

    # 3. Map curated 12 variants + 2 common reference alleles (R71H, H232R)
    vp = pd.read_csv(CURATED / "variant_panel_curated.csv")
    query_items = []
    for _, r in vp.iterrows():
        query_items.append(
            {
                "Panel_Set": "Curated_12",
                "Short_Name": r["Short_Name"],
                "Canonical_Pos": int(r["Canonical_Pos"]),
                "HGVS_cDNA": r["HGVS_cDNA"],
                "HGVS_Protein": r["HGVS_Protein"],
                "Clinical_Group": r["Clinical_Group"],
                "MOI": r["MOI"],
            }
        )
    for sname, pos, c_hgvs, p_hgvs, rsid, desc in EXTRA_POP_ALLELES:
        query_items.append(
            {
                "Panel_Set": "Population_Ref",
                "Short_Name": sname,
                "Canonical_Pos": pos,
                "HGVS_cDNA": f"NM_198282.4:{c_hgvs}",
                "HGVS_Protein": p_hgvs,
                "Clinical_Group": desc,
                "MOI": "Polymorphism",
            }
        )

    rows = []
    audit_absent = []
    coding_df = df_arch[df_arch["Is_Coding"]].copy()

    for item in query_items:
        cpos, c_ref, c_alt = parse_cdna_snv(item["HGVS_cDNA"])
        gmap = map_cds_to_grch38(cpos, c_ref, c_alt, strand)

        ex_match = coding_df[(coding_df["CDS_Start_nt"] <= cpos) & (coding_df["CDS_End_nt"] >= cpos)]
        exon_rank = int(ex_match["Exon_Rank"].iloc[0]) if not ex_match.empty else None
        dist_to_last_eej = nmd_meta["last_exon_exon_junction_after_c_nt"] - cpos
        ptc_nmd_zone = (
            "NMD-sensitive (if PTC)" if dist_to_last_eej >= 55 else "NMD-escape (<=55 nt or terminal exon)"
        )

        rec = fetch_gnomad_variant(gmap["gnomAD_Variant_ID"])
        gsum = summarize_gnomad_record(rec)
        if not gsum["Observed_in_gnomAD_v4"]:
            audit_absent.append(
                {
                    "Short_Name": item["Short_Name"],
                    "gnomAD_Variant_ID": gmap["gnomAD_Variant_ID"],
                    "Note": "Absent from gnomAD v4.1 exomes and genomes (PM2_Supporting compatible)",
                }
            )

        rows.append(
            {
                **item,
                "CDS_nt": cpos,
                "Exon_Rank": exon_rank,
                "Dist_to_Last_EEJ_nt": dist_to_last_eej,
                "PTC_NMD_Zone_Context": ptc_nmd_zone,
                **gmap,
                **gsum,
                "Access_Date": access_date,
            }
        )
        print(
            f"[OK] {item['Short_Name']:5s} | Exon {exon_rank} | {gmap['gnomAD_Variant_ID']:18s} | "
            f"AC={gsum['Total_AC']:7d} | AF={gsum['Total_AF']:.6f} | Hom={gsum['Total_Hom']:6d} | "
            f"MaxPop={gsum['Max_Pop_Group']}({gsum['Max_Pop_AF']:.5f})"
        )

    df_out = pd.DataFrame(rows)
    df_out.to_csv(OUT / "phase3_variants_exons_gnomad.csv", index=False)
    pd.DataFrame(audit_absent).to_csv(OUT / "gnomad_absent_audit.csv", index=False)
    print(f"\n[OK] Saved {len(df_out)} variants to {(OUT / 'phase3_variants_exons_gnomad.csv').relative_to(ROOT)}")


if __name__ == "__main__":
    main()