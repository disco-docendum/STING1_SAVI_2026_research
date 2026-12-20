#!/usr/bin/env python3
"""Phase 1B: Curate STING1 variant panel, live ClinVar records, HPO labels, and exons."""

from __future__ import annotations

import json
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
CURATED = ROOT / "data" / "curated"
CURATED.mkdir(parents=True, exist_ok=True)

TRANSCRIPT = "NM_198282.4"
ENSEMBL_TX = "ENST00000330794"

# Curated 12-variant panel covering all structural regions, inheritance modes, and modifiers
VARIANT_PANEL = [
    (72, "c.214C>A", "p.His72Asn", "H72N", "", "TM2-TM3 linker (B2)", "AD", "Vascular-predominant SAVI", "HP:0200029;HP:0009710;HP:0200042", "HP:0006530", "Lin 2021 (PMID:33833757); Infevers:2764"),
    (126, "c.376C>A", "p.Leu126Ile", "L126I", "", "TM4 bundle (B2)", "N/A", "Benign / VUS control", "", "HP:0006530;HP:0200029", "ClinVar (VCV000475205)"),
    (147, "c.439G>C", "p.Val147Leu", "V147L", "rs587777611", "Connector helix (B3)", "AD", "Classic SAVI (ILD + vasculopathy)", "HP:0006530;HP:0200029;HP:0001009;HP:0200042;HP:0001945", "HP:0002725", "Liu 2014 (PMID:25029335)"),
    (154, "c.461A>G", "p.Asn154Ser", "N154S", "", "Connector-LBD hinge (B3)", "AD", "Classic SAVI (ILD + vasculopathy)", "HP:0006530;HP:0200029;HP:0001009;HP:0200042", "HP:0002725;HP:0003493", "Liu 2014 (PMID:25029335)"),
    (155, "c.463G>A", "p.Val155Met", "V155M", "", "Connector-LBD hinge (B1)", "AD", "Classic SAVI (ILD + vasculopathy)", "HP:0006530;HP:0200029;HP:0001009;HP:0200042;HP:0001945", "HP:0002725;HP:0003493", "Liu 2014 (PMID:25029335)"),
    (192, "c.575G>T", "p.Gly192Val", "G192V", "rs201096097", "CBD core/surface (B1)", "Uncertain", "VUS (early-onset SLE panel)", "HP:0002725", "HP:0006530", "Dasdemir 2022 (PMID:35086391)"),
    (206, "c.617G>A", "p.Cys206Tyr", "C206Y", "", "CBD lateral surface (B1)", "AD", "SAVI (oligomerization interface)", "HP:0006530;HP:0200029;HP:0001945", "", "Melki 2017 (PMID:28087229); Infevers:1639"),
    (230, "c.689G>C", "p.Gly230Ala", "G230A", "rs78233829", "CBD lid/loop (B1)", "Modifier", "AQ/HAQ hypomorphic haplotype", "", "", "Jin 2011 (PMID:21248775); Riley 2026 (PMID:42125311; PMC13159526)"),
    (281, "c.842G>A", "p.Arg281Gln", "R281Q", "", "CBD oligomer interface (B1)", "AD", "Dominant SAVI (same-site contrast)", "HP:0006530;HP:0009710;HP:0200042", "", "Melki 2017 (PMID:28087229); Karacan 2019 (PMID:30783801)"),
    (281, "c.841C>T", "p.Arg281Trp", "R281W", "", "CBD oligomer interface (B1)", "AR", "Recessive biallelic SAVI", "HP:0200029;HP:0001508;HP:0006530", "", "Lin 2020 (PMID:32673614); Alghamdi 2021 (PMID:33488593)"),
    (284, "c.852G>C", "p.Arg284Ser", "R284S", "", "CBD oligomer interface (B1)", "AD", "SAVI (oligomerization interface)", "HP:0006530;HP:0200029;HP:0001945", "", "Konno 2018 (PMID:29694889)"),
    (293, "c.878G>A", "p.Arg293Gln", "R293Q", "rs7380824", "CBD N-term groove (B1)", "Modifier", "AQ/HAQ hypomorphic haplotype", "", "", "Jin 2011 (PMID:21248775); Riley 2026 (PMID:42125311; PMC13159526)"),
]

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "STING1-ISBR-Coursework/1.0"})
NCBI_SLEEP = 0.40  # Keep safely under NCBI's 3 requests/sec cap without API key


def fetch_clinvar(c_hgvs: str, p_hgvs_3: str) -> dict | None:
    queries = [
        f'"{TRANSCRIPT}:{c_hgvs}"[Variant Name]',
        f'STING1[Gene Name] AND "{p_hgvs_3}"',
    ]
    seen_uids: set[str] = set()
    for q in queries:
        time.sleep(NCBI_SLEEP)
        r = SESSION.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={"db": "clinvar", "term": q, "retmode": "json", "retmax": 10},
            timeout=30,
        )
        r.raise_for_status()
        idlist = [
            u for u in r.json().get("esearchresult", {}).get("idlist", [])
            if u not in seen_uids
        ]
        if not idlist:
            continue
        seen_uids.update(idlist)

        time.sleep(NCBI_SLEEP)
        s = SESSION.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
            params={"db": "clinvar", "id": ",".join(idlist), "retmode": "json"},
            timeout=30,
        )
        s.raise_for_status()
        res = s.json().get("result", {})

        for uid in idlist:
            rec = res.get(uid, {})
            title = rec.get("title", "")
            # Fail-fast guard: require exact cDNA and protein HGVS match
            if c_hgvs in title and f"({p_hgvs_3})" in title:
                germ = rec.get("germline_classification", {})
                vset = rec.get("variation_set") or [{}]
                xrefs = vset[0].get("variation_xrefs") or []
                rsids = [
                    f"rs{x['db_id']}"
                    for x in xrefs
                    if str(x.get("db_source", "")).lower() == "dbsnp" and x.get("db_id")
                ]
                return {
                    "clinvar_uid": uid,
                    "clinvar_accession": rec.get("accession_version") or rec.get("accession") or "",
                    "clinvar_title": title,
                    "clinvar_dbsnp": ";".join(rsids),
                    "clinvar_classification": germ.get("description"),
                    "clinvar_review_status": germ.get("review_status"),
                    "clinvar_last_evaluated": germ.get("last_evaluated"),
                }
    return None

def verify_hpo(hpo_id: str) -> dict:
    time.sleep(0.20)
    iri = f"http://purl.obolibrary.org/obo/{hpo_id.replace(':', '_')}"
    r = SESSION.get(
        "https://www.ebi.ac.uk/ols4/api/ontologies/hp/terms",
        params={"iri": iri},
        timeout=30,
    )
    r.raise_for_status()
    terms = r.json().get("_embedded", {}).get("terms", [])
    if not terms:
        return {"hpo_id": hpo_id, "label": "NOT_FOUND", "is_obsolete": None}
    t = terms[0]
    return {
        "hpo_id": hpo_id,
        "label": t.get("label"),
        "is_obsolete": t.get("is_obsolete"),
    }


def fetch_ensembl_exons(transcript_id: str) -> pd.DataFrame:
    time.sleep(0.30)
    r = SESSION.get(
        f"https://rest.ensembl.org/lookup/id/{transcript_id}",
        params={"expand": 1},
        headers={"Accept": "application/json"},
        timeout=30,
    )
    r.raise_for_status()
    data = r.json()
    exons = data.get("Exon", [])
    strand = data.get("strand", -1)
    rows = []
    for idx, ex in enumerate(exons, start=1):
        rows.append(
            {
                "transcript_id": f"{data.get('id')}.{data.get('version')}",
                "assembly": data.get("assembly_name"),
                "chrom": data.get("seq_region_name"),
                "strand": strand,
                "exon_rank": idx,
                "exon_id": ex.get("id"),
                "start": ex.get("start"),
                "end": ex.get("end"),
                "length_bp": ex.get("end") - ex.get("start") + 1,
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    access_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    # 1. Verify variant residues against fetched UniProt sequence (fail-fast)
    fasta_lines = (CURATED / "Q86WV6_canonical.fasta").read_text(encoding="utf-8").splitlines()
    wt_seq = "".join(line.strip() for line in fasta_lines if not line.startswith(">"))

    rows = []
    audit_misses = []

    for row in VARIANT_PANEL:
        pos, c_hgvs, p_hgvs_3, p_short, dbsnp, region, moi, grp, hpo_p, hpo_a, ref = row
        assert wt_seq[pos - 1] == p_short[0], (
            f"WT mismatch for {p_short}: UniProt has {wt_seq[pos - 1]} at {pos}"
        )

        cv = fetch_clinvar(c_hgvs, p_hgvs_3)
        if cv is None:
            audit_misses.append({"c_hgvs": c_hgvs, "p_hgvs": p_hgvs_3, "reason": "No ClinVar hit"})
            cv = {
                "clinvar_uid": "",
                "clinvar_accession": "",
                "clinvar_title": "",
                "clinvar_classification": "Not in ClinVar (check literature/gnomAD)",
                "clinvar_review_status": "",
                "clinvar_last_evaluated": "",
            }

        rows.append(
            {
                "Canonical_Pos": pos,
                "HGVS_cDNA": f"{TRANSCRIPT}:{c_hgvs}",
                "HGVS_Protein": f"({p_hgvs_3})",
                "Short_Name": p_short,
                "dbSNP": dbsnp or cv.get("clinvar_dbsnp", ""),
                "Structural_Region": region,
                "MOI": moi,
                "Clinical_Group": grp,
                "HPO_Present": hpo_p,
                "HPO_Absent": hpo_a,
                "Primary_Literature": ref,
                "ClinVar_Accession": cv["clinvar_accession"],
                "ClinVar_Title": cv["clinvar_title"],
                "ClinVar_Classification": cv["clinvar_classification"],
                "ClinVar_Review_Status": cv["clinvar_review_status"],
                "ClinVar_Last_Evaluated": cv["clinvar_last_evaluated"],
                "Access_Date": access_date,
            }
        )
        print(f"[OK] {p_short:5s} -> {cv['clinvar_accession'] or 'NO_HIT'} ({cv['clinvar_classification']})")

    pd.DataFrame(rows).to_csv(CURATED / "variant_panel_curated.csv", index=False)
    pd.DataFrame(audit_misses).to_csv(CURATED / "clinvar_audit_rejected.csv", index=False)

    # 2. Verify all unique HPO IDs via EBI OLS4
    all_hpo = sorted(
        {
            term
            for r in VARIANT_PANEL
            for field in (r[8], r[9])
            for term in field.split(";")
            if term.strip()
        }
    )
    hpo_rows = [verify_hpo(h) | {"access_date": access_date} for h in all_hpo]
    pd.DataFrame(hpo_rows).to_csv(CURATED / "hpo_verified.csv", index=False)
    print(f"[OK] Verified {len(hpo_rows)} HPO terms via EBI OLS4.")

    # 3. Fetch Ensembl exon structure for transcript survival / NMD context
    df_exons = fetch_ensembl_exons(ENSEMBL_TX)
    df_exons["access_date"] = access_date
    df_exons.to_csv(CURATED / "sting1_exons.csv", index=False)
    print(f"[OK] Saved {len(df_exons)} exons for {df_exons['transcript_id'].iloc[0]}.")


if __name__ == "__main__":
    main()