#!/usr/bin/env python3
"""Phase 4A: Generate publication-ready Figure 1 (PAE + delta-pLDDT) and Figure 3 (Interfaces + FoldX + gnomAD + GTEx)."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RAW_AFDB = ROOT / "data" / "raw" / "afdb"
RAW_AF_SERVER = ROOT / "data" / "raw" / "af_server"
PHASE2 = ROOT / "data" / "phase2"
PHASE3 = ROOT / "data" / "phase3"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
    }
)

GROUP_COLORS = {
    "Classic SAVI (ILD + vasculopathy)": "#C0392B",
    "Vascular-predominant SAVI": "#E67E22",
    "SAVI (oligomerization interface)": "#8E44AD",
    "Dominant SAVI (same-site contrast)": "#8E44AD",
    "Recessive biallelic SAVI": "#2980B9",
    "AQ/HAQ hypomorphic haplotype": "#16A085",
    "VUS (early-onset SLE panel)": "#7F8C8D",
    "Benign / VUS control": "#95A5A6",
}


def load_afdb_pae() -> np.ndarray:
    files = sorted(RAW_AFDB.glob("*predicted_aligned_error*.json")) or sorted(RAW_AFDB.glob("*.json"))
    raw = json.loads(files[0].read_text(encoding="utf-8"))
    if isinstance(raw, list):
        raw = raw[0]
    key = "predicted_aligned_error" if "predicted_aligned_error" in raw else "pae"
    return np.asarray(raw[key], dtype=float)


def load_af3_dimer_pae() -> np.ndarray:
    wt_dirs = [p for p in sorted(RAW_AF_SERVER.iterdir()) if p.is_dir() and "wt_dimer" in p.name.lower()]
    full_json = sorted(wt_dirs[0].glob("*_full_data_0.json"))[0]
    return np.asarray(json.loads(full_json.read_text(encoding="utf-8"))["pae"], dtype=float)


def make_figure1() -> None:
    """Figure 1: Monomer vs. AF3-WT-dimer PAE domain-swap paradox & AF3 mutant delta-pLDDT."""
    mono_pae = load_afdb_pae()
    dim_pae = load_af3_dimer_pae()
    df_pr = pd.read_csv(PHASE2 / "af3_mutant_vs_wt_per_residue.csv")

    fig = plt.figure(figsize=(12.2, 9.2), facecolor="white")
    outer = gridspec.GridSpec(2, 1, height_ratios=[1.12, 0.95], hspace=0.40)

    # Top row: dedicated 3rd column for colorbar (zero overlap with Panel B)
    gs_top = gridspec.GridSpecFromSubplotSpec(
        1, 3, subplot_spec=outer[0], width_ratios=[1.0, 1.0, 0.045], wspace=0.22
    )

    # --- Panel A: Monomer AF-Q86WV6-F1 PAE ---
    ax_a = fig.add_subplot(gs_top[0, 0])
    ax_a.imshow(mono_pae, cmap="Greens_r", vmin=0, vmax=30, origin="upper", interpolation="nearest")
    for b in (42, 135, 154, 338):
        ax_a.axhline(b, color="black", lw=0.65, ls="--", alpha=0.65)
        ax_a.axvline(b, color="black", lw=0.65, ls="--", alpha=0.65)
    ax_a.add_patch(mpatches.Rectangle((135, 0), 19, 42, fill=False, edgecolor="#D35400", lw=1.7))
    ax_a.add_patch(mpatches.Rectangle((0, 135), 42, 19, fill=False, edgecolor="#D35400", lw=1.7))
    ax_a.set_title("A. Monomeric AF-Q86WV6-F1 PAE", loc="left", pad=22)
    ax_a.text(
        0.0, 1.02,
        "Orange boxes: B3 collapse (TM1–Conn PAE 7.36 Å vs TM1–TM2–4 9.68 Å)",
        transform=ax_a.transAxes, fontsize=7.3, color="#A04000", va="bottom", ha="left",
    )
    ax_a.set_xlabel("Scored residue (canonical Q86WV6)")
    ax_a.set_ylabel("Aligned residue")
    ax_a.set_xticks([21, 89, 145, 246, 358])
    ax_a.set_xticklabels(["TM1\n1–42", "TM2–4\n43–135", "Conn", "CBD/LBD\n155–338", "CTT"])
    ax_a.set_yticks([21, 89, 145, 246, 358])
    ax_a.set_yticklabels(["TM1", "TM2–4", "Conn", "CBD/LBD", "CTT"])

    # --- Panel B: AF3 WT Homodimer PAE ---
    ax_b = fig.add_subplot(gs_top[0, 1])
    im_b = ax_b.imshow(dim_pae, cmap="Greens_r", vmin=0, vmax=30, origin="upper", interpolation="nearest")
    ax_b.axhline(379, color="black", lw=1.3)
    ax_b.axvline(379, color="black", lw=1.3)
    ax_b.add_patch(mpatches.Rectangle((379 + 42, 0), 93, 42, fill=False, edgecolor="#C0392B", lw=1.8))
    ax_b.add_patch(mpatches.Rectangle((42, 379), 93, 42, fill=False, edgecolor="#C0392B", lw=1.8))
    ax_b.set_title("B. AF3 WT Homodimer PAE (TM1 trans swap)", loc="left", pad=22)
    ax_b.text(
        0.0, 1.02,
        "Red boxes: trans TM1–TM2–4 PAE 8.92 Å (56 contacts) | Tetramer ipTM 0.47",
        transform=ax_b.transAxes, fontsize=7.3, color="#922B21", va="bottom", ha="left",
    )
    ax_b.set_xlabel("Scored residue (Chain A: 1–379 | Chain B: 380–758)")
    ax_b.set_ylabel("Aligned residue")
    ax_b.set_xticks([190, 569])
    ax_b.set_xticklabels(["Chain A (1–379)", "Chain B (1–379)"])
    ax_b.set_yticks([190, 569])
    ax_b.set_yticklabels(["Chain A", "Chain B"])

    cax = fig.add_subplot(gs_top[0, 2])
    cbar = fig.colorbar(im_b, cax=cax)
    cbar.set_label("Expected position error (PAE, Å)", fontsize=8.2)

    # --- Panel C: AF3 Mutant vs WT Per-Residue Delta-pLDDT ---
    ax_c = fig.add_subplot(outer[1])
    sub_all = df_pr[df_pr["Canonical_Pos"] <= 340]
    ymax = max(6.8, float(sub_all["Delta_pLDDT"].max()) + 1.8)
    ymin = min(-15.8, float(sub_all["Delta_pLDDT"].min()) - 1.8)

    domain_bands = [
        (1, 20, "#EBF5FB", "N-term"),
        (21, 42, "#D6EAF8", "TM1"),
        (43, 135, "#F4F6F7", "TM2–TM4"),
        (136, 154, "#FDEDEC", "Conn"),
        (155, 338, "#F8F9F9", "CBD / LBD"),
    ]
    for x0, x1, col, lbl in domain_bands:
        ax_c.axvspan(x0, x1, color=col, alpha=0.75, zorder=0)
        ax_c.text((x0 + x1) / 2, ymax - 0.5, lbl, ha="center", va="top", fontsize=7.5, color="#34495E", fontweight="bold")

    ax_c.axhline(0, color="#2C3E50", lw=0.9, ls="--", zorder=1)

    model_styles = [
        ("sting1_n154s_dimer", "p.Asn154Ser (AD classic hinge)", "#C0392B", 1.7, "-"),
        ("sting1_v155m_dimer", "p.Val155Met (AD classic hinge)", "#E74C3C", 1.5, "--"),
        ("sting1_h72n_dimer", "p.His72Asn (AD vascular TM-linker)", "#E67E22", 1.5, "-"),
        ("sting1_r281q_dimer", "p.Arg281Gln (AD oligomer surface)", "#8E44AD", 1.2, "-"),
        ("sting1_r281w_dimer", "p.Arg281Trp (AR oligomer surface)", "#2980B9", 1.2, ":"),
        ("sting1_aq_dimer", "AQ haplotype (p.Gly230Ala + p.Arg293Gln)", "#16A085", 1.3, "-."),
    ]
    for mkey, label, col, lw, ls in model_styles:
        sub = sub_all[sub_all["AF3_Model"].str.lower() == mkey]
        ax_c.plot(sub["Canonical_Pos"], sub["Delta_pLDDT"], label=label, color=col, lw=lw, ls=ls, zorder=3)

    ax_c.annotate(
        "Connector hinge trough (aa 152)\nN154S: −13.96 | V155M: −12.87",
        xy=(152, -13.96), xytext=(172, -12.8),
        arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.0),
        fontsize=7.5, fontweight="bold", color="#922B21",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#C0392B", alpha=0.95),
    )
    ax_c.annotate(
        "H72N local drop\n(aa 72: −4.21)",
        xy=(72, -4.21), xytext=(86, -9.2),
        arrowprops=dict(arrowstyle="->", color="#E67E22", lw=1.0),
        fontsize=7.4, color="#A04000",
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#E67E22", alpha=0.95),
    )
    ax_c.annotate(
        "R281Q / R281W silent in apo dimer\n(oligomer interface absent without cGAMP)",
        xy=(281, -0.3), xytext=(222, -7.2),
        arrowprops=dict(arrowstyle="->", color="#5B2C6F", lw=0.9),
        fontsize=7.2, color="#5B2C6F",
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#8E44AD", alpha=0.95),
    )

    ax_c.set_xlim(1, 340)
    ax_c.set_ylim(ymin, ymax)
    ax_c.set_xlabel("Canonical STING1 residue position (Q86WV6; CTT 341–379 omitted for clarity)")
    ax_c.set_ylabel("ΔpLDDT (Mutant − WT dimer)")
    ax_c.set_title(
        "C. Site-specific AF3 mutant ΔpLDDT profiles localize hinge & TM-linker loosening (apo-locked, RMSD 1.41–1.50 Å to 6NT5)",
        loc="left", pad=8,
    )
    ax_c.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.22),
        ncol=3,
        frameon=True,
        facecolor="#F8F9F9",
        edgecolor="#D5D8DC",
        fontsize=7.4,
    )

    fig.subplots_adjust(left=0.065, right=0.935, top=0.93, bottom=0.115)
    fig.savefig(FIG_DIR / "Figure1_PAE_DomainSwap_and_DeltaPLDDT.png", dpi=300)
    fig.savefig(FIG_DIR / "Figure1_PAE_DomainSwap_and_DeltaPLDDT.pdf")
    plt.close(fig)
    print(f"[OK] Saved Figure 1 -> {(FIG_DIR / 'Figure1_PAE_DomainSwap_and_DeltaPLDDT.png').relative_to(ROOT)}")


def make_figure3() -> None:
    """Figure 3: Quantitative interface rewiring, FoldX audit, gnomAD ancestry, and GTEx expression."""
    t1 = pd.read_csv(PHASE3 / "table1_master_variant_structure_phenotype.csv")
    fx = pd.read_csv(PHASE2 / "foldx_ddg_apo_vs_active.csv")
    p3 = pd.read_csv(PHASE3 / "phase3_variants_exons_gnomad.csv")
    gtex = pd.read_csv(PHASE3 / "gtex_sting1_median_tpm.csv")

    fig = plt.figure(figsize=(12.8, 10.2), facecolor="white")
    gs = gridspec.GridSpec(
        2, 2,
        height_ratios=[1.05, 1.0],
        width_ratios=[1.08, 1.0],
        hspace=0.42,
        wspace=0.30,
    )

    # --- Panel A: Apo vs. Active Interface Buried Surface Area (dBSA) ---
    ax_a = fig.add_subplot(gs[0, 0])
    disp = t1.copy()
    disp["Label"] = disp["Short_Name"]
    disp.loc[disp["Short_Name"] == "R281Q", "Label"] = "R281Q/W"
    disp = disp[disp["Short_Name"] != "R281W"].reset_index(drop=True)
    y = np.arange(len(disp))
    h = 0.27

    apo_intra = disp["6NT5_dBSA_Intra"].fillna(0.0).values
    act_intra = disp["7SII_dBSA_Intra"].fillna(0.0).values
    act_inter = disp["7SII_dBSA_InterMax"].fillna(0.0).values

    ax_a.barh(y - h, apo_intra, height=h, color="#34495E", label="6NT5 apo: intra-dimer")
    ax_a.barh(y, act_intra, height=h, color="#2E86C1", label="7SII active: intra-dimer")
    ax_a.barh(y + h, act_inter, height=h, color="#C0392B", label="7SII active: inter-dimer")

    for idx, r in disp.iterrows():
        if pd.isna(r["6NT5_dBSA_Intra"]):
            ax_a.text(1.8, idx - h, "unresolved in 6NT5", va="center", fontsize=6.6, color="#7F8C8D", style="italic")

    r293_idx = disp.index[disp["Short_Name"] == "R293Q"][0]
    ax_a.text(
        103.5, r293_idx - 0.10, "−100.7 Å²\n(trans→cis)",
        va="center", ha="left", fontsize=7.0, fontweight="bold", color="#117A65",
    )
    r281_idx = disp.index[disp["Short_Name"] == "R281Q"][0]
    ax_a.annotate(
        "D301 contact (+27.6 Å²)",
        xy=(28.5, r281_idx + h), xytext=(44, r281_idx + 0.15),
        arrowprops=dict(arrowstyle="->", color="#C0392B", lw=0.85),
        va="center", fontsize=7.0, fontweight="bold", color="#922B21",
    )

    ax_a.set_yticks(y)
    ax_a.set_yticklabels([f"{r['Label']} (aa {r['Canonical_Pos']})" for _, r in disp.iterrows()])
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, 132)
    ax_a.set_xlabel("Buried surface area change, ΔBSA (Å²)")
    ax_a.set_title("A. Interface ΔBSA across apo (6NT5) and active (7SII) states", loc="left", pad=26)
    ax_a.legend(
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        ncol=3,
        frameon=True,
        facecolor="#F8F9F9",
        edgecolor="#D5D8DC",
        fontsize=6.8,
        columnspacing=0.9,
        handlelength=1.4,
    )

    # --- Panel B: FoldX 5 Apo vs Active Per-Subunit ddG ---
    ax_b = fig.add_subplot(gs[0, 1])
    fx_piv = fx.pivot(index="Short_Name", columns="PDB", values=["ddG_PerSubunit_kcal_mol", "SD_Dimer_kcal_mol"])
    fx_piv.columns = [f"{a}_{b}" for a, b in fx_piv.columns]
    fx_piv = fx_piv.reset_index().merge(t1[["Short_Name", "Clinical_Group"]], on="Short_Name", how="left")
    fx_paired = fx_piv.dropna(subset=["ddG_PerSubunit_kcal_mol_6NT5", "ddG_PerSubunit_kcal_mol_7SII"]).copy()

    ax_b.axhspan(-1.0, 1.0, color="#ECEFF1", alpha=0.75, zorder=0)
    ax_b.axvspan(-1.0, 1.0, color="#ECEFF1", alpha=0.75, zorder=0)
    ax_b.plot([-2.5, 3.6], [-2.5, 3.6], ls="--", lw=0.9, color="#7F8C8D", zorder=1)
    ax_b.axhline(0, color="#BDC3C7", lw=0.6, zorder=1)
    ax_b.axvline(0, color="#BDC3C7", lw=0.6, zorder=1)

    label_specs = {
        "V147L": (0.16, -0.10, False),
        "V155M": (-0.78, 0.42, True),
        "N154S": (-0.72, 0.25, False),
        "H72N": (0.14, -0.45, True),
        "R281Q": (-0.82, -0.48, True),
        "R281W": (0.18, -0.45, True),
        "R284S": (0.16, 0.14, False),
        "R293Q": (0.16, 0.24, False),
        "L126I": (-0.65, 0.08, False),
    }

    for _, r in fx_paired.iterrows():
        s = r["Short_Name"]
        if s == "C206Y":
            continue
        xval = r["ddG_PerSubunit_kcal_mol_6NT5"]
        yval = r["ddG_PerSubunit_kcal_mol_7SII"]
        xerr = r["SD_Dimer_kcal_mol_6NT5"] / 2.0
        yerr = r["SD_Dimer_kcal_mol_7SII"] / 2.0
        col = GROUP_COLORS.get(r["Clinical_Group"], "#34495E")
        ax_b.errorbar(xval, yval, xerr=xerr, yerr=yerr, fmt="o", color=col, ms=6.0, elinewidth=1.0, capsize=2, zorder=4)
        dx, dy, use_arrow = label_specs.get(s, (0.14, 0.14, False))
        if use_arrow:
            ax_b.annotate(
                s, xy=(xval, yval), xytext=(xval + dx, yval + dy),
                arrowprops=dict(arrowstyle="-", color=col, lw=0.75, alpha=0.8),
                fontsize=7.3, fontweight="bold", color=col, zorder=5,
            )
        else:
            ax_b.text(xval + dx, yval + dy, s, fontsize=7.3, fontweight="bold", color=col, zorder=5)

    ax_b.text(
        -2.38, 2.22,
        "Off-scale buried-core clash:\nC206Y: 6NT5 = +9.06 ± 1.22\n7SII = +15.56 ± 2.30 kcal/mol\n(rigid-backbone artifact)",
        fontsize=6.9, bbox=dict(boxstyle="round,pad=0.3", fc="#FDEDEC", ec="#8E44AD", alpha=0.95),
    )
    ax_b.text(1.25, -2.18, "Shaded bands:\n±1.0 kcal/mol\nFoldX RMSE", fontsize=7.0, color="#566573")
    ax_b.annotate(
        "TM4 lipid-facing\nfalse positive", xy=(0.14, 2.96), xytext=(1.20, 2.65),
        arrowprops=dict(arrowstyle="->", color="#7F8C8D", lw=0.8), fontsize=6.9, color="#566573",
    )

    ax_b.set_xlim(-2.5, 3.5)
    ax_b.set_ylim(-2.5, 3.6)
    ax_b.set_xlabel("FoldX ΔΔG per subunit in apo 6NT5 (kcal/mol)")
    ax_b.set_ylabel("FoldX ΔΔG per subunit in active 7SII (kcal/mol)")
    ax_b.set_title("B. FoldX 5 rigid-backbone ΔΔG misses GOF switching", loc="left", pad=10)

    # --- Panel C: gnomAD v4.1 HAQ/AQ Ancestry Stratification ---
    ax_c = fig.add_subplot(gs[1, 0])
    pops = ["afr", "eas", "amr", "sas", "nfe"]
    pop_labels = ["AFR", "EAS", "AMR", "SAS", "NFE"]
    x = np.arange(len(pops))
    w = 0.25

    alleles_plot = [
        ("R71H", "p.Arg71His (HAQ-specific)", "#2C3E50"),
        ("G230A", "p.Gly230Ala (AQ / HAQ)", "#16A085"),
        ("R293Q", "p.Arg293Gln (AQ / HAQ)", "#1ABC9C"),
    ]
    for idx, (sname, lbl, col) in enumerate(alleles_plot):
        row = p3[p3["Short_Name"] == sname].iloc[0]
        vals = [100.0 * float(row[f"AF_{p}"]) for p in pops]
        ax_c.bar(x + (idx - 1) * w, vals, width=w, color=col, label=lbl)

    # Clean vertical callout directly above the short AFR R71H bar
    ax_c.annotate(
        "AFR AQ-only excess: ~20.6%\n(R71H = 3.3% vs G230A/R293Q ≈ 24–27%)",
        xy=(-0.25, 4.0), xytext=(-0.44, 49.5),
        arrowprops=dict(arrowstyle="->", color="#117A65", lw=1.0, connectionstyle="arc3,rad=0.06"),
        fontsize=6.9, fontweight="bold", color="#0E6251",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#16A085", alpha=0.95),
    )

    # Additional gnomAD findings cleanly placed above SAS & NFE
    ax_c.text(
        2.50, 34.0,
        "Additional gnomAD v4.1 findings:\n"
        "• H232R: 87.3% global (major allele)\n"
        "• L126I: 1.22% AFR (16 hom → Benign)\n"
        "• G192V: 0.66% MID (1 hom → Benign)\n"
        "• R281W (AR, AC=11) vs R281Q (AD, AC=3)",
        fontsize=6.5, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.28", fc="#F8F9F9", ec="#95A5A6", alpha=0.95),
    )

    ax_c.set_xticks(x)
    ax_c.set_xticklabels(pop_labels)
    ax_c.set_xlim(-0.55, 4.65)
    ax_c.set_ylim(0, 62)
    ax_c.set_ylabel("gnomAD v4.1 allele frequency (%)")
    ax_c.set_xlabel("Genetic ancestry group")
    ax_c.set_title("C. Population stratification separates HAQ & African-enriched AQ", loc="left", pad=26)
    ax_c.legend(
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        ncol=3,
        frameon=True,
        facecolor="#F8F9F9",
        edgecolor="#D5D8DC",
        fontsize=6.6,
        columnspacing=0.8,
        handlelength=1.2,
    )

    # --- Panel D: GTEx v8 Tissue Expression Tropism ---
    ax_d = fig.add_subplot(gs[1, 1])
    savi_tissues = [
        "Lung", "Artery_Aorta", "Artery_Coronary", "Spleen", "Artery_Tibial",
        "Whole_Blood", "Skin_Sun_Exposed_Lower_leg", "Skin_Not_Sun_Exposed_Suprapubic",
    ]
    sub_g = gtex[(gtex["Rank"] <= 8) | (gtex["tissueSiteDetailId"].isin(savi_tissues))].copy()
    sub_g["Clean_Name"] = (
        sub_g["tissueSiteDetailId"]
        .str.replace("_", " ", regex=False)
        .str.replace("Sun Exposed Lower leg", "(Sun-exposed)", regex=False)
        .str.replace("Not Sun Exposed Suprapubic", "(Unexposed)", regex=False)
    )
    brain_med = gtex[gtex["tissueSiteDetailId"].str.startswith("Brain_")]["median"].median()
    all_med = gtex["median"].median()

    yg = np.arange(len(sub_g))
    cols = ["#C0392B" if v else "#95A5A6" for v in sub_g["Is_SAVI_Target_Tissue"]]
    ax_d.barh(yg, sub_g["median"].values, color=cols, height=0.68, zorder=2)
    ax_d.axvline(all_med, color="#2C3E50", lw=1.0, ls="--", zorder=3, label=f"54-tissue median ({all_med:.1f} TPM)")
    ax_d.axvline(brain_med, color="#2980B9", lw=1.0, ls=":", zorder=3, label=f"Brain (13 regions) median ({brain_med:.1f} TPM)")

    for idx, r in enumerate(sub_g.itertuples()):
        ax_d.text(
            r.median + 2.0, idx, f"#{r.Rank} ({r.median:.1f})",
            va="center", fontsize=6.9, color="#2C3E50", zorder=4,
            bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.75),
        )

    ax_d.set_yticks(yg)
    ax_d.set_yticklabels(sub_g["Clean_Name"])
    ax_d.invert_yaxis()
    ax_d.set_xlim(0, 174)
    ax_d.set_xlabel("GTEx v8 median expression (TPM)")
    ax_d.set_title("D. STING1 peaks in Lung & arteries (25.5× Brain)", loc="left", pad=10)

    h_savi = mpatches.Patch(color="#C0392B", label="SAVI target organ / vascular / immune")
    h_other = mpatches.Patch(color="#95A5A6", label="Other top-8 GTEx tissues")
    handles, _ = ax_d.get_legend_handles_labels()
    ax_d.legend(handles=[h_savi, h_other] + handles, loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.7)

    fig.subplots_adjust(left=0.105, right=0.98, top=0.93, bottom=0.06)
    fig.savefig(FIG_DIR / "Figure3_Interfaces_FoldX_Population_Expression.png", dpi=300)
    fig.savefig(FIG_DIR / "Figure3_Interfaces_FoldX_Population_Expression.pdf")
    plt.close(fig)
    print(f"[OK] Saved Figure 3 -> {(FIG_DIR / 'Figure3_Interfaces_FoldX_Population_Expression.png').relative_to(ROOT)}")


def main() -> None:
    make_figure1()
    make_figure3()


if __name__ == "__main__":
    main()