#!/usr/bin/env python3
"""Phase 4C: Compose PyMOL ray-traced panels into publication-ready Figure 2 (PNG + PDF)."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.image as mpimg
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
PYMOL_DIR = ROOT / "figures" / "pymol"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9.3,
        "axes.titleweight": "bold",
    }
)


def load_panel(name: str):
    path = PYMOL_DIR / name
    if not path.exists():
        raise FileNotFoundError(
            f"Missing PyMOL render: {path}\nRun `pymol -cq scripts/10_pymol_render_figure2.py` first."
        )
    return mpimg.imread(str(path))


def show_img(ax, img, title: str, subtitle: str = "") -> None:
    ax.imshow(img)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor("#D5D8DC")
        sp.set_linewidth(0.8)
    ax.set_title(title, loc="left", pad=5)
    if subtitle:
        ax.text(
            0.02, 0.03, subtitle,
            transform=ax.transAxes, fontsize=7.3, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#BDC3C7", alpha=0.92),
        )


def main() -> None:
    img_a = load_panel("panelA_6NT5_apo_overview.png")
    img_b = load_panel("panelB_8GT6_nonrotating_active.png")
    img_c = load_panel("panelC_7SII_active_tetramer.png")
    img_d = load_panel("panelD_hinge_6NT5_zoom.png")
    img_e = load_panel("panelE_oligomer_7SII_R281_zoom.png")
    img_f1 = load_panel("panelF1_R293_6NT5_trans_zoom.png")
    img_f2 = load_panel("panelF2_R293_7SII_cis_zoom.png")

    fig = plt.figure(figsize=(13.2, 8.8), facecolor="white")
    gs = gridspec.GridSpec(2, 3, height_ratios=[1.0, 1.0], wspace=0.06, hspace=0.18)

    show_img(
        fig.add_subplot(gs[0, 0]), img_a,
        "A. Apo inactive dimer (PDB 6NT5, 4.10 Å)",
        "Crossover connector; R293 clamped in trans\n(TM-aligned reference state)",
    )
    show_img(
        fig.add_subplot(gs[0, 1]), img_b,
        "B. Non-rotating active dimer (PDB 8GT6, 3.47 Å)",
        "HB3089 agonist (gold); LBD rotation = 0.0°\n(N154 lock loosened: 3.1 → 4.4 Å)",
    )
    show_img(
        fig.add_subplot(gs[0, 2]), img_c,
        "C. Rotated active tetramer (PDB 7SII, 3.45 Å)",
        "cGAMP + C53 (gold); LBD rotation = 173.3°\n(Lateral A/B–C/D oligomer interface formed)",
    )
    show_img(
        fig.add_subplot(gs[1, 0]), img_d,
        "D. Connector–LBD hinge (6NT5)",
        "Symmetric N154–N154 H-bond (3.1 Å)\nV147 / V155 intra-dimer hydrophobic lock",
    )
    show_img(
        fig.add_subplot(gs[1, 1]), img_e,
        "E. Oligomer interface (7SII)",
        "Inter-dimer R281–D301 salt bridge (3.5 Å)\nR284 hub (D205/E282/E286); buried C206",
    )

    gs_f = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 2], wspace=0.03)
    show_img(
        fig.add_subplot(gs_f[0, 0]), img_f1,
        "F. R293 trans (6NT5)",
        "ΔBSA = 101.8 Å²\n(Ch B P11–P13/E149)",
    )
    show_img(
        fig.add_subplot(gs_f[0, 1]), img_f2,
        "vs. cis (7SII)",
        "ΔBSA = 1.1 Å²\n(Ch A P11 / self-chain)",
    )

    legend_items = [
        mpatches.Patch(color="#C72929", label="Classic SAVI hinge (V147L, N154S, V155M)"),
        mpatches.Patch(color="#E67E22", label="Vascular TM-linker (H72N)"),
        mpatches.Patch(color="#8E44AD", label="Oligomerization cluster (C206Y, R281Q/W, R284S)"),
        mpatches.Patch(color="#16A085", label="AQ hypomorphic modifier (G230A, R293Q)"),
        mpatches.Patch(color="#738087", label="Controls / VUS (L126I, G192V)"),
        mpatches.Patch(color="#F2C40F", label="Agonist / modulator (cGAMP, C53, HB3089)"),
    ]
    fig.legend(
        handles=legend_items,
        loc="lower center",
        ncol=3,
        frameon=True,
        facecolor="#F8F9F9",
        edgecolor="#BDC3C7",
        fontsize=7.8,
        bbox_to_anchor=(0.5, 0.008),
    )

    fig.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.095)
    fig.savefig(FIG_DIR / "Figure2_STING1_3D_Conformational_Interfaces.png", dpi=300)
    fig.savefig(FIG_DIR / "Figure2_STING1_3D_Conformational_Interfaces.pdf")
    plt.close(fig)
    print(f"[OK] Composed Figure 2 -> {(FIG_DIR / 'Figure2_STING1_3D_Conformational_Interfaces.png').relative_to(ROOT)}")


if __name__ == "__main__":
    main()