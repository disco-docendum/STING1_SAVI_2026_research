#!/usr/bin/env python3
"""Phase 4B: Reproducible PyMOL 3D renderer for Figure 2 panels and master .pse session.

Run headless from repository root:
    python scripts/10_pymol_render_figure2.py
or:
    pymol -cq scripts/10_pymol_render_figure2.py
Or inside PyMOL GUI (after `cd /path/to/sting1_isbr`):
    run scripts/10_pymol_render_figure2.py
"""

from __future__ import annotations

from pathlib import Path
from pymol import cmd

ROOT = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
RAW_PDB = ROOT / "data" / "raw" / "pdb"
RAW_AF_SERVER = ROOT / "data" / "raw" / "af_server"
OUT_PYMOL = ROOT / "figures" / "pymol"
OUT_PYMOL.mkdir(parents=True, exist_ok=True)

RAY_W, RAY_H = 1800, 1500
DPI = 300

COLORS = {
    "ch_a_apo": [0.76, 0.81, 0.86],       # Cool slate blue-grey
    "ch_b_apo": [0.88, 0.84, 0.78],       # Warm stone beige
    "ch_a_act": [0.62, 0.77, 0.88],       # Light steel blue (Dimer 1 chain A)
    "ch_b_act": [0.80, 0.88, 0.94],       # Pale ice blue (Dimer 1 chain B)
    "ch_c_act": [0.91, 0.76, 0.65],       # Soft peach (Dimer 2 chain C)
    "ch_d_act": [0.95, 0.86, 0.78],       # Pale sand (Dimer 2 chain D)
    "classic_hinge": [0.78, 0.16, 0.16],  # Crimson: V147, N154, V155
    "vascular_tm": [0.90, 0.49, 0.13],    # Orange: H72
    "oligo_site": [0.56, 0.27, 0.68],     # Purple: C206, R281, R284
    "aq_mod": [0.09, 0.63, 0.52],         # Teal: G230, R293
    "control_vus": [0.45, 0.50, 0.53],    # Grey: L126, G192
    "ligand_gold": [0.95, 0.77, 0.06],    # Gold: cGAMP / C53 / HB3089
    "partner_dark": [0.18, 0.25, 0.34],   # Dark navy for key contact partners
}


def setup_publication_style() -> None:
    cmd.reinitialize()
    cmd.set("cif_use_auth", 1)            # Match BioPython auth_asym_id / auth_seq_id numbering
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("orthoscopic", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_trace_mode", 1)          # Crisp ink outline on cartoon/spheres
    cmd.set("ray_trace_gain", 0.08)
    cmd.set("ray_shadows", 0)             # Clean flat shadows for multi-panel figures
    cmd.set("ambient", 0.35)
    cmd.set("direct", 0.60)
    cmd.set("specular", 0.20)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("cartoon_loop_radius", 0.22)
    cmd.set("cartoon_oval_length", 1.15)
    cmd.set("cartoon_oval_width", 0.28)
    cmd.set("sphere_scale", 0.65)
    cmd.set("stick_radius", 0.18)
    cmd.set("dash_radius", 0.09)
    cmd.set("dash_gap", 0.22)
    cmd.set("dash_color", "black")
    cmd.set("depth_cue", 0)

    for name, rgb in COLORS.items():
        cmd.set_color(name, rgb)


def highlight_variants_on(obj: str, chains: str = "A+B") -> None:
    """Show curated variant CA spheres colored by clinical/mechanistic class."""
    sel_base = f"{obj} and polymer.protein and chain {chains}"
    groups = [
        ("classic_hinge", "147+154+155"),
        ("vascular_tm", "72"),
        ("oligo_site", "206+281+284"),
        ("aq_mod", "230+293"),
        ("control_vus", "126+192"),
    ]
    for col, resi in groups:
        s = f"{sel_base} and resi {resi} and name CA"
        cmd.show("spheres", s)
        cmd.color(col, s)


def render_png(filename: str, width: int = RAY_W, height: int = RAY_H) -> None:
    out_path = OUT_PYMOL / filename
    cmd.ray(width, height)
    cmd.png(str(out_path), width=width, height=height, dpi=DPI, ray=0)
    print(f"[OK] Rendered {out_path}")


def safe_distance(name: str, sel1: str, sel2: str, cutoff: float) -> bool:
    """Create a PyMOL distance object safely (checking cmd.get_names('objects'), not atom-only list)."""
    n1 = cmd.count_atoms(sel1)
    n2 = cmd.count_atoms(sel2)
    if n1 == 0 or n2 == 0:
        print(f"  [WARN] {name}: empty atom selection (n1={n1}, n2={n2})")
        return False
    val = cmd.distance(name, sel1, sel2, cutoff, mode=0)
    if name in cmd.get_names("objects") and val > 0.0:
        cmd.hide("labels", name)
        print(f"  [DIST] {name}: mean={val:.2f} A (n1={n1}, n2={n2}, cutoff={cutoff:.1f} A)")
        return True
    print(f"  [WARN] {name}: no atom pairs within {cutoff:.1f} A (n1={n1}, n2={n2})")
    return False


def safe_delete(name: str) -> None:
    if name in cmd.get_names("objects"):
        cmd.delete(name)


def main() -> None:
    setup_publication_style()

    # 1. Load cryo-EM structures + AF3 WT dimer
    cmd.load(str(RAW_PDB / "6NT5.cif"), "s6nt5")
    cmd.load(str(RAW_PDB / "8GT6.cif"), "s8gt6")
    cmd.load(str(RAW_PDB / "7SII.cif"), "s7sii")
    cmd.load(str(RAW_PDB / "8FLM.cif"), "s8flm")

    wt_dirs = [p for p in sorted(RAW_AF_SERVER.iterdir()) if p.is_dir() and "wt_dimer" in p.name.lower()]
    if wt_dirs:
        af3_wt_cif = sorted(wt_dirs[0].glob("*_model_0.cif"))[0]
        cmd.load(str(af3_wt_cif), "af3_wt")

    cmd.remove("solvent or inorganic")
    cmd.hide("everything", "all")

    # 2. Align all structures onto 6NT5 TM2-TM4 core (residues 45-135)
    cmd.align("s8gt6 and chain A+B and resi 45-135 and name CA", "s6nt5 and chain A+B and resi 45-135 and name CA")
    cmd.align("s7sii and chain A+B and resi 45-135 and name CA", "s6nt5 and chain A+B and resi 45-135 and name CA")
    cmd.align("s8flm and chain A+B and resi 45-135 and name CA", "s6nt5 and chain A+B and resi 45-135 and name CA")
    if "af3_wt" in cmd.get_names("objects"):
        cmd.align("af3_wt and chain A+B and resi 45-135 and name CA", "s6nt5 and chain A+B and resi 45-135 and name CA")

    # Style cartoons and organic agonists uniformly
    cmd.show("cartoon", "polymer.protein")
    cmd.color("ch_a_apo", "s6nt5 and chain A")
    cmd.color("ch_b_apo", "s6nt5 and chain B")
    cmd.color("ch_a_apo", "s8gt6 and chain A")
    cmd.color("ch_b_apo", "s8gt6 and chain B")

    for obj in ("s7sii", "s8flm"):
        cmd.color("ch_a_act", f"{obj} and chain A")
        cmd.color("ch_b_act", f"{obj} and chain B")
        cmd.color("ch_c_act", f"{obj} and chain C")
        cmd.color("ch_d_act", f"{obj} and chain D")

    lig_sel = "organic and not resn GOL+EDO+DMS+PEG+MPD"
    cmd.show("sticks", lig_sel)
    cmd.color("ligand_gold", lig_sel)
    cmd.set("stick_radius", 0.22, lig_sel)

    highlight_variants_on("s6nt5", "A+B")
    highlight_variants_on("s8gt6", "A+B")
    highlight_variants_on("s7sii", "A+B+C+D")

    # Canonical side view (TM vertical): if TM renders on top, flip 90 -> -90
    cmd.orient("s6nt5")
    cmd.turn("z", 90)
    view_overview = cmd.get_view()

    # --- PANEL A: 6NT5 Apo Inactive Homodimer ---
    cmd.disable("all")
    cmd.enable("s6nt5")
    cmd.set_view(view_overview)
    cmd.zoom("s6nt5", buffer=4.0)
    render_png("panelA_6NT5_apo_overview.png")

    # --- PANEL B: 8GT6 Non-Rotating Active Homodimer (HB3089) ---
    cmd.disable("all")
    cmd.enable("s8gt6")
    cmd.set_view(view_overview)
    cmd.zoom("s8gt6", buffer=4.0)
    render_png("panelB_8GT6_nonrotating_active.png")

    # --- PANEL C: 7SII 173-deg Rotated Active Homotetramer (cGAMP + C53) ---
    cmd.disable("all")
    cmd.enable("s7sii")
    cmd.set_view(view_overview)
    cmd.zoom("s7sii", buffer=5.0)
    render_png("panelC_7SII_active_tetramer.png")

    # --- PANEL D: Connector-LBD Hinge Zoom (6NT5 N154-N154 3.1 A lock) ---
    cmd.disable("all")
    cmd.enable("s6nt5")
    hinge_sel = "s6nt5 and chain A+B and resi 147+154+155"
    cmd.show("sticks", hinge_sel)
    cmd.color("classic_hinge", hinge_sel)
    cmd.util.cnc(hinge_sel)
    cmd.hide("spheres", hinge_sel)
    safe_distance(
        "dist_n154_apo",
        "s6nt5 and chain A and resi 154 and (elem N or elem O)",
        "s6nt5 and chain B and resi 154 and (elem N or elem O)",
        3.8,
    )
    cmd.orient("s6nt5 and chain A+B and resi 144-160")
    cmd.zoom("s6nt5 and chain A+B and resi 144-160", buffer=3.5)
    render_png("panelD_hinge_6NT5_zoom.png")
    safe_delete("dist_n154_apo")

    # --- PANEL E: Oligomer Interface Zoom (7SII R281-D301 polar contact + R284/C206) ---
    cmd.disable("all")
    cmd.enable("s7sii")
    oligo_focus = "s7sii and chain B and resi 206+281+284"
    oligo_partners = "s7sii and ((chain B and resi 205+282+286) or (chain C+D and resi 301))"
    cmd.show("sticks", oligo_focus)
    cmd.color("oligo_site", oligo_focus)
    cmd.util.cnc(oligo_focus)
    cmd.hide("spheres", oligo_focus)

    cmd.show("sticks", oligo_partners)
    cmd.color("partner_dark", oligo_partners)
    cmd.util.cnc(oligo_partners)

    safe_distance(
        "sb_r281_d301",
        "s7sii and chain B and resi 281 and (elem N or elem O)",
        "s7sii and chain C+D and resi 301 and (elem N or elem O)",
        3.8,
    )
    safe_distance(
        "sb_r284_hub",
        "s7sii and chain B and resi 284 and (elem N or elem O)",
        "s7sii and chain B and resi 205+282+286 and (elem N or elem O)",
        3.6,
    )
    cmd.orient("s7sii and ((chain B and resi 206+281+284) or (chain C+D and resi 301))")
    cmd.zoom("s7sii and ((chain B and resi 206+281+284) or (chain C+D and resi 301))", buffer=4.5)
    render_png("panelE_oligomer_7SII_R281_zoom.png")
    safe_delete("sb_r281_d301")
    safe_delete("sb_r284_hub")

    # --- PANEL F1 & F2: R293 trans (6NT5) vs cis (7SII) N-terminal groove ---
    cmd.disable("all")
    cmd.enable("s6nt5")
    r293_apo = "s6nt5 and chain A and resi 293"
    groove_apo = "s6nt5 and chain B and resi 11+12+13+149"
    h72_apo = "s6nt5 and chain A and resi 72"
    cmd.show("sticks", f"{r293_apo} or {groove_apo} or {h72_apo}")
    cmd.color("aq_mod", r293_apo)
    cmd.color("vascular_tm", h72_apo)
    cmd.color("partner_dark", groove_apo)
    cmd.util.cnc(f"{r293_apo} or {groove_apo} or {h72_apo}")
    cmd.hide("spheres", f"{r293_apo} or {h72_apo}")
    safe_distance(
        "r293_trans",
        "s6nt5 and chain A and resi 293 and (elem N or elem O)",
        "s6nt5 and chain B and resi 11+12+13+149 and (elem N or elem O)",
        3.6,
    )
    cmd.orient("s6nt5 and ((chain A and resi 293) or (chain B and resi 11-14+149))")
    cmd.zoom("s6nt5 and ((chain A and resi 293) or (chain B and resi 11-14+149))", buffer=4.0)
    render_png("panelF1_R293_6NT5_trans_zoom.png", width=1100, height=1500)
    safe_delete("r293_trans")

    cmd.disable("all")
    cmd.enable("s7sii")
    r293_act = "s7sii and chain A and resi 293"
    groove_act = "s7sii and chain A and resi 11+12+13+149"
    cmd.show("sticks", f"{r293_act} or {groove_act}")
    cmd.color("aq_mod", r293_act)
    cmd.color("partner_dark", groove_act)
    cmd.util.cnc(f"{r293_act} or {groove_act}")
    cmd.hide("spheres", r293_act)
    safe_distance(
        "r293_cis",
        "s7sii and chain A and resi 293 and (elem N or elem O)",
        "s7sii and chain A and resi 11+12+13+149 and (elem N or elem O)",
        3.8,
    )
    cmd.orient("s7sii and chain A and resi 11-14+149+293")
    cmd.zoom("s7sii and chain A and resi 11-14+149+293", buffer=4.0)
    render_png("panelF2_R293_7SII_cis_zoom.png", width=1100, height=1500)
    safe_delete("r293_cis")

    # --- BONUS: AF3 WT Dimer colored by conventional 4-band pLDDT ---
    if "af3_wt" in cmd.get_names("objects"):
        cmd.disable("all")
        cmd.enable("af3_wt")
        # PyMOL selector only supports > and < (not >= / <=), so layer pLDDT bands sequentially:
        cmd.color("0xFF7D45", "af3_wt")                 # <= 50 (very low)
        cmd.color("0xFFDB13", "af3_wt and b > 50")      # 50-70 (low)
        cmd.color("0x65CBF3", "af3_wt and b > 69.995")  # 70-90 (confident)
        cmd.color("0x0053D6", "af3_wt and b > 90")      # > 90 (very high)
        cmd.set_view(view_overview)
        cmd.zoom("af3_wt", buffer=4.0)
        render_png("bonus_AF3_WT_dimer_pLDDT.png")

    # Save reproducible session for GitHub (ISBR §6)
    cmd.disable("all")
    cmd.enable("s6nt5")
    cmd.enable("s7sii")
    cmd.set_view(view_overview)
    pse_path = OUT_PYMOL / "STING1_Figure2_master.pse"
    cmd.save(str(pse_path))
    print(f"[OK] Saved PyMOL session -> {pse_path}")


main()