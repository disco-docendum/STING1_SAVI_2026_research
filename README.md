# STING1 Conformational Interface Rewiring & SAVI Analysis (2026)

Data, analysis pipeline, PyMOL session, and manuscript source for the ITMO Structural Bioinformatics Research Article:

**Conformational Interface Rewiring Connects *STING1* Germline Variants to Autoinflammatory Phenotypes and Penetrance Modification**  
Dastan Abdildin — ITMO University (December 2026)

## Overview

This repository integrates monomeric AlphaFold DB (`AF-Q86WV6-F1`, v6) and AlphaFold 3 homodimer/homotetramer predictions (`Seed = 67`) with four experimental cryo-EM structures of human STING1 (`Q86WV6`, `NM_198282.4` / `ENST00000330794.9`, `GRCh38`)—inactive apo (`6NT5`), non-rotating active (`8GT6`), and rotated active oligomers (`7SII`, `8FLM`)—alongside FoldX 5 $\Delta\Delta G$, Ensembl exon/NMD boundaries, gnomAD v4.1 ancestry stratification, and GTEx v8 tissue expression across a curated 12-variant panel.

## Key Findings

- **Monomer vs. dimer PAE:** AlphaFold 3 homodimers resolve the monomeric `TM1`–connector collapse into native *trans* `TM1`–`TM2-4` domain swapping (56 inter-chain vs. 11 intra-chain contacts), while apo homotetramers collapse without cGAMP ($\text{ipTM} = 0.47$).
- **Apo-locked mutant $\Delta\text{pLDDT}$:** Classic hinge SAVI dimers (`p.Asn154Ser`, `p.Val155Met`) remain globally apo-locked ($\text{RMSD} = 1.41\text{–}1.50\text{ \AA}$ to `6NT5`) while showing sharp connector confidence troughs at residue 152 ($\Delta\text{pLDDT} = -13.96$ and $-12.87$).
- **Four mechanistic compartments:** Cryo-EM transitions ($173.3^\circ$ LBD rotation in `7SII` vs. $0.0^\circ$ in `8GT6`) separate connector-hinge locks (`V147L`, `N154S`, `V155M`), the TM2–TM3 linker (`H72N`), the lateral oligomer interface (`R281Q`/`R281W` gaining a $3.5\text{ \AA}$ `D301` contact, $\Delta\text{BSA}_{\text{inter}} = 27.6\text{ \AA}^2$; `R284S`; `C206Y`), and the African-enriched `AQ` modifier (`R293Q`, $\Delta\text{BSA}_{\text{intra}} = 101.8 \to 1.1\text{ \AA}^2$ *trans*-to-*cis* switch).
- **Predictor & population audits:** Rigid-backbone FoldX 5 misses conformational switching and flags benign lipid-facing `p.Leu126Ile` ($\text{AF}_{\text{AFR}} = 1.22\%$, 16 homozygotes). GTEx v8 *STING1* expression peaks in lung ($139.4\text{ TPM}$, $25.5\times$ brain median) and major arteries.

## Repository Structure

```text
.
├── data/
│   ├── raw/          # RCSB PDB mmCIFs (6NT5, 8GT6, 7SII, 8FLM), AFDB v6, AF3 Server jobs
│   ├── phase2/       # Superposition, Shrake-Rupley dBSA, contact rewiring, FoldX 5 outputs
│   └── phase3/       # Ensembl exon/NMD, ClinVar/HPO, gnomAD v4.1, GTEx v8, Master Tables 1-2
├── scripts/          # End-to-end analysis, FoldX parsing, Matplotlib & PyMOL scripts (01-11)
├── figures/
│   ├── pymol/        # Individual 3D panels and STING1_Figure2_master.pse
│   └── Figure1-3.*   # Publication-ready PNG and PDF figures
└── manuscript/       # Markdown draft, LuaLaTeX source, and compiled Research Article PDF