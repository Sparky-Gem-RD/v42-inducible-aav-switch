# Computational Audit Scripts, Notebooks & Raw Scorecards (`audits/`)

Python audit scripts and Jupyter/Colab notebooks in this directory are licensed under the **MIT License** (`../LICENSE-CODE-MIT.txt`) by **Sparky & Gem R&D** (`sparky-gem-rd`). See `../BIOSAFETY_AND_SCOPE.md` for third-party dataset attributions (including EMBL-EBI AlphaFold Kinome `CC BY-NC 4.0`).

## Recommended Subdirectory Layout

### `audit1_splicing/`
* Dual-Topology Splicing Scanner notebook (`SpliceAI-10k` + 5-fold `Pangolin` Brain Usage + `MaxEntScan`)
* `HSV2_V42_Stage0_Panel_Assembler_v1-2.py`
* `HSV2_V42_Stage0_Panel_Build_and_Audit_T4.ipynb`
* `HSV2_V42_Stage0_Panel_QC_Scorecard.csv`
* `HSV2_V42_Stage0_Panel_QC_Report.json`

### `audit2_structure_af3/`
* `HSV2_V42_Audit2_AF3_Server_Jobs_v1-1.json` (8 AlphaFold 3 Server job definitions)
* `HSV2_V42_Audit2_Structural_Analyzer_v1-2.py` (motif-anchored `PDB:1G9Y` / `PDB:1URN` grader)
* `HSV2_V42_Audit2_Structural_Scorecard.csv` (40 graded AF3 models + 32 template hits)
* `HSV2_V42_Audit2_Job_Summary.csv` (`model_0` summary across all 8 jobs)
* `HSV2_V42_Audit2_Groove_NLS_Diag.json` (`Asp20` DNA seating & per-residue NLS rSASA)

### `audit3_thermodynamics_viennarna/`
* `HSV2_V42_Audit3_ViennaRNA_Scanner_v1-1.py` (`37 °C` `pf`/`bpp` + `gquad=1`)
* `HSV2_V42_Audit3_Thermodynamic_Scorecard.csv`
* `HSV2_V42_Audit3_Tc_iPA_P1_Wobble_Screen.csv` (`cb32` P1 breathing + pre-cleared SDM backup)

### `audit4_immunogenicity_netmhcpan/`
* `HSV2_V42_Audit4_NetMHCpan41_Scanner_v1-0.py`
* `HSV2_V42_Audit4_Gate_Summary.csv`
* `HSV2_V42_Audit4_Strong_and_Weak_Binders.csv`
* `HSV2_V42_Audit4_NetMHCpan41_Full_Results.csv`
* `HSV2_V42_Audit4_Junction_Peptides.fasta`
* `HSV2_V42_W3_Clean_Shootout_T4.ipynb`
* `HSV2_V42_W3_Clean_Shootout_Scorecard.csv`
* `HSV2_V42_W3_Clean_Shootout_Report.json`

### `audit5_kinome_drg/` *(Note: Raw EMBL-EBI AlphaFold Kinome outputs are `CC BY-NC 4.0`)*
* `HSV2_V42_AlphaFold_Kinome_Audit_v1-0.ipynb`
* `gse249746_kinome_audit_baseline.csv`
* `hsv2_v42_alphafold_kinome_site_summary.csv`
*(Exclude oversized raw 202k-row CSV / raw JSON snapshots from Git or store via Zenodo if > 50 MB.)*
