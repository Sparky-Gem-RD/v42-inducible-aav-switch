# Biosafety, Research Scope & Third-Party Data Attribution

## 1. Strict BSL-1 Non-Viral Scope

All plasmid designs and experimental protocols in this repository are restricted to **Biosafety Level 1 (BSL-1)** non-viral molecular biology:

* **Zero Live Pathogens:** No live HSV-2, HSV-1, or other human viral agents are required or used anywhere in the Stage-0 protocol.
* **Non-Viral Episomal Target:** Active nuclease assays (`Set B`) utilize the public, non-pathogenic **`PDB:1G9Y` `scI-CreI`** homing endonuclease structural proxy paired with a synthetic `422 bp` non-coding plasmid target (`S0-11`).
* **No Viral Packaging Required in Core Scope:** Core Stage-0 validation uses standard plasmid DNA transfection in differentiated human `SH-SY5Y` neuronal cells.

## 2. Computational Status & Non-Clinical Disclaimer

This repository contains **computational (*in silico*) gene-circuit blueprints and pre-synthesis bioinformatics audits only**. No wet-lab experiments, *in vivo* studies, or clinical trials have been conducted. Nothing in this repository constitutes medical advice, a validated therapy, or a clinical protocol.

## 3. Third-Party Datasets & Tool Licenses

* **EMBL-EBI AlphaFold Kinome (Section 7 of `docs/TECHNICAL_BRIEF.md`):** Exploratory pre-synthesis phosphorylation and DRG assay-panel selection referenced publicly released EMBL-EBI AlphaFold Kinome predictions (`CC BY-NC 4.0`, non-commercial research license). Zero nucleotide edits to the locked `V4.2-Freeze` sequences were derived from this dataset; downstream commercial users should review EMBL-EBI's `CC BY-NC 4.0` terms before reusing the raw kinome tables.
* **GSE249746 Human DRG Single-Cell RNA-seq:** Publicly archived human dorsal root ganglion transcriptomic dataset referenced for post-mitotic sensory neuron baseline expression checks.
* **Structural & Sequence Tools:** `AlphaFold 3` Server, `ViennaRNA 2.6`, `SpliceAI`, `Pangolin`, `MaxEntScan`, and `NetMHCpan 4.1` (IEDB Analysis Resource) retain their respective original licenses and terms of use.
