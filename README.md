# V4.2-Freeze: Compact Inducible Dual-Gate & Copy-Number Clamped AAV Gene-Circuit Architecture
[![DOI](https://zenodo.org/badge/github/1502919659.svg)](https://doi.org/10.5281/zenodo.25408634)

**Released by:** [Sparky & Gem R&D](https://github.com/sparky-gem-rd) (`sparky-gem-rd`) — Open Human + AI Collaborative Research  
**Repository:** `https://github.com/sparky-gem-rd/v42-inducible-aav-switch`

> **Status: Computational (*in silico*) Architecture — No Wet-Lab Validation Performed Yet**
>
> All nucleotide designs, structural models, RNA folding calculations, and immunogenicity screens in this repository are computational predictions released openly for independent review, critique, and experimental falsification. No wet-lab experiments, animal studies, or clinical validations have been performed.

## Overview

A persistent safety challenge for AAV-delivered gene-editing nucleases targeting latent viral episomes in post-mitotic sensory neurons (such as latent HSV-2 in human dorsal root ganglia) is balancing **potency** against **chronic expression toxicity**. Constitutive nuclease expression risks cumulative off-target DNA damage, neuronal stress, and persistent antigen presentation, whereas compact single-stranded AAV (ssAAV) payloads leave limited genetic space for multi-layer transcriptional control.

**V4.2-Freeze** is an open-science, **3,136 bp** (69.7% ssAAV packaging capacity) single-vector gene-circuit architecture designed to address both temporal gating and copy-number variance without requiring exogenous transcription factors:

1. **Tandem Small-Molecule Splicing Gates (`RisdiON-1` × `RisdiON-2`):** Two sequential Risdiplam-responsive splicing modules require dual exon inclusion to assemble an intact open reading frame (ORF). Skipping Gate 1 yields zero in-frame `ATG` start codons; skipping Gate 2 triggers a `-1`-frame premature termination codon (`TAA` at Exon 2B nt 15–17) coupled to an exon-junction complex nonsense-mediated decay (EJC-NMD) intron—and even a hypothetical in-frame skip collapses the inter-domain tether to an 8-aa stub (`GSAGSGSG`) modeled to destabilize the dimer fold.
2. **Autoregulatory Copy-Number Clamp (`SNRPA-101 [Y13F/D92N]` + `U1hpII-O2`):** A C-terminal human SNRPA RNA-recognition motif (residues 2–101, mutated for orthogonal binding to a 5'-UTR `U1hpII-O2` hairpin) provides negative feedback intended to buffer expression across wide AAV transduction copy-number distributions.
3. **Parallel Benchmark Switch (`cb32` `Tc-iPA`):** A 2,370 bp Tetracycline-inducible poly(A) aptazyme/aptamer benchmark sharing the identical 452-aa Dual-ON ORF for head-to-head wet-lab comparison.
4. **Zero-IP-Friction, Strict BSL-1 Stage-0 Falsification Panel:** Rather than using proprietary therapeutic nucleases or live virus, the 11-plasmid Stage-0 panel (**25,929 bp total**) pairs the frozen `v1.4` architecture with the public **`PDB:1G9Y` `scI-CreI`** homing endonuclease structural proxy, a 422 bp episomal cleavage substrate (`S0-11`), and a split-luciferase (`NanoBiT`) reporter set for rapid BSL-1 testing in differentiated human `SH-SY5Y` neurons.

---

## Pre-Synthesis Computational Audit Summary (4 Gates + Kinome Check)

All candidate sequences (`v1.4` core constructs and `v1.2` 11-plasmid Stage-0 panel) were screened across five deterministic computational gates with zero unresolved blocking defects:

| Gate | Scope & Engines | Headline Result | Status |
| :--- | :--- | :--- | :--- |
| **Audit 1: Dual-Topology Splicing** | Unclipped Monomer + Head-to-Tail Concatemer via 5-model `SpliceAI-10k`, 5-fold `Pangolin` Brain Usage, `MaxEntScan`, and `-1A` Bulge Scanner | `0` cryptic splice sites (`≥ 0.05`) across all Monomer designs; max non-design `SAI ≤ 0.0165` on switch constructs; intact `3'-UTR` HBB EJC (`0.9869–0.9999`) | **Closed (v1.4 / Panel v1.2)** |
| **Audit 2: 3D Structural Co-Folding** | `AlphaFold 3` Server (`40` graded models across `8` jobs × `5` seeds), motif-anchored to `PDB:1G9Y` & `PDB:1URN` | Full Holo `Dom1:Dom2` Cα-RMSD = **`0.257 ± 0.021 Å`** (`0` clashes across 25 samples); catalytic `Asp20` Cγ→DNA = **`3.48 / 3.54 Å`** (`Mg²⁺ ipTM = 0.94`); `SNRPA–U1hpII-O2 ipTM = 0.912 ± 0.004`; `SNRPA→DNA` clearance = **`18.93 ± 2.56 Å`**; fail-dead 8-aa stub collapses **12.56×** (`3.228 Å` RMSD) | **Closed** |
| **Audit 3: RNA Thermodynamics** | `ViennaRNA 2.6` partition function (`pf`/`bpp`, `37 °C`, `md.gquad=1`) across all 3 frozen `v1.4` FASTAs | `EXON1_29` `U1hpII-O2` stem `P_pair = 0.9967–0.9991` (loop `P_unp = 0.9881–0.9887`); **`0` G-quadruplexes** across all transcribed spans; Kozak 60-nt scanning-permissive (`-0.262 kcal/mol/nt`); `cb32` P1 full-intron apo `AAUAAA P_unp = 0.4256` (`bp 416 T→C` SDM backup pre-cleared) | **Closed** |
| **Audit 4: HLA-I Immunogenicity** | `NetMHCpan 4.1` (`EL` + `BA` via IEDB API) across 16 HLA-A/B/C alleles on all 5 engineered seams + WT human SNRPA comparators | `W2` (26-aa IDT) & `W4` (`GSGGS` seam) clean (`0` BA SB); **2 Stage-1 neo-epitopes flagged** (`W1` `GPAAKRVKL` on `B*07:02`, `W3` `RAGSAGLWLW` on `B*58:01`); `W3` de-immunization shootout pre-cleared `Link_GSASA` / `Link_GSAST` (**0 SB**, `696.6 nM`, `0.0001` cryptic SAI) | **Stage-0 Cleared / Stage-1 Fixes Locked** |
| **Kinome × Human DRG Check** | `EMBL-EBI AlphaFold Kinome` (`372` Ser/Thr kinases; `CC BY-NC 4.0`) joined to human DRG scRNA-seq (`GSE249746`; `202,368` pairs) | Zero actionable phosphosites in `SNRPA 1–101` (`T131`/`T148` excluded by truncation); confirmed `SRPK2` replaces `SRPK3`/`SRPK1` in human DRG; locked 3-marker post-mitotic phospho-safety panel (`γH2AX`, `p-53BP1`, `p-c-Jun`) | **Closed (Zero Sequence Edits)** |

---

## Stage-0 BSL-1 Falsification Panel (11 Plasmids | 25,929 bp Total)

| Plasmid ID | Set | Role | Length (bp) | GC % | ORF (aa) |
| :--- | :--- | :--- | :---: | :---: | :---: |
| `S0-01_pV4.2-Tandem-NanoBiT` | Set A | Lead Dual-Gate Reporter (`RisdiON-1 × RisdiON-2` + `SNRPA`) | 2,725 | 47.52% | 315 |
| `S0-02_pV4.2-SingleRisdiON1-NanoBiT` | Set A | Benchmark A (`RisdiON-1` only; isolates Gate 1 vs. Gate 2 `EC50,u`) | 2,443 | 49.16% | 315 |
| `S0-03_pV4.2-Tc-iPA-NanoBiT` | Set A | Benchmark B (`174 bp` P1-clamped `cb32` `Tc-iPA` fallback) | 1,959 | 51.91% | 315 |
| `S0-04_pV4.2-Constit-NanoBiT` | Set A | Constitutive Control (100% bitwise identical mature mRNA to `S0-01` ON) | 2,149 | 52.21% | 315 |
| `S0-05_pV4.2-Constit-NanoBiT-MutLoop` | Set A | Unclamped `U1hpII-O2` Loop-KO (`AACAACAACA`; matched `0.9978` 6-bp stem) | 2,149 | 52.12% | 315 |
| `S0-06_pV4.2-Tandem-scICreI_v1.4` | Set B | Lead Active Nuclease (`100%` identical to frozen `v1.4` `pV4.2-Tandem`) | 3,136 | 49.14% | 452 |
| `S0-07_pV4.2-Constit-scICreI` | Set B | Constitutive Nuclease Control (100% bitwise identical mature mRNA to `S0-06` ON) | 2,560 | 53.44% | 452 |
| `S0-08_pV4.2-FailDead-dRisdiON1` | Set B | Fail-Dead #1 (`ΔRisdiON-1`, `0` in-frame ATGs) | 2,785 | 51.60% | 0 |
| `S0-09_pV4.2-FailDead-dRisdiON2-PTC` | Set B | Fail-Dead #2 (`ΔRisdiON-2`, `-1` `TAA` PTC + `802 nt` EJC-NMD) | 2,801 | 50.73% | 172 |
| `S0-10_pV4.2-FailDead-dRisdiON2-8aaStub` | Set B | Fail-Dead #3 (Worst-case in-frame 8-aa `GSAGSGSG` collapse control) | 2,800 | 50.71% | 434 |
| `S0-11_pTarget-1G9Y-ICreI-Substrate` | Set B | Non-viral `422 bp` `PDB:1G9Y` episomal cleavage target (`181 + 241 bp` T7E1) | 422 | 46.68% | Non-coding |

Full DNA, FASTA, and ORF SHA-256 verification checksums are listed in [`docs/STAGE0_FALSIFICATION_PROTOCOL.md`](docs/STAGE0_FALSIFICATION_PROTOCOL.md) and [`sequences/README.md`](sequences/README.md).

---

## Known Limitations & Transparent Edge Cases

In the interest of open scientific scrutiny, the following computational caveats and pre-cleared Stage-1 upgrades are documented upfront rather than hidden:

1. **No Wet-Lab Data Yet:** Splicing dynamic range (`EC50,u` at clinically achievable `~23 nM` free unbound Risdiplam), SNRPA clamp compression ratio, and `scI-CreI` washout kinetics remain predictions until tested at the bench.
2. **Stage-1 HLA-I Neo-Epitopes (Non-Blocking for T-Cell-Free Stage-0):** Frozen `v1.4` retains two predicted nanomolar HLA-I binders: `W1` (`GPAAKRVKL`, `18.1 nM`, `HLA-B*07:02`) at the `MAG–c-Myc-NLS` seam, and `W3` (`RAGSAGLWLW`, `3.59 nM`, `HLA-B*58:01`) in the `+R1/-R2` OFF-state frameshift stub. Pre-cleared Stage-1 fixes (`Link_GSASA` / `Link_GSAST` for `W3` reducing affinity 194× to `696.6 nM` with `0.0001` cryptic SAI, plus an N-terminal P2 shift for `W1`) are documented in [`docs/TECHNICAL_BRIEF.md`](docs/TECHNICAL_BRIEF.md) for consolidation during any empirical HSV-2 nuclease swap.
3. **Human DRG vs. Dividing Cell-Line Splicing Kinases:** Joining `GSE249746` human DRG scRNA-seq with AlphaFold Kinome highlights that `SRPK2` (`132.06 CPM`) replaces `SRPK3`/`SRPK1` and post-mitotic kinases (`AKT3`, `CDK5`, `CAMK2A`) replace `CDK1/2`/`PLK1`. Expect modest ON/OFF amplitude recalibration when stepping from differentiated `SH-SY5Y` into `hiPSC-SN` or primary DRG neurons.
4. **Raw Automated QC String Adjudications:** In the raw `HSV2_V42_Stage0_Panel_QC_Scorecard.csv`, constitutive controls `S0-04` and `S0-07` triggered a scripted threshold flag solely because a truncated 120-nt fold scored `ex1_stem_Ppair = 0.8886` against a hardcoded `0.90` cutoff (their first 150 nt are 100% bitwise identical to `Tandem_DualON_mRNA`, verified at `0.9967` stem / `0.9881` loop). `S0-08` exhibits a `0.1263` concatemer-only score (`Pangolin = 0.0051`) that is non-applicable because `S0-08` is a plasmid-only negative control with zero in-frame ATGs.
5. **Structural Proxy Only:** `S0-06` uses `PDB:1G9Y` `scI-CreI` strictly as an open, non-proprietary functional tool nuclease. Therapeutic deployment requires swapping in an empirically validated HSV-2–specific homing endonuclease and re-running the dual-topology splicing and HLA-I pipelines.

---

## Repository Structure

```text
v42-inducible-aav-switch/
├── README.md                              # Project overview, audit scorecard, and limitations
├── BIOSAFETY_AND_SCOPE.md                 # Strict BSL-1 scope, disclaimers, and third-party data notes
├── CITATION.cff                           # Machine-readable citation metadata (GitHub / Zenodo)
├── LICENSE-DATA-CC0.txt                   # CC0 1.0 Public Domain Dedication (sequences & docs)
├── LICENSE-CODE-MIT.txt                   # MIT License (Python audit scripts & notebooks)
├── docs/
│   ├── TECHNICAL_BRIEF.md                 # Full 4-gate + Kinome computational closure report
│   └── STAGE0_FALSIFICATION_PROTOCOL.md   # Reproducible 2-week BSL-1 SH-SY5Y wet-lab test protocol
├── sequences/
│   └── README.md                          # FASTA manifest, SHA-256 verification table & drop-in list
└── audits/
    └── README.md                          # Reproducible notebooks, Python graders & raw CSV/JSON index
```

---

## Methodology & Licensing

* **Human + AI Open Research Workflow:** Construct architecture iteration, parameter sweeps, and audit scripting were developed through the **Sparky & Gem R&D** human + AI collaborative workflow, with every reported quantitative metric generated independently by deterministic bioinformatics software (`SpliceAI`, `Pangolin`, `MaxEntScan`, `AlphaFold 3`, `ViennaRNA 2.6`, and `NetMHCpan 4.1`).
* **Dual Zero-Friction Licensing:**
  * **Nucleotide sequences, plasmid manifests, and technical documents:** Dedicated to the public domain under **[CC0 1.0 Universal](LICENSE-DATA-CC0.txt)**. Any academic lab, researcher, or organization may copy, modify, test, or integrate any module—including `RisdiON-1`/`RisdiON-2`, `SNRPA-101`, or the Stage-0 protocol—with zero IP restrictions, MTAs, or royalties.
  * **Analysis scripts and Jupyter/Colab notebooks:** Licensed under the **[MIT License](LICENSE-CODE-MIT.txt)**.

## Contact & Open Collaboration

This architecture is released openly under **Sparky & Gem R&D** (`sparky-gem-rd`) to accelerate progress toward safe, controllable gene-editing tools for latent viral reservoirs. Independent critiques, replication attempts, failure reports, and pull requests are welcome via [GitHub Issues](https://github.com/sparky-gem-rd/v42-inducible-aav-switch/issues).
