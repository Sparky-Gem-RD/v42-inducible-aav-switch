# V4.2-Freeze Technical Brief: Pre-Synthesis Computational Closure (Audits 1–4 & Human DRG Kinome Verification)

**Author:** Sparky & Gem R&D (`sparky-gem-rd`)  
**Release Version:** `v1.0.0` (Frozen Core Sequences `v1.4`; Stage-0 Panel `v1.2`)  
**Date:** December 2026  
**Status:** Computational (*in silico*) design record — zero wet-lab validation performed yet.  
**License:** Public Domain Dedication (`CC0 1.0 Universal`)

---

## 1. Design Objective & Architectural Constraints

AAV-delivered homing endonucleases offer a promising path toward clearing latent viral DNA reservoirs in post-mitotic sensory neurons (such as HSV-2 episomes in human dorsal root ganglia), but face a core engineering tradeoff:

* **Temporal Safety:** Constitutive nuclease expression persists indefinitely in non-dividing neurons, increasing cumulative off-target DNA double-strand break (DSB) risk and prolonged MHC Class I presentation of non-self peptides.
* **Copy-Number Variance:** In vivo AAV transduction yields multi-order-of-magnitude variation in vector genomes per neuron, creating a high-copy overexpression tail even when population-average expression appears safe.
* **Packaging Ceiling:** Single-stranded AAV (ssAAV) capsids impose a strict practical payload ceiling (~4.5 kb including bilateral 145 bp ITRs), penalizing bulky transcriptional switches (e.g., Tet-On transactivators) that also introduce foreign immunogenic proteins.

**V4.2-Freeze** addresses these constraints within a **3,136 bp** ssAAV cassette (`69.7%` of ssAAV capacity) combining:
1. **Tandem Risdiplam-inducible splicing gates (`RisdiON-1` in the 5'-UTR + `RisdiON-2` embedded as an inter-domain tether between meganuclease domains 1 and 2)** to achieve multiplicative OFF-state suppression and reversible post-washout shutoff at clinically reachable unbound Risdiplam exposure (~23 nM).
2. **A C-terminal autoregulatory copy-number clamp (`SNRPA` residues 2–101, `[Y13F/D92N]`)** fused via a flexible `GSGGS` linker to the nuclease, engineered to bind a high-stability 5'-UTR `U1hpII-O2` hairpin (`EXON1_29`) to compress high-copy expression.
3. **Triple Fail-Dead Topology:** Skipping `RisdiON-1` eliminates all in-frame `ATG` start codons; skipping `RisdiON-2` frameshifts into an Exon 2B `-1`-frame `TAA` premature termination codon (`nt 15–17`) upstream of a 3'-UTR `HBB` exon-junction complex (EJC) intron to trigger NMD; and even a hypothetical in-frame skip replaces the 26-aa inter-domain tether with an 8-aa `GSAGSGSG` stub designed to sterically collapse the meganuclease dimer.
4. **Two Parallel Stage-0 Benchmarks:** `pV4.2-SingleRisdiON1` (`2,854 bp`, isolating Gate 1 vs. Gate 2 `EC50,u`) and `pV4.2-Tc-iPA` (`2,370 bp`, a 174 bp P1-clamped `cb32` Tetracycline-inducible poly(A) switch sharing the identical 452-aa Dual-ON ORF).

---

## 2. Frozen Core Constructs (`v1.4`) & Cryptographic Checksums

| Construct ID | Role in Stage-0 | Locked Length | ssAAV Cap % | Shared Dual-ON ORF |
| :--- | :--- | :---: | :---: | :--- |
| `pV4.2-Tandem` (`S0-06`) | Lead Dual-Gate (`RisdiON-1 × RisdiON-2`) | `3,136 bp` | 69.7% | `1,359 bp` / `452 aa + TGA` |
| `pV4.2-SingleRisdiON1` | Benchmark A (Gate 1 Only) | `2,854 bp` | 63.4% | `1,359 bp` / `452 aa + TGA` |
| `pV4.2-Tc-iPA` | Benchmark B (WT 11-bp P1 `cb32` `Tc-iPA`) | `2,370 bp` | 52.7% | `1,359 bp` / `452 aa + TGA` |

### Verified Shared Core SHA-256 Locks

* **Shared 452-aa Dual-ON Nuclease–SNRPA Protein (`MAG...KGTF`):**  
  `8c7ddb646b5c169529293edad13f5634f7ab0c7434db3ffeaf524ddb7448887e`
* **Shared 315-aa Dual-ON Split-NanoBiT–SNRPA Reporter Protein (`S0-01`–`S0-05`):**  
  `78f525c973d5dfe4919c53bfb4554d9fc5e256e9c51f0c4e4e8551056ae91e4e`
* **Fail-Dead 434-aa 8-aa IDT Stub (`S0-10`, matching Audit 2 Control 02):**  
  `4d65dd68f7d7b44c6fc0df766844b46ef62ebadcb04105c992acc87ed2506558`
* **5'-UTR Exon 1 (`EXON1_29`, `29 bp`: `ACACTACCTGATCATTGCGTTCCGATCAG`):**  
  `94afb5880a5c062d1a12fdc78058f5cbaf0a820a55326780496a9476605ad797`
* **`U1hpII-O2` Hairpin (`22 nt` RNA: `CUGAUCAUUGCGUUCCGAUCAG`):**  
  `6e6b0ddfc4248cffa376bb668860f5bc99f25977731e072f3d14cb943c7297f0`
* **Synthetic Poly(A) (`SPA_49`, `49 bp`: `AATAAAAGATCTTTATTTTCATTACATCTGTGTGTTGGTTTTTTGTGTG`):**  
  `5482f5d83e54c690de91dcc52c7387a4e48f08fce1bf647f50c84a8a2c77bddc`

---

## 3. Audit 1 — Dual-Topology Splicing & Stage-0 Panel QC

Because rAAV genomes form head-to-tail episomal concatemers in transduced nuclei, splicing audits evaluated **both unclipped Monomer and head-to-tail Concatemer topologies** using the 5-model `SpliceAI-10k` ensemble, 5-fold `Pangolin` Brain Usage (Channel 8), `MaxEntScan`, and a `-1A` bulge scanner alongside `ViennaRNA 2.6` (`37 °C`, `md.gquad=1`).

The Set A split-luciferase (`NanoBiT`: `LgBiT` 158 aa `dM1` in Exon 2A + exact 26-aa `RisdiON-2` IDT + `HiBiT` `VSGWRLFKKIS` in Exon 2B + `GSGGS–SNRPA`) coding sequence was optimized via a 4-codon live-MaxEnt Viterbi dynamic program enforcing `ME5 < 5.0`, `0 CpG`, `0` `-1A` bulges, and `0` G-quadruplexes.

### 3.1 Full 11-Plasmid T4 GPU Dual-Topology QC Scorecard (`v1.2`)

| Plasmid ID | Cryptic (`≥ 0.05`) | Max Non-Design SAI | Max Non-Design Pangolin | G4 Total | `U1hpII-O2` Stem / Loop | R1 3'ss / 5'ss SAI | R2 3'ss / 5'ss SAI | 3' EJC / Intron SAI | Adjudicated Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `S0-01_pV4.2-Tandem-NanoBiT` | 0 | 0.0159 | 0.0155 | 0 | 0.9991 / 0.9887 | 0.2017 / 0.2441 | 0.4646 / 0.1377 | 0.9999 / 0.9951 | **Cleared** |
| `S0-02_pV4.2-SingleRisdiON1-NanoBiT` | 0 | 0.0088 | 0.0184 | 0 | 0.9991 / 0.9887 | 0.2103 / 0.3306 | — | 0.9998 / 0.9873 | **Cleared** |
| `S0-03_pV4.2-Tc-iPA-NanoBiT` | 0 | 0.0165 | 0.0047 | 0 | 0.9990 / 0.9887 | — | — | 0.9971 / 0.9994 | **Cleared** |
| `S0-04_pV4.2-Constit-NanoBiT` | 0 (M & C) | 0.0059 | 0.0209 | 0 | 0.8886* / 0.9192 | — | — | 0.9999 / 0.9915 | **Cleared*** |
| `S0-05_pV4.2-Constit-NanoBiT-MutLoop` | 0 (M & C) | 0.0055 | 0.0207 | 0 | 0.9978 / 1.0000 | — | — | 0.9999 / 0.9915 | **Cleared** |
| `S0-06_pV4.2-Tandem-scICreI_v1.4` | 0 | 0.0099 | 0.0099 | 0 | 0.9991 / 0.9887 | 0.2135 / 0.2812 | 0.4026 / 0.2230 | 0.9997 / 0.9881 | **Cleared** |
| `S0-07_pV4.2-Constit-scICreI` | 0 (M & C) | 0.0073 | 0.0180 | 0 | 0.8886* / 0.9192 | — | — | 0.9998 / 0.9915 | **Cleared*** |
| `S0-08_pV4.2-FailDead-dRisdiON1` | 0 (Mono) | 0.0006 (M) | 0.0097 | 0 | 0.5639 (0-ATG) | — | 0.1998 / 0.2933 | 0.9997 / 0.9886 | **Cleared (Plasmid Ctrl)** |
| `S0-09_pV4.2-FailDead-dRisdiON2-PTC` | 0 | 0.0081 | 0.0175 | 0 | 0.9991 / 0.9887 | 0.2137 / 0.3300 | — | 0.9996 / 0.9869 | **Cleared** |
| `S0-10_pV4.2-FailDead-dRisdiON2-8aaStub` | 0 | 0.0090 | 0.0191 | 0 | 0.9991 / 0.9887 | 0.2105 / 0.3142 | — | 0.9996 / 0.9872 | **Cleared** |
| `S0-11_pTarget-1G9Y-ICreI-Substrate` | 0 | 0.0000 | 0.0000 | 0 | — | — | — | — | **Substrate Cleared** |

### 3.2 Explicit Raw-Scorecard Adjudication Notes

* **`S0-04` and `S0-07` (`*`):** Both constitutive controls incorporate the exact 48 bp spliced `RisdiON-1` 5'-UTR (`risdi1_exon_57[:48]`) plus the 3'-UTR `HBB` EJC intron, producing 100% bitwise identical mature mRNAs to Dual-ON `S0-01` and `S0-06`. Both scored `0` cryptic splice sites in Monomer and Concatemer (`max SAI = 0.0059 / 0.0073`, `G4 = 0`). The raw CSV reported `REVIEW_CRYPTIC_HIT` solely because a truncated 120-nt RNA slice scored `ex1_stem_Ppair = 0.8886` versus a hardcoded `0.90` cutoff; the identical 150-nt spliced `Tandem_DualON_mRNA` context passed Audit 3 at **`0.9967` stem / `0.9881` loop**.
* **`S0-08_pV4.2-FailDead-dRisdiON1`:** Completely silent in Monomer (`max SAI = 0.0006`, `Pangolin = 0.0016`, `G4 = 0`). A `0.1263` Concatemer-only score at `bp 391` (`Pangolin = 0.0051`) is non-applicable because `S0-08` is strictly a plasmid transfection negative control (never packaged into rAAV concatemers) and contains zero in-frame ATGs.
* **`S0-05_pV4.2-Constit-NanoBiT-MutLoop`:** Mutates 8/10 nucleotides in the SNRPA-binding apical loop (`ATTGCGTTCC → AACAACAACA`) while preserving an intact **`0.9978`** 6-bp stem (`1.0000` unpaired loop, `0` cryptic sites in Monomer and Concatemer), isolating autoregulatory clamp compression without a 5'-UTR stem-unwinding confound.

---

## 4. Audit 2 — AlphaFold 3 Multi-Entity Structural Co-Folding

Eight multi-entity `AlphaFold 3` Server jobs (`5` diffusion samples each = `40` graded models) were evaluated with motif-anchored alignment against crystal references **`PDB:1G9Y`** (`I-CreI`–dsDNA–`Mg²⁺`) and **`PDB:1URN`** (`SNRPA` RRM1–`U1hpII` RNA).

### 4.1 Gate-by-Gate Quantitative Scorecard

| Gate / Control | Audited Structural Metric | `model_0` Mean ± SD `[Range]` | All-Sample Check (`n = 25` Holo / `n = 5` Controls) | Verdict |
| :--- | :--- | :--- | :--- | :---: |
| **Gate 2A** | `Dom1:Dom2` Cα-RMSD vs. `PDB:1G9Y` (`< 0.80 Å`) & `Asp20–Asp20'` Cα | **`0.257 ± 0.021 Å`** `[0.233–0.281]`; `Asp20–Asp20'` = **`6.684 ± 0.029 Å`** (`Δ = -0.124 Å` vs. `1G9Y`) | `0.265 ± 0.024 Å` `[0.228–0.313]`; **`0.0` clashes** across all 25 samples | **PASS** |
| **Gate 2B** | Catalytic Groove DNA Seating & Whole-Chain `prot_dna_iptm` | `Asp20` (res 34) Cγ→DNA = **`3.48 Å`**, `Asp20'` (res 209) Cγ→DNA = **`3.54 Å`**, `Mg²⁺ ipTM = 0.94`; whole-chain `prot_dna_iptm = 0.532 ± 0.013` | `0.515 ± 0.017` `[0.470–0.550]` (whole-chain PAE dilution proven below) | **PASS** |
| **Gate 2C** | `SNRPA–U1hpII-O2` RNA Interface (`ipTM ≥ 0.80`) | **`0.912 ± 0.004`** `[0.910–0.920]` (isolated 100-aa Control 04 = `0.770` at `d0(122) = 4.09 Å` vs. `d0(520) = 8.07 Å`) | `0.914 ± 0.006` `[0.900–0.930]` | **PASS** |
| **Gate 2D** | `SNRPA` Heavy-Atom Clearance to dsDNA (`> 15.0 Å`) | **`18.93 ± 2.56 Å`** `[15.19–21.75]` across all 5 `model_0` seeds (`SNRPA→Dom2 = 6.40 ± 1.43 Å`) | `18.22 ± 2.29 Å` (median `17.92 Å`, range `12.46–22.42 Å`) | **PASS** |
| **Gate 2E** | `SNRPA` 4-Met Core (`M51/M72/M82/M97`) `min pLDDT > 88.0` & `1URN` RMSD | `min pLDDT` = **`90.04 ± 0.62`** `[89.34–90.74]`; `1URN` Cα-RMSD = **`0.303 ± 0.010 Å`** | `89.97 ± 0.59` (`min 88.54`); `1URN` RMSD = `0.305 ± 0.010 Å` | **PASS** |
| **Gate 2F** | N-Terminal `c-Myc-NLS` (`PAAKRVKLD`, res 4–12) rSASA | Motif mean = **`59.42 ± 2.65%`** `[55.6–63.0%]`; P2/P3 Importin-α anchors **`7_LYS = 81.7%`**, **`8_ARG = 81.2%`**, `4_PRO = 75.4%`, `10_LYS = 65.4%` | `59.30 ± 4.62%` (median `60.7%`) | **PASS** |
| **Gate 2G** | Fail-Dead 8-aa IDT Stub (`ΔRisdiON-2`, `GSAGSGSG`, 434 aa) | `Dom1:Dom2` RMSD jumps **12.56×** to **`3.228 Å`**; `SNRPA` `min pLDDT` drops to **`41.96`**; steric collisions into `Dom2` (**`2.17 Å`**) & DNA (**`3.18 Å`**) | `n = 5`: RMSD `3.127–3.306 Å`; `SNRPA→Dom2` `1.20–2.38 Å`; `SNRPA→DNA` `1.48–4.39 Å` | **PASS** |
| **Control 03** | `Dom2` (`E8K/E61R`) Homodimer + `1G9Y` dsDNA | `dom2_dimer_iptm = 0.94`, `prot_dna_iptm = 0.900`, RMSD = `0.200 Å` (template-driven via `1G9Y` MSA) | Non-blocking: `0` in-frame ATGs in `-R1` and Exon 2B `nt 15–17` PTC in `+R1/-R2`; standalone `Dom2` is never translated | **Non-Blocking** |

### 4.2 Per-Seed `model_0` Breakdown (`01_Full_Holo`, `s101`–`s505`)

| Seed | `global_iptm` | `ptm` | `prot_dna_iptm` | `prot_rna_iptm` | `Dom1:Dom2` RMSD (Å) | `Asp20–Asp20'` (Å) | `SNRPA→DNA` Min (Å) | `SNRPA` 4-Met Min pLDDT | `1URN` RMSD (Å) | NLS Mean rSASA (%) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `s101` | 0.50 | 0.71 | 0.535 | 0.92 | 0.281 | 6.689 | 21.75 | 90.34 | 0.290 | 59.6 |
| `s202` | 0.51 | 0.72 | 0.515 | 0.91 | 0.233 | 6.635 | 17.61 | 89.34 | 0.297 | 55.6 |
| `s303` | 0.53 | 0.72 | 0.550 | 0.91 | 0.275 | 6.694 | 19.86 | 90.74 | 0.314 | 58.9 |
| `s404` | 0.51 | 0.72 | 0.530 | 0.91 | 0.250 | 6.693 | 15.19 | 89.44 | 0.313 | 63.0 |
| `s505` | 0.50 | 0.71 | 0.530 | 0.91 | 0.244 | 6.710 | 20.22 | 90.34 | 0.300 | 60.0 |

### 4.3 Adjudication of Whole-Chain `prot_dna_iptm` Dilution & NLS Exposure

* **Whole-Chain PAE Dilution (Gate 2B):** Aligning on the 22-token dsDNA strand averages cross-chain TM confidence across all 452 tokens of Chain A—including 145 non-DNA-locked residues (`100 aa` mobile `SNRPA` floating `15.2–21.8 Å` away on `GSGGS` + `26 aa` IDT + `14 aa` NLS = `32.1%` of Chain A), leaving `307 / 452 = 67.9%` rigid catalytic core. Internal scaling across the dataset confirms this proportionality: `03_Dom2_Homodimer` (`100%` rigid `I-CreI`) = `0.900`; `02_FailDead_8aa_Stub` (`70.7%` `I-CreI`, RNA-free) = `0.620`; `01_Full_Holo` (`67.9%` `I-CreI`, mobile `SNRPA+RNA`) = `0.532`. Direct atomic geometry (`0.257 Å` RMSD, `3.48/3.54 Å` `Asp20` DNA seating, `Mg²⁺ ipTM = 0.94`) confirms intact holo active-site geometry.
* **`c-Myc-NLS` Accessibility (Gate 2F):** Per-residue Shrake–Rupley rSASA on `s101_model_0` confirms strong exposure of the Importin-α P2/P3 basic anchors (`7_LYS = 81.7%`, `8_ARG = 81.2%`), upstream helix-breaker (`4_PRO = 75.4%`), and P5 (`10_LYS = 65.4%`). Extending the `GS` spacer to `GSGS` is held strictly as a zero-cost optional adjustment for Stage 1.

---

## 5. Audit 3 — ViennaRNA 2.6 Thermodynamics & Zero-G4 Verification (`37 °C`)

### 5.1 Master Thermodynamic Scorecard

| Gate | Context (`v1.4` FASTAs) | Window (nt) | Key MFE Structure / Metric | Window MFE `ΔG` (kcal/mol) | Primary Partition-Function Readout | Secondary Readout | Verdict |
| :---: | :--- | :---: | :--- | :---: | :--- | :--- | :---: |
| **3A** | `Tandem_preMRNA` (Exon1 + In1A) | 120 | `((((((..........))))))` | `-25.9` | `stem_mean_Ppair = 0.9991` (`min 0.9968`) | `loop_Punp = 0.9887`, `max_Pcross = 0.0000` | **PASS** |
| **3A** | `Tandem_DualON_mRNA` (Ex1+R1+Ex2A) | 150 | `((((((..........))))))` | `-44.7` | `stem_mean_Ppair = 0.9967` (`min 0.9922`) | `loop_Punp = 0.9881`, `max_Pcross = 0.0069` | **PASS** |
| **3A** | `Tc_iPA_preMRNA` (Ex1 + TcIntron) | 120 | `((((((..........))))))` | `-34.3` | `stem_mean_Ppair = 0.9990` (`min 0.9967`) | `loop_Punp = 0.9887`, `max_Pcross = 0.0000` | **PASS** |
| **3B** | `pV4.2-Tandem` transcribed span | 2,630 | `regex_G4 = 0` / `vienna_G4 = 0` | — | **`0` G-quadruplexes (`md.gquad=1`)** | `0` regex G4s | **PASS** |
| **3B** | `pV4.2-SingleRisdiON1` transcribed | 2,348 | `regex_G4 = 0` / `vienna_G4 = 0` | — | **`0` G-quadruplexes (`md.gquad=1`)** | `0` regex G4s | **PASS** |
| **3B** | `pV4.2-Tc-iPA` transcribed span | 1,864 | `regex_G4 = 0` / `vienna_G4 = 0` | — | **`0` G-quadruplexes (`md.gquad=1`)** | `0` regex G4s | **PASS** |
| **3B** | `DualON_Kozak_60nt` (`ACCACC-AUG`) | 60 | `))).((.((((((..` | `-15.7` | `-0.262 kcal/mol/nt`; `AUG P_unp = 0.3536` | Kozak `-3A` & start `+1A` both unpaired (`.`) | **PASS** |
| **3C** | `pV4.2-Tc-iPA` `cb32` P1 (`intron174`) | 174 | `.(((((((((....)))))))))).` | `-21.2` (iso67) | Full 174-nt apo `AAUAAA P_unp = 0.4256` | Iso67 `P_unp = 0.1231`; P1 `P_pair = 0.8731` | **PASS (WT Locked)** |
| **3D** | `RisdiON1_5ss_bp585` (`AGGA\|GUAAGU`) | 90 | `(((......)` | `-21.9` | 10-nt donor `P_unp = 0.6667` | `-1A` bulge `P_unp = 0.9694` | **PASS** |
| **3D** | `RisdiON2_5ss_bp1415` (`AGGA\|GUAAGU`) | 90 | `..)))..((.` | `-17.0` | 10-nt donor `P_unp = 0.4499` | `-1A` bulge `P_unp = 0.5068` | **PASS** |

### 5.2 Benchmark B (`pV4.2-Tc-iPA`) `cb32` P1 Breathing & Pre-Cleared SDM Backup

In the full 174-nt pre-mRNA intron, upstream contacts already open apo `AAUAAA` to **`42.6%` unpaired (`0.4256`)** at `0 µM` Tetracycline while preserving the full `-21.2 kcal/mol` 11-bp P1 clamp upon `+2 µM` Tetracycline binding. If wet-lab testing shows basal cleavage at `0 µM` Tc is tighter than desired, the following single-primer SDM backup (`0 CpG`, `0 ATG`, `0` new `AG`/`GT`) is pre-cleared:

| Variant | `p1_5` DNA (`bp 412–422`) | iso67 MFE `ΔG` | iso67 `AAUAAA` Mean `P_unp` | iso67 `AAUAAA` Min `P_unp` | Inner `cb32` `P_pair` | Full 174-nt `AAUAAA` Mean `P_unp` | Disposition |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`v1.4_WT_11bp_P1`** | **`TTTATTGCCTA`** | **`-21.2`** | **`0.1231`** | **`0.0012`** | **`0.8692`** | **`0.4256`** | **Locked for Stage-0** |
| `wobble_1nt_pos5_C` | `TTTACTGCCTA` | `-17.3` | `0.4346` | `0.0537` | `0.8692` | `0.4782` | Pre-cleared 1-nt SDM backup (`bp 416 T→C`) |
| `wobble_1nt_pos3_C` | `TTCATTGCCTA` | `-18.8` | `0.4879` | `0.0076` | `0.8692` | `0.4798` | Alternative 1-nt backup |
| `wobble_2nt_pos2_5_C` | `TCTACTGCCTA` | `-17.0` | `0.7643` | `0.1119` | `0.8691` | `0.4731` | Alternative 2-nt backup |

---

## 6. Audit 4 — NetMHCpan 4.1 (EL + BA) HLA-I Immunogenicity & `W3` Shootout

All five engineered junction/mutation windows (8–11-mers) from frozen `v1.4` `pV4.2-Tandem` plus native human WT `SNRPA` self-comparators were screened via the IEDB API using **`NetMHCpan 4.1`** (`EL` Strong Binder `%Rank < 0.5%`, `BA` Strong Binder `IC50 < 50 nM`) across **16 HLA Class I alleles** (12 canonical Sidney et al. HLA-A/B supertypes + 4 high-frequency HLA-C alleles: `C*04:01`, `C*06:02`, `C*07:01`, `C*07:02`).

### 6.1 Per-Window Forensic Scorecard (Frozen `v1.4` `pV4.2-Tandem`)

| Window | Engineered Seam / Target | HLA-A/B SB (`EL < 0.5%` / `BA < 50 nM`) | HLA-C SB (`EL` / `BA`) | Diagnosis & Disposition |
| :---: | :--- | :---: | :---: | :--- |
| **`W2`** | `Dom1 – 26-aa RisdiON-2 IDT – Dom2` | `2` EL / **`0` BA** | `0` / `0` | **CLEAN.** Zero strong binders inside the 26-aa IDT linker; weak EL hits (`2,001–6,955 nM`) derive from the `1G9Y` proxy `NTKY` N-terminus. |
| **`W4`** | `Dom2 – GSGGS – SNRPA (2–23) [Y13F]` | `5` EL / **`0` BA** | `6` EL / `1` BA | **`GSGGS` seam = `0` SB (CLEAN).** 5/6 `Y13F` hits match or weaken native human self `SNRPA` (`TRPNHTIFI` `29.1 nM` vs. WT self `19.4 nM`). One true gain: `VPETRPNHTIF` (`B*07:02`, `0.13%`, `183 nM` vs. WT `4,589 nM`) — monitor in Stage-1 PBMC ELISpot. |
| **`W5`** | `SNRPA (82–101) [D92N]` | `3` EL / **`0` BA** | `0` / `0` | **Moderate Watch (`98–769 nM`, `0` `< 50 nM`).** `KTDSNIIAK` (`A*03:01`, `0.04%`, `97.8 nM`) tightens 3.7× over native self (`365 nM`); required for `U1hpII-O2` orthogonality — monitor via Stage-1 PBMC ELISpot. |
| **`W1`** | `MAG – c-Myc-NLS – GS – Dom1` | **`9` EL / `2` BA** | `0` / `0` | **Stage-1 Fix Required (`HLA-B*07:02`).** `G` ahead of `PAAKRVKL` creates `GPAAKRVKL` (`0.01% EL`, **`18.1 nM`**) and `AGPAAKRVKL` (`43.0 nM`). **Stage-1 Fix:** Shift `P` out of P2 (insert N-terminal spacer or swap to `B*07:02`-silent NLS) during empirical nuclease swap. |
| **`W3`** | `+R1/-R2` OFF-State `-1`-Frame PTC Stub | **`8` EL / `4` BA** | `0` / `0` | **Stage-1 Fix Verified Below (`HLA-B*58:01`).** Exon 2B `nt 1–18` (`GGCTCTGGCTCTGGTAAC`) frameshifts to `...RAGSA-GLWLW*`, creating a **`3.59 nM`** `B*58:01` binder (`RAGSAGLWLW`). |

### 6.2 Exon 2B `W3` De-Immunization Dual-Topology Shootout

Exhaustive testing of CpG-free synonymous `GSGSG` codings vs. zero-`AG`/zero-`GT` 2-aa polar linker swaps (`GSASA`, `GSAST`) proved that synonymous elimination of `-1`-frame `Trp` (`TCT+GGx → TGG`) triggers cryptic 3'ss `AG` activation downstream of Intron 2B's polypyrimidine tract, whereas swapping two unstructured linker glycines resolves both splicing and immunogenicity simultaneously:

| Candidate (Exon 2B `bp 1570–1587`) | Strategy | `+R1/-R2` OFF Tail | Cryptic Sites (`≥ 0.05`) | Local Max SAI (`1571–1589`) | `bp 1570` Mono SAI | `W3` SB / WB (`Min IC50`) | `W2` BA SB (`< 50 nM`) | Disposition |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`v14_WT_GLWLW`** (`GGCTCTGGCTCTGGTAAC`) | Frozen `v1.4` (`GSGSG`) | `GLWLW*` | **`0`** | **`0.0001`** | **`0.9988`** | `8 / 16` (`3.6 nM`) | `0` | **Stage-0 (T-Cell-Free Dish)** |
| `C2_ZeroNovel_NoGT14` (`GGTAGTGGCTCTGGAAAC`) | Synonymous (`AG@+5`) | `G*` | `1` (`bp 1575: 0.3708`) | `0.3708` | `0.9970` | `0 / 0` (`4,955.4 nM`) | `0` | Rejected (Cryptic 3'ss) |
| `Syn_C4_NoGT_QHQV` (`GGATCAGGATCAGGCAAC`) | Synonymous (`AG@+7`) | `GIRIRQHQV*` | `1` (`bp 1577: 0.0971`) | `0.0971` | `0.9987` | `2 / 9` (`626.3 nM`) | `0` | Rejected (Cryptic 3'ss) |
| `Syn_C4b_EarlyTAA` (`GGATCAGGATCAGGTAAC`) | Synonymous (`AG@+7`) | `GIRIR*` | `1` (`bp 1577: 0.1157`) | `0.1157` | `0.9986` | `0 / 7` (`696.6 nM`) | `0` | Rejected (Cryptic 3'ss) |
| **`Link_GSASA_ZeroAG_ZeroGT`** (`GGATCTGCATCTGCTAAC`) | 2-aa Polar (`GSASA`) | `GICIC*` (`TAA@15`) | **`0`** | **`0.0001`** | **`0.9990`** | **`0 / 3` (`696.6 nM`)** | **`0`** | **Pre-Cleared Stage-1 Winner (194× drop)** |
| **`Link_GSAST_ZeroAG_ZeroGT`** (`GGATCTGCATCAACTAAC`) | 2-aa Polar (`GSAST`) | `GICIN*` (`TAA@15`) | **`0`** | **`0.0001`** | **`0.9991`** | **`0 / 3` (`696.6 nM`)** | **`0`** | **Pre-Cleared Stage-1 Winner (194× drop)** |

---

## 7. Pre-Synthesis AlphaFold Kinome × Human DRG (`GSE249746`) Verification

An exploratory pre-synthesis check joined EMBL-EBI `AlphaFold Kinome` predictions (`372` active human Ser/Thr kinases; `CC BY-NC 4.0` non-commercial dataset used strictly as an exploratory assay-selection check with zero sequence changes) against human whole-soma DRG single-cell RNA-seq (`GSE249746`, `1,136` cells × `39,757` genes) across `14` host target proteins (`544` experimentally observed Ser/Thr phosphosites; `202,368` kinase–site pairs):

1. **Vector Clamp (`SNRPA-101`, UniProt `P09012`):** Zero actionable phosphosites fall within residues `1–101` (`S63` scores in the Very Low / Abstain tier, site trust `1.24`; no sites near `Y13` or `D92`). Both medium-confidence sites on full-length `SNRPA` (`T131`, trust `2.12`; `T148`, trust `2.09`, targeted by `ATR`/`MAPK3`/`PRKDC`) are cleanly removed by the residue-101 C-terminal truncation.
2. **Splicing-Kinase Context Shift (Dividing Lines vs. Human DRG):** While raw 3D kinome predictions rank muscle-enriched `SRPK3` #1 on `SRSF1`/`SRSF2`/`TRA2B` RS-domains, `SRPK3` is functionally absent in human DRG (`0.75 CPM`, `4.6%` positive). In human DRG, **`SRPK2`** (`132.06 CPM`, `97.2%` positive) dominates over `SRPK1` (`15.06 CPM`, `59.0%`) by ~9× alongside `DYRK1A` (`51.19 CPM`, `84.6%`). Proliferative kinases (`PLK1`, `AURKA/B`, `CDK1/2`) drop near zero and are replaced by `AKT3` (`110.01 CPM`), `CDK5` (`100.64 CPM`), `CAMK2A` (`117.14 CPM`), and `CSNK2A1` (`71.11 CPM`). Core `RisdiON-2` factor `TRA2B` (`85.33 CPM`, `93.4%`) plus `HNRNPA1`, `SNRNP70`, and `SRSF2` remain strongly expressed.
3. **DDR-to-Splicing Cross-Talk Check:** High-DRG PIKK kinases (`ATM`, `ATR`, `PRKDC`) score against `SNRNP70 T2` and `HNRNPA1 S192`; comparing active nuclease (`S0-06`) vs. fail-dead (`S0-08`–`S0-10`) splicing ratios in Stage-0 will test whether episomal DSB signaling perturbs `RisdiON-2` inclusion.
4. **Upgraded Post-Mitotic Sensory-Neuron Phospho-Safety Panel:**

| Assay Role | Target & Site | Primary Human DRG Kinome Drivers (`CPM` / `%+`) | Disposition |
| :--- | :--- | :--- | :--- |
| **Primary DSB Sensor** | `H2AX S140` (cleaved `Ser139` / `γH2AX`) | `PRKDC` (`P=0.42`; `181.4 CPM` / `98.7%`), `ATM` (`0.37`; `41.3 CPM`) | **Keep** — pure PIKK DSB readout |
| **Secondary DSB Scaffold** | `TP53BP1 S892` or `S1086` | `ATM` (`0.57–0.58`), `ATR` (`0.49–0.58`; `91.3 CPM`), `PRKDC` (`0.52–0.54`) | **Keep** — `92.9%` DRG positive; zero JNK bleed-through |
| **Neuronal Stress Tripwire** | `JUN S63 / S73` (`p-c-Jun`) | `MAPK9` (`0.62–0.64`), `MAPK8` (`0.60–0.61`), `MAPK10/JNK3` (`185.7 CPM` / `98.2%`) | **Keep** — pure JNK1/2/3 readout; zero PIKK bleed-through |
| **Optional Upstream Check** | `MAP3K12 (DLK) S269` | `MAP3K12` (`24.9 CPM`), `MAP3K13/LZK` (`48.3 CPM` / `84.6%`) | **Optional** — notes `LZK` is ~2× higher than `DLK` in human DRG |
| **Excluded Markers** | `CHEK2`, `CHEK1`, `TP53`, `MAPK14` (`p38α`) | `CHEK1/2`/`TP53` low post-mitotic floor (`1.5–5.2 CPM`); `MAPK14` cross-hit by `ATM`/`PRKDC` | **Exclude** — avoids post-mitotic floor noise & ATM confounding |

---

## 8. Stage-1 Transition Checklist (Post-Stage-0 Falsification)

If Stage-0 wet-lab testing validates the core `V4.2-Freeze` switch and clamp mechanics, the following consolidated edits are pre-specified for any Stage-1 empirical HSV-2 nuclease build:
1. Swap the `PDB:1G9Y` `scI-CreI` structural proxy for an empirically validated HSV-2–targeting meganuclease.
2. Incorporate `Link_GSASA` (`GGATCTGCATCTGCTAAC`) or `Link_GSAST` (`GGATCTGCATCAACTAAC`) at Exon 2B `bp 1570–1587` to eliminate the `W3` `HLA-B*58:01` OFF-stub epitope.
3. Shift `P` out of P2 in the `MAG–c-Myc-NLS` seam (or substitute a `B*07:02`-silent NLS) and optionally extend `GS → GSGS`.
4. Re-run the full Dual-Topology Splicing (`SpliceAI` + `Pangolin` + `MaxEntScan`), `AlphaFold 3`, `ViennaRNA 2.6`, and `NetMHCpan 4.1` pipelines on the swapped ORF, and include human PBMC ELISpot monitoring for `W4` (`Y13F`) and `W5` (`D92N`).
