# Stage-0 Open Wet-Lab Falsification Protocol (BSL-1 Human Neuronal Screen)

**Released by:** Sparky & Gem R&D (`sparky-gem-rd`)  
**Panel Version:** `v1.2` (`11` Non-Viral Plasmids | `25,929 bp` Total Insert Footprint)  
**Biosafety Level:** Strict **BSL-1** (100% non-viral plasmid DNA transfections; zero live HSV-2, zero viral vector packaging required in core scope)  
**Primary Cell System:** Differentiated human `SH-SY5Y` neuronal cells (optional confirmation in `hiPSC`-derived human sensory neurons)  
**License:** Public Domain Dedication (`CC0 1.0 Universal`)

---

## 1. Objective

This protocol defines a self-contained, pre-registered **Stage-0 falsification experiment** enabling any molecular biology or gene-therapy laboratory to empirically test—or falsify—the core hypotheses of the `V4.2-Freeze` gene-circuit architecture without proprietary nuclease MTAs or live viral agents:

1. **Set A (`S0-01`–`S0-05`, Split-NanoBiT Reporter):** Quantify Risdiplam dose-response (`0` to `50 nM` free unbound), true absolute `% ON` recovery against a bitwise-identical constitutive mRNA control (`S0-04`), splice-junction fidelity, parallel `cb32` Tetracycline comparator (`S0-03`), and high-copy `SNRPA-101` autoregulatory clamp compression (`S0-04` vs. matched-stem `AACAACAACA` Loop-KO `S0-05`).
2. **Set B (`S0-06`–`S0-11`, Active `scI-CreI` Nuclease + Episomal Substrate):** Quantify inducible cleavage on a `422 bp` `PDB:1G9Y` episomal substrate (`S0-11`), post-washout shutoff kinetics (`0–120 h`), and `0.00%` background-equivalent fail-dead safety across three independent failure modes (`S0-08`, `S0-09`, `S0-10`).

---

## 2. Plasmid Panel Synthesis, QC & SHA-256 Lock Registry

### 2.1 Mandatory Synthesis & Release QC Specifications

* **Plasmids `S0-01`–`S0-10` (AAV2 ITR Cassettes):** Clone full inserts preserving bilateral 145 bp AAV2 ITRs into a recombination-resistant Amp or Kan vector. Propagate exclusively in **`Stbl3` or `NEB Stable` competent cells at `30 °C`** to prevent ITR hairpin deletion. Verify every prep by **(a)** diagnostic `SmaI` or `XmaI` restriction digest confirming intact bilateral ITRs and **(b)** **100% full-plasmid Oxford Nanopore long-read sequencing** (Sanger-only verification is insufficient across ITRs).
* **Plasmid `S0-11` (`pTarget-1G9Y-ICreI-Substrate`):** Standard high-copy pUC Amp or Kan backbone (no ITRs; insert is free of `SmaI`/`XmaI`/`EcoRI`/`BamHI` sites; target sequence `5'-CAAAACGTCGTGAGACAGTTTG-3'`).
* **Purity & Format:** Endotoxin-free (`< 0.1 EU/µg`), `A260/280 = 1.80–2.00`, nuclease-free TE or water at `≥ 500 ng/µL`. Confirm Nanopore consensus insert strings match `dna_sha256` below verbatim before starting transfections.

### 2.2 Complete 11-Plasmid Cryptographic Lock Table

| Plasmid ID | Set | Length (bp) | GC % | Suggested Prep | Raw Insert DNA SHA-256 (`dna_sha256`) |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `S0-01_pV4.2-Tandem-NanoBiT` | Set A | 2,725 | 47.52% | 10 µg | `e9d04cfae47db1e21bf5c102424a875c2f517e6491e1047a0e78b3f7d5f5affa` |
| `S0-02_pV4.2-SingleRisdiON1-NanoBiT` | Set A | 2,443 | 49.16% | 10 µg | `22946e2e2bbbd4461bc2672eefde237ed19d38732a3b525f1b63c60af6d30839` |
| `S0-03_pV4.2-Tc-iPA-NanoBiT` | Set A | 1,959 | 51.91% | 10 µg | `3e513ed0ea04c916da335455c297f4d1fd1d86344f3531393f76d34c77aecee5` |
| `S0-04_pV4.2-Constit-NanoBiT` | Set A | 2,149 | 52.21% | 10 µg | `b62bd4e1b31a55aac86e1ad3def9a245dfd9dc0a195c42fa0a0435efe8d73ab1` |
| `S0-05_pV4.2-Constit-NanoBiT-MutLoop` | Set A | 2,149 | 52.12% | 10 µg | `c167f2e5afeb6c04001e47502087a8c5b84304a3c6518885577ce4cb6b2ff804` |
| `S0-06_pV4.2-Tandem-scICreI_v1.4` | Set B | 3,136 | 49.14% | 50 µg* | `eb03b26a40142a4044b326ce6abfda49608c7710a686e1c986f5f970810061fe` |
| `S0-07_pV4.2-Constit-scICreI` | Set B | 2,560 | 53.44% | 10 µg | `47a96aeb756036d620beef174f7ca6ef591373213b1d5fec54fbefabfd7eca2e` |
| `S0-08_pV4.2-FailDead-dRisdiON1` | Set B | 2,785 | 51.60% | 10 µg | `5e270d5a599ed9a1623f0c2cf606d4a4e0ec91e61efdd508eee36c82d8c65550` |
| `S0-09_pV4.2-FailDead-dRisdiON2-PTC` | Set B | 2,801 | 50.73% | 10 µg | `845c1cc1c6d77cb72dd03f54679ce0d35766eaec3741a0b809c023265b02cb50` |
| `S0-10_pV4.2-FailDead-dRisdiON2-8aaStub` | Set B | 2,800 | 50.71% | 10 µg | `f7560a24c36dee59eb1dc230cb76bba8251fb58fcb69c31e66e4242b8980ca9c` |
| `S0-11_pTarget-1G9Y-ICreI-Substrate` | Set B | 422 | 46.68% | 25 µg | `b73fc17179756df156bb394a41e6cebc0ffe159b538070114b733c000194979e` |

*\*50 µg for `S0-06` supports both SH-SY5Y assays and an optional pilot `rAAV9` mini-prep.*

---

## 3. Cell Culture & Compound Handling

* **Cell System:** Differentiated human `SH-SY5Y` neuronal cells (standard all-trans retinoic acid / BDNF differentiation protocol; nucleofection/electroporation or validated high-efficiency lipofection).
* **Inducer Dosing (Free Unbound Concentration):**
  * **Risdiplam** (analytical grade): `0, 10, 23, and 50 nM` **free unbound concentration** (adjusted for assay serum protein binding, or run in defined low-serum/BSA media). Uniform final DMSO `≤ 0.1%` across all wells including vehicle.
  * **Tetracycline HCl** (analytical grade, Module A2 only): `0, 0.75, and 2.0 µM` **free unbound concentration** (uniform final DMSO `≤ 0.1%`).
* **Biological Replication:** `n = 3` independent biological replicates per condition.

---

## 4. Set A — Switch Dynamic Range, Splice Fidelity & SNRPA Clamp (`S0-01`–`S0-05`)

| Module | Plasmids | Treatment / Titration | Required Readouts | Pre-Registered Pass Target |
| :--- | :--- | :--- | :--- | :--- |
| **A1. Dual-Gate Dose-Response & Absolute % ON** | `S0-01` (Lead), `S0-02` (Bench A), `S0-04` (Constit Ctrl) | `0, 10, 23, 50 nM` free Risdiplam (`48 h`, `n = 3`) | (1) Normalized NanoBiT luminescence (to co-transfected Firefly/Renilla control); (2) `RT-ddPCR` quantifying `-R1/-R2`, `+R1/-R2`, and `+R1/+R2` isoforms; (3) Optional: long-read cDNA amplicon seq (`≥ 10,000` reads/condition on `S0-01` OFF vs. ON) | `S0-01` `≥ 100×` ON/OFF fold-change (`0` vs. `23–50 nM`); `≥ 25%` absolute `% ON` vs. `S0-04`; `< 5%` cryptic splice reads |
| **A2. Benchmark B `Tc-iPA` Fallback** | `S0-03` (Bench B), `S0-04` (Constit Ctrl) | `0, 0.75, 2.0 µM` free Tetracycline (`48 h`, `n = 3`) | Normalized NanoBiT luminescence + `RT-ddPCR` or `3'-RACE` poly(A) read-through ratio | Parallel switch comparator; if `0 µM` basal cleavage is too tight, deploy pre-cleared 1-nt SDM backup (`bp 416 T→C`, `TTTACTGCCTA`) |
| **A3. `SNRPA` Autoregulatory Clamp Proof** | `S0-04` (WT Loop) vs. `S0-05` (`AACAACAACA` Loop-KO), plus `S0-01` (`+23 nM` Risdiplam) | Low (`5 ng`) vs. High (`500 ng`) plasmid DNA input (`100×` copy-number sweep, total DNA mass-balanced with inert stuffer DNA, `n = 3`) | Normalized NanoBiT luminescence fold-change (`500 ng / 5 ng`) + parallel plasmid copy-number qPCR normalization | `≥ 6×` clamp compression in `S0-04` relative to unclamped `S0-05` at `500 ng` |

---

## 5. Set B — Inducible Episomal Cleavage, Washout Kinetics & Fail-Dead Proof (`S0-06`–`S0-11`)

Every Set B well is co-transfected with `S0-11_pTarget-1G9Y-ICreI-Substrate` at a constant mass ratio. Cleavage is quantified directly on the `422 bp` episomal amplicon (yielding asymmetric `181 + 241 bp` `T7E1` cut fragments and deep paired-end amplicon NGS indel calls).

| Module | Plasmids (Each + `S0-11`) | Treatment / Schedule | Required Readouts | Pre-Registered Pass Target |
| :--- | :--- | :--- | :--- | :--- |
| **B1. Inducible Cleavage & Activity Normalization** | `S0-06` (Lead), `S0-07` (Constit Ctrl), Empty/Vehicle | `0, 23, 50 nM` free Risdiplam (`72 h`, `n = 3`) | (1) Deep amplicon NGS (`≥ 10,000×` depth) on `422 bp` `S0-11` amplicon (`% indels` & intact depletion); (2) Orthogonal `T7E1` digest (`181 + 241 bp`); (3) Optional: nuclear/cytoplasmic fractionated Western blot or Capillary Western/Jess | `0.00%` above vehicle at `0 nM`; robust cleavage at `23–50 nM` matching `≥ 90%` specific activity normalized to `S0-07` nuclear protein |
| **B2. Post-Washout Shutoff Kinetics** | `S0-06` + `S0-11` | `48 h` pulse at `23 nM` Risdiplam → `3×` media washout → harvests at `0, 24, 48, 72, 120 h` post-washout (`n = 3`) | Decay of `+R1/+R2` mRNA (`RT-ddPCR`), nuclear protein decay (if selected), and amplicon NGS confirming arrest of new cleavage | Return to baseline OFF splicing and nuclear protein clearance within `48–72 h` post-washout |
| **B3. Triple Fail-Dead Safety Proof** | `S0-08` (`ΔR1`), `S0-09` (`ΔR2` PTC), `S0-10` (`ΔR2` 8-aa Stub) | `0 nM` AND `50 nM` free Risdiplam (`72 h`, `n = 3`) | Deep amplicon NGS (`≥ 10,000×` read depth) on `S0-11` + splicing ratio check vs. active `S0-06` | Strictly **`0.00%` above vehicle background** cleavage across all three fail-dead mutants even at `50 nM` Risdiplam |

---

## 6. Diagnostic Pivot Decision Rules

* **Pivot 1 (Gate 1 vs. Gate 2 `EC50,u` Split):** Compare `S0-01` (Tandem) directly against `S0-02` (`SingleRisdiON1`). If `S0-02` induces cleanly at `23 nM` while `S0-01` lags, `RT-ddPCR` distinguishes whether `RisdiON-2` requires splice-site tuning (`+R1/-R2` accumulation) before advancing.
* **Pivot 2 (Risdiplam vs. Tetracycline Track):** If `S0-01` fails to clear `≥ 100×` dynamic range or `≥ 25%` absolute `% ON` recovery at `23 nM` free Risdiplam, `S0-03` (`cb32` `Tc-iPA`, backed by the pre-cleared `bp 416 T→C` SDM variant) supplies an immediate parallel readout from the same Stage-0 plate.

---

## 7. Optional Follow-On Validation Modules

* **Extension C1 — `hiPSC`-Derived Human Sensory Neurons (`hiPSC-SNs`) & Targeted 3-Marker Phospho-Safety Panel:** Replicate lead conditions (`S0-01`, `S0-04`, `S0-06`, `S0-07`, `S0-11`; Vehicle vs. `0` vs. `23 nM` Risdiplam) in `hiPSC-SNs` with ICC/HCI or Capillary Western readouts for **`γH2AX` (`Ser139`)**, **`p-53BP1` (`Ser892`/`Ser1086`)**, and **`p-c-Jun` (`Ser63`/`Ser73`)** (excluding low-floor post-mitotic markers `p-CHK1`, `p-CHK2`, `p-p53`, and ATM-confounded `p-p38 MAPK`).
* **Extension C2 — Pilot `rAAV9` Monomer Packaging QC:** Small-scale research-grade `rAAV9` packaging of `S0-06` (`3,136 bp`) with `ddPCR` titer and **full-virion Oxford Nanopore sequencing** to verify `> 90%` full-length monomer packaging integrity.
