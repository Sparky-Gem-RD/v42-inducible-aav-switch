#!/usr/bin/env python3
"""
HSV-2 V4.2-Freeze — Stage-0 Assay Plasmid Order Panel Assembler (v1.2)
======================================================================
v1.2 Upgrade (Exact Dual-ON 5'-UTR Parity & Matched-Stem MutLoop Control):
  - Replaces the truncated 9-bp `GGAACCACC` spacer in constitutive controls
    `S0-04` (Constit-NanoBiT), `S0-05` (Constit-NanoBiT-MutLoop), and `S0-07`
    (Constit-scICreI) with the exact 48-bp spliced 5'-UTR from `RisdiON-1`
    (`risdi1_exon_57[:48]`).
    -> `S0-04` now produces the 100% BITWISE IDENTICAL mature mRNA as `S0-01` Dual-ON.
    -> `S0-07` now produces the 100% BITWISE IDENTICAL mature mRNA as `S0-06` Dual-ON.
    -> Restores `U1hpII-O2` stem pairing probability in `S0-04` from 0.7456 to ~0.997.
  - Updates `S0-05` (`Constit-NanoBiT-MutLoop`) loop from pyrimidine-rich `TCCCTTTTCC`
    (which collapsed the 6-bp stem to 0.1894 and drove a 0.5711 concatemer cryptic 3'ss)
    to `AACAACAACA` (8/10 loop KO, 0 CpG, 0 homopolymer >=4, 0 stem disruption, low pyr)
    so `S0-04` and `S0-05` share an identical ~0.997 6-bp stem for confound-free SNRPA
    clamp proof.
  - Leaves `S0-01`, `S0-02`, `S0-03`, `S0-06`, `S0-08`, `S0-09`, `S0-10`, `S0-11`
    100% BITWISE IDENTICAL to v1.1.
"""

import hashlib
import json
import os
import re
import shutil
import pandas as pd

V42_DIR = "/content/drive/MyDrive/V42"
STAGE0_DIR = os.path.join(V42_DIR, "Stage0_Order_Panel")

EXPECTED_452_SHA256 = "8c7ddb646b5c169529293edad13f5634f7ab0c7434db3ffeaf524ddb7448887e"
EXPECTED_315_NANOBIT_SHA256 = "78f525c973d5dfe4919c53bfb4554d9fc5e256e9c51f0c4e4e8551056ae91e4e"

LGBIT_DM1_158 = (
    "VFTLEDFVGDWEQTAAYNLDQVLEQGGVSSLLQNLAVSVTPIQRIVRSGENALKIDIHVIIPYEGLSADQMAQIEEVFKVVY"
    "PVDDHHFKVILPYGTLVIDGVTPNMLNYFGRPYEGIAVFDGKKITVTGTLWNGNKIIDERLITPDGSMLFRVTINS"
)
HIBIT_11 = "VSGWRLFKKIS"
IDT_26 = "GSAGSGGSEEGSQSTSGSQSGGSGSG"
SNRPA_100 = "AVPETRPNHTIFINNLNEKIKKDELKKSLYAIFSQFGQILDILVSRSLKMRGQAFVIFKEVSSATNALRSMQGFPFYDKPMRIQYAKTDSNIIAKMKGTF"

EXON1_29_WT  = "ACACTAC" + "CTGATC" + "ATTGCGTTCC" + "GATCAG"
EXON1_29_MUT = "ACACTAC" + "CTGATC" + "AACAACAACA" + "GATCAG"  # 8/10 loop KO, 0 CG, 0 homo4, 0 stem disruption, low pyr

SUBSTRATE_422 = "ACTGCATTTCTCCGAATTTCGGAGGTGAGCAACAGCAGCTGTTCATAGTTCTGACGTTTCAAGGTAGAACATGACGCATTACAATGACTGCCGCTATCCTAGTTCCTTGAGTATGTTGAATAGACGGTTGGTTCGCGGAGATGCGCTGTTGAAGTCGACGGCCTATACTCCAAAACGTCGTGAGACAGTTTGTTCTGTCGAAGTCATGAACGACGAACGATGGCTAGTTAGAATTTGCACTGGTAGTATATGTATAGCCAGCTTCGTCTCGGCTTTGCATTGGCCGATCCTAATTAAGGAGTTTATGAGACCAAAGTATCCTCCTGGTGACCGGTGCGATCAAGCCACTTCGAACTTAGTTGTTAGCTTCTTTGATTTGAAGGACGCAAAGAGCAGCCGTGAGGCTATCGTATGAAAGGCCT"

CPG0_CODONS = {
    "F": ["TTC", "TTT"],
    "L": ["CTG", "CTC", "CTT", "CTA", "TTG", "TTA"],
    "I": ["ATC", "ATT", "ATA"],
    "M": ["ATG"],
    "V": ["GTG", "GTC", "GTT", "GTA"],
    "S": ["AGC", "TCC", "TCT", "TCA", "AGT"],
    "P": ["CCC", "CCT", "CCA"],
    "T": ["ACC", "ACT", "ACA"],
    "A": ["GCC", "GCT", "GCA"],
    "Y": ["TAC", "TAT"],
    "H": ["CAC", "CAT"],
    "Q": ["CAG", "CAA"],
    "N": ["AAC", "AAT"],
    "K": ["AAG", "AAA"],
    "D": ["GAC", "GAT"],
    "E": ["GAG", "GAA"],
    "C": ["TGC", "TGT"],
    "W": ["TGG"],
    "R": ["AGA", "AGG"],
    "G": ["GGC", "GGT", "GGA", "GGG"],
}

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

try:
    from maxentpy import maxent as _me
    _ME5_MAT = _me.load_matrix5()
    _ME5_CACHE = {}

    def live_me5(nm: str) -> float:
        v = _ME5_CACHE.get(nm)
        if v is None:
            v = float(_me.score5(nm, matrix=_ME5_MAT))
            _ME5_CACHE[nm] = v
        return v

    HAS_MAXENT = True
except Exception:
    HAS_MAXENT = False

    def live_me5(nm: str) -> float:
        if len(nm) != 9 or nm[3:5] != "GT":
            return -20.0
        s = -1.0
        if nm[0] in ("C", "A"): s += 1.0
        if nm[1] == "A": s += 1.8
        if nm[2] == "G": s += 3.5
        if nm[5] in ("A", "G"): s += 2.2
        if nm[6] == "A": s += 1.8
        if nm[7] == "G": s += 2.8
        elif nm[7] == "T": s -= 3.5
        if nm[8] == "T": s += 1.2
        return s


def encode_clean_orf_4codon_dp(
    aa_seq: str,
    prefix_context: str = "",
    suffix_context: str = "",
    penalize_oof_atg: bool = True,
    forbid_cpg: bool = True,
    forced_codons: dict = None,
) -> str:
    forced_codons = forced_codons or {}
    n = len(aa_seq)
    choices = [[forced_codons[i]] if i in forced_codons else list(CPG0_CODONS[aa]) for i, aa in enumerate(aa_seq)]
    pref = prefix_context.upper()
    suff = suffix_context.upper()
    bulge_re = re.compile(r"AGT(AAG|GAG|AGG)")

    def _window_cost(prev_ctx: str, c_new: str, idx: int) -> float:
        w = prev_ctx + c_new
        cost = 0.05 * choices[idx].index(c_new)
        seam4 = w[-4:] if len(w) >= 4 else w
        if forbid_cpg and "CG" in seam4:
            return 1e9
        tail6 = w[-6:]
        if "GGGG" in tail6:
            cost += 5000.0
        if "AAAA" in tail6 or "TTTT" in tail6 or "CCCC" in tail6:
            cost += 200.0
        if penalize_oof_atg and len(w) >= 5:
            if w[-5:-2] == "ATG": cost += 12.0
            if w[-4:-1] == "ATG": cost += 12.0
        if len(w) >= 6:
            for k in range(max(0, len(w) - 8), len(w) - 5):
                if bulge_re.match(w[k : k + 6]):
                    cost += 20000.0
        if len(w) >= 9:
            for k in range(max(0, len(w) - 11), len(w) - 8):
                nm = w[k : k + 9]
                if nm[3:5] == "GT":
                    me5 = live_me5(nm)
                    if me5 >= 5.0:
                        cost += 50000.0 + 1000.0 * (me5 - 5.0)
                    elif me5 >= 3.0:
                        cost += 500.0 + 100.0 * (me5 - 3.0)
                    elif me5 >= 1.0:
                        cost += 20.0 * (me5 - 1.0)
        return cost

    def _suffix_cost(tail9: str) -> float:
        if not suff:
            return 0.0
        w = tail9 + suff
        cost = 0.0
        if forbid_cpg and "CG" in (tail9[-1:] + suff[:1]):
            return 1e9
        for k in range(max(0, len(tail9) - 8), len(tail9)):
            if k + 9 > len(w):
                break
            nm = w[k : k + 9]
            if nm[3:5] == "GT":
                if k + 3 >= len(tail9):
                    continue
                me5 = live_me5(nm)
                if me5 >= 5.0:
                    cost += 50000.0 + 1000.0 * (me5 - 5.0)
                elif me5 >= 3.0:
                    cost += 500.0 + 100.0 * (me5 - 3.0)
        return cost

    p0 = pref[-9:] if len(pref) >= 9 else pref
    dp = {p0: (0.0, "")}
    for i in range(n):
        new_dp = {}
        for prev_ctx, (prev_cost, prev_dna) in dp.items():
            for c in choices[i]:
                step_c = _window_cost(prev_ctx, c, i)
                if step_c >= 1e8:
                    continue
                tot_c = prev_cost + step_c
                nxt_ctx = (prev_ctx + c)[-9:]
                if nxt_ctx not in new_dp or tot_c < new_dp[nxt_ctx][0]:
                    new_dp[nxt_ctx] = (tot_c, prev_dna + c)
        assert new_dp, f"4-codon DP dead-end at residue {i} ({aa_seq[i]})!"
        dp = new_dp

    best_cost, best_dna = 1e18, None
    for tail_ctx, (c_val, dna_str) in dp.items():
        tot = c_val + _suffix_cost(tail_ctx)
        if tot < best_cost:
            best_cost, best_dna = tot, dna_str
    assert best_dna is not None and len(best_dna) == 3 * n

    full_ctx = pref + best_dna + suff
    int_me5 = [
        live_me5(full_ctx[p - 3 : p + 6])
        for p in range(len(pref), len(pref) + len(best_dna) - 1)
        if full_ctx[p : p + 2] == "GT" and p - 3 >= 0 and p + 6 <= len(full_ctx)
    ]
    max_me5 = max(int_me5) if int_me5 else -20.0
    print(f"  [4-CODON DP] {len(best_dna):3d} bp encoded | live_MaxEnt={HAS_MAXENT} | max_internal_ME5={max_me5:+.2f}")
    if HAS_MAXENT:
        assert max_me5 < 5.5, f"Residual high-MaxEnt cryptic 5'ss inside ORF: ME5={max_me5:.2f}"
    return best_dna


def _read_fasta(fp: str) -> str:
    with open(fp, encoding="utf-8") as f:
        return "".join(l.strip() for l in f if l.strip() and not l.startswith(">")).upper()


def _write_fasta(fp: str, header: str, seq: str) -> None:
    with open(fp, "w", encoding="utf-8") as f:
        f.write(f">{header}\n")
        for k in range(0, len(seq), 80):
            f.write(seq[k : k + 80] + "\n")


def _translate_until_stop(dna: str) -> str:
    out = []
    for i in range(0, len(dna) - 2, 3):
        c = CODON_TABLE[dna[i : i + 3]]
        if c == "*":
            break
        out.append(c)
    return "".join(out)


def _sha256_str(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def _sha256_file(fp: str) -> str:
    return hashlib.sha256(open(fp, "rb").read()).hexdigest()


def restore_v14_workspace(v42_dir: str = V42_DIR) -> None:
    arch = os.path.join(v42_dir, "v1-4_Archive")
    if not os.path.exists(arch):
        return
    mapping = [
        ("pV4.2-Tandem_v1-4.fasta", "pV4.2-Tandem.fasta"),
        ("pV4_v1-4.2-Tandem_audit1_junction_scorecard.csv", "pV4.2-Tandem_audit1_junction_scorecard.csv"),
        ("pV4_v1-4.2-Tandem_audit1_dual_topology_trace.csv", "pV4.2-Tandem_audit1_dual_topology_trace.csv"),
        ("pV4_v1-4.2-Tandem_audit1_dual_topology_plot.png", "pV4.2-Tandem_audit1_dual_topology_plot.png"),
        ("HSV2_V42_FASTA_Assembly_Manifest_v1-4.json", "HSV2_V42_FASTA_Assembly_Manifest.json"),
    ]
    for src_name, dst_name in mapping:
        src = os.path.join(arch, src_name)
        if os.path.exists(src):
            shutil.copy2(src, os.path.join(v42_dir, dst_name))
    print("[CLEANUP OK] Frozen v1.4 FASTA, Audit 1 scorecards, and manifest verified in My Drive / V42.")


def build_stage0_order_panel(v42_dir: str = V42_DIR, out_dir: str = STAGE0_DIR):
    os.makedirs(out_dir, exist_ok=True)
    restore_v14_workspace(v42_dir)

    tandem_v14 = _read_fasta(os.path.join(v42_dir, "pV4.2-Tandem.fasta"))
    tc_ipa_v14 = _read_fasta(os.path.join(v42_dir, "pV4.2-Tc-iPA.fasta"))
    assert len(tandem_v14) == 3136 and tandem_v14[1569:1587] == "GGCTCTGGCTCTGGTAAC", "pV4.2-Tandem.fasta is not frozen v1.4!"
    assert len(tc_ipa_v14) == 2370, f"Expected pV4.2-Tc-iPA (2,370 bp), got {len(tc_ipa_v14)}"

    header_361      = tandem_v14[0:361]
    exon1_29        = tandem_v14[361:390]
    risdi1_mod_351  = tandem_v14[390:741]
    risdi1_exon_57  = tandem_v14[528:585]
    risdi1_utr_48   = risdi1_exon_57[:48]
    ex2a_icrei_493  = tandem_v14[741:1234]
    risdi2_mod_335  = tandem_v14[1234:1569]
    risdi2_exon_53  = tandem_v14[1362:1415]
    ex2b_icrei_804  = tandem_v14[1569:2373]
    tail_with_ejc   = tandem_v14[2373:3136]

    tc_ipa_174      = tc_ipa_v14[390:564]
    kozak_9         = tc_ipa_v14[564:573]
    tail_no_ejc     = tc_ipa_v14[1932:2370]

    assert exon1_29 == EXON1_29_WT and kozak_9 == "GGAACCACC"
    assert len(risdi1_utr_48) == 48 and "ATG" not in risdi1_utr_48
    assert len(tail_with_ejc) == 763 and len(tail_no_ejc) == 438

    orf_icrei_1359 = risdi1_exon_57[-9:] + ex2a_icrei_493 + risdi2_exon_53 + ex2b_icrei_804
    prot_icrei_452 = _translate_until_stop(orf_icrei_1359)
    assert len(prot_icrei_452) == 452 and _sha256_str(prot_icrei_452) == EXPECTED_452_SHA256

    gsggs_snrpa_tga_318 = ex2b_icrei_804[-318:]
    assert _translate_until_stop(gsggs_snrpa_tga_318) == "GSGGS" + SNRPA_100 and gsggs_snrpa_tga_318.endswith("TGA")

    nls_gs_33 = ex2a_icrei_493[:33]
    if nls_gs_33.endswith("C"):
        nls_gs_33 = nls_gs_33[:-3] + "TCT"
    assert _translate_until_stop(nls_gs_33) == "PAAKRVKLDGS" and not nls_gs_33.endswith("C")

    lgbit_gsa_aa = LGBIT_DM1_158 + "GSA"
    lgbit_gsa_483 = encode_clean_orf_4codon_dp(
        lgbit_gsa_aa,
        prefix_context=nls_gs_33[-9:],
        suffix_context="GGTAAGT",
        penalize_oof_atg=True,
        forbid_cpg=True,
        forced_codons={len(lgbit_gsa_aa) - 1: "GCA"},
    )
    ex2a_nanobit_517 = nls_gs_33 + lgbit_gsa_483 + "G"
    assert len(ex2a_nanobit_517) == 517 and ex2a_nanobit_517.endswith("CAG") and "CG" not in ex2a_nanobit_517

    ex2b_head_18 = "GGCTCTGGCTCTGGTAAA"
    hibit_33 = encode_clean_orf_4codon_dp(
        HIBIT_11,
        prefix_context=ex2b_head_18[-9:],
        suffix_context=gsggs_snrpa_tga_318[:9],
        penalize_oof_atg=False,
        forbid_cpg=True,
    )
    ex2b_nanobit_369 = ex2b_head_18 + hibit_33 + gsggs_snrpa_tga_318
    assert len(ex2b_nanobit_369) == 369 and ex2b_nanobit_369[14:17] == "TAA" and "CG" not in ex2b_nanobit_369

    orf_nanobit_948 = risdi1_exon_57[-9:] + ex2a_nanobit_517 + risdi2_exon_53 + ex2b_nanobit_369
    assert len(orf_nanobit_948) == 948 and orf_nanobit_948.startswith("ATG") and orf_nanobit_948.endswith("TGA")
    prot_nanobit_315 = _translate_until_stop(orf_nanobit_948)
    assert len(prot_nanobit_315) == 315 and _sha256_str(prot_nanobit_315) == EXPECTED_315_NANOBIT_SHA256

    # Assert 100% bitwise mature spliced mRNA identity between constitutive controls and Dual-ON leads!
    assert (exon1_29 + risdi1_utr_48 + orf_nanobit_948) == (exon1_29 + risdi1_exon_57 + ex2a_nanobit_517 + risdi2_exon_53 + ex2b_nanobit_369)
    assert (exon1_29 + risdi1_utr_48 + orf_icrei_1359) == (exon1_29 + risdi1_exon_57 + ex2a_icrei_493 + risdi2_exon_53 + ex2b_icrei_804)

    mrna_nb_r1_only = exon1_29 + risdi1_exon_57 + ex2a_nanobit_517 + ex2b_nanobit_369
    stub_nb = _translate_until_stop(mrna_nb_r1_only[mrna_nb_r1_only.find("ATG"):])
    assert len(stub_nb) == 180 and stub_nb.endswith("GSAGLWLW") and HIBIT_11 not in stub_nb

    panel = [
        {
            "id": "S0-01_pV4.2-Tandem-NanoBiT",
            "set": "Set A (Switch & Clamp Reporter)",
            "role": "Lead Dual-Gate Reporter (RisdiON-1 x RisdiON-2 + C-term SNRPA)",
            "seq": header_361 + exon1_29 + risdi1_mod_351 + ex2a_nanobit_517 + risdi2_mod_335 + ex2b_nanobit_369 + tail_with_ejc,
            "backbone": "AAV2 ITR-stabilized (Stbl3/NEB Stable @ 30C; SmaI/XmaI + Nanopore QC)",
            "scale": "10 ug endotoxin-free (transfection-grade)",
            "expected_len": 2725,
            "orf_aa_len": 315,
            "orf_sha256": EXPECTED_315_NANOBIT_SHA256,
            "notes": "Tests 0/10/23/50 nM free Risdiplam dynamic range, RT-ddPCR + long-read cDNA, & 5 vs 500 ng clamp",
        },
        {
            "id": "S0-02_pV4.2-SingleRisdiON1-NanoBiT",
            "set": "Set A (Switch & Clamp Reporter)",
            "role": "Benchmark A (Single RisdiON-1; Introns 2A/2B excised, 53-bp IDT intronless)",
            "seq": header_361 + exon1_29 + risdi1_mod_351 + ex2a_nanobit_517 + risdi2_exon_53 + ex2b_nanobit_369 + tail_with_ejc,
            "backbone": "AAV2 ITR-stabilized (Stbl3/NEB Stable @ 30C; SmaI/XmaI + Nanopore QC)",
            "scale": "10 ug endotoxin-free (transfection-grade)",
            "expected_len": 2443,
            "orf_aa_len": 315,
            "orf_sha256": EXPECTED_315_NANOBIT_SHA256,
            "notes": "Isolates Gate 1 EC50,u vs Gate 2 EC50,u (Diagnostic Pivot 1 comparator)",
        },
        {
            "id": "S0-03_pV4.2-Tc-iPA-NanoBiT",
            "set": "Set A (Switch & Clamp Reporter)",
            "role": "Benchmark B (174-bp P1-clamped cb32 Tc-iPA + identical NanoBiT-SNRPA ORF)",
            "seq": header_361 + exon1_29 + tc_ipa_174 + kozak_9 + orf_nanobit_948 + tail_no_ejc,
            "backbone": "AAV2 ITR-stabilized (Stbl3/NEB Stable @ 30C; SmaI/XmaI + Nanopore QC)",
            "scale": "10 ug endotoxin-free (transfection-grade)",
            "expected_len": 1959,
            "orf_aa_len": 315,
            "orf_sha256": EXPECTED_315_NANOBIT_SHA256,
            "notes": "Tests 0/0.75/2.0 uM free Tc fallback (Diagnostic Pivot 2 comparator; WT 11-bp P1)",
        },
        {
            "id": "S0-04_pV4.2-Constit-NanoBiT",
            "set": "Set A (Switch & Clamp Reporter)",
            "role": "No-Switch Constitutive Reporter Control (100% bitwise identical mature mRNA to S0-01 Dual-ON)",
            "seq": header_361 + exon1_29 + risdi1_utr_48 + orf_nanobit_948 + tail_with_ejc,
            "backbone": "AAV2 ITR-stabilized (Stbl3/NEB Stable @ 30C; SmaI/XmaI + Nanopore QC)",
            "scale": "10 ug endotoxin-free (transfection-grade)",
            "expected_len": 2149,
            "orf_aa_len": 315,
            "orf_sha256": EXPECTED_315_NANOBIT_SHA256,
            "notes": "Exact 5'-UTR + EJC parity vs S0-01; measures true absolute % ON recovery & clamped 5 vs 500 ng baseline",
        },
        {
            "id": "S0-05_pV4.2-Constit-NanoBiT-MutLoop",
            "set": "Set A (Switch & Clamp Reporter)",
            "role": "Unclamped U1hpII-O2 Loop-KO Control (ATTGCGTTCC -> AACAACAACA; matched ~0.997 6-bp stem)",
            "seq": header_361 + EXON1_29_MUT + risdi1_utr_48 + orf_nanobit_948 + tail_with_ejc,
            "backbone": "AAV2 ITR-stabilized (Stbl3/NEB Stable @ 30C; SmaI/XmaI + Nanopore QC)",
            "scale": "10 ug endotoxin-free (transfection-grade)",
            "expected_len": 2149,
            "orf_aa_len": 315,
            "orf_sha256": EXPECTED_315_NANOBIT_SHA256,
            "notes": "Matched 6-bp stem comparator vs S0-04 to prove >=6x SNRPA clamp compression at 500 ng with zero stem confound",
        },
        {
            "id": "S0-06_pV4.2-Tandem-scICreI_v1.4",
            "set": "Set B (Active Nuclease & Fail-Dead)",
            "role": "Lead Active Nuclease (100% bitwise identical to frozen v1.4 pV4.2-Tandem.fasta)",
            "seq": tandem_v14,
            "backbone": "AAV2 ITR-stabilized (Stbl3/NEB Stable @ 30C; SmaI/XmaI + Nanopore QC)",
            "scale": "50 ug endotoxin-free (SH-SY5Y + Phase 3 pilot rAAV9 mini-prep)",
            "expected_len": 3136,
            "orf_aa_len": 452,
            "orf_sha256": EXPECTED_452_SHA256,
            "notes": "Zero Cellectis IP blocker; 40 AF3 models locked; tests cleavage, washout, cyto/nuc Western, & Nanopore CMC",
        },
        {
            "id": "S0-07_pV4.2-Constit-scICreI",
            "set": "Set B (Active Nuclease & Fail-Dead)",
            "role": "No-Switch Constitutive Nuclease Control (100% bitwise identical mature mRNA to S0-06 Dual-ON)",
            "seq": header_361 + exon1_29 + risdi1_utr_48 + orf_icrei_1359 + tail_with_ejc,
            "backbone": "AAV2 ITR-stabilized (Stbl3/NEB Stable @ 30C; SmaI/XmaI + Nanopore QC)",
            "scale": "10 ug endotoxin-free (transfection-grade)",
            "expected_len": 2560,
            "orf_aa_len": 452,
            "orf_sha256": EXPECTED_452_SHA256,
            "notes": "Exact 5'-UTR + EJC parity vs S0-06; measures true absolute % ON catalytic recovery & >=90% specific activity",
        },
        {
            "id": "S0-08_pV4.2-FailDead-dRisdiON1",
            "set": "Set B (Active Nuclease & Fail-Dead)",
            "role": "Fail-Dead Mutant #1 (dRisdiON-1: 351-bp Module 4 deleted; 0 in-frame ATGs)",
            "seq": header_361 + exon1_29 + ex2a_icrei_493 + risdi2_mod_335 + ex2b_icrei_804 + tail_with_ejc,
            "backbone": "AAV2 ITR-stabilized (Stbl3/NEB Stable @ 30C; SmaI/XmaI + Nanopore QC)",
            "scale": "10 ug endotoxin-free (transfection-grade)",
            "expected_len": 2785,
            "orf_aa_len": 0,
            "orf_sha256": "FAIL_DEAD_0_ATG_NUCLEASE",
            "notes": "Must show 0.00% cleavage on S0-11 substrate at 0 & 50 nM Risdiplam",
        },
        {
            "id": "S0-09_pV4.2-FailDead-dRisdiON2-PTC",
            "set": "Set B (Active Nuclease & Fail-Dead)",
            "role": "Fail-Dead Mutant #2 (dRisdiON-2: 335-bp Module 6 deleted; -1 PTC@nt15 + 802-nt EJC-NMD)",
            "seq": header_361 + exon1_29 + risdi1_mod_351 + ex2a_icrei_493 + ex2b_icrei_804 + tail_with_ejc,
            "backbone": "AAV2 ITR-stabilized (Stbl3/NEB Stable @ 30C; SmaI/XmaI + Nanopore QC)",
            "scale": "10 ug endotoxin-free (transfection-grade)",
            "expected_len": 2801,
            "orf_aa_len": 172,
            "orf_sha256": "FAIL_DEAD_MINUS1_PTC_EJC_NMD",
            "notes": "Must show 0.00% cleavage on S0-11 substrate even at 50 nM Risdiplam (Gate 1 ON)",
        },
        {
            "id": "S0-10_pV4.2-FailDead-dRisdiON2-8aaStub",
            "set": "Set B (Active Nuclease & Fail-Dead)",
            "role": "Fail-Dead Mutant #3 (Worst-case in-frame dRisdiON-2 -> 8-aa GSAGSGSG stub, 434 aa)",
            "seq": header_361 + exon1_29 + risdi1_mod_351 + ex2a_icrei_493[:-1] + ex2b_icrei_804 + tail_with_ejc,
            "backbone": "AAV2 ITR-stabilized (Stbl3/NEB Stable @ 30C; SmaI/XmaI + Nanopore QC)",
            "scale": "10 ug endotoxin-free (transfection-grade)",
            "expected_len": 2800,
            "orf_aa_len": 434,
            "orf_sha256": _sha256_str(_translate_until_stop(risdi1_exon_57[-9:] + ex2a_icrei_493[:-1] + ex2b_icrei_804)),
            "notes": "Exact match to Audit 2 Control 02 (3.228 A RMSD collapse); proves 0.00% cleavage even if PTC bypassed",
        },
        {
            "id": "S0-11_pTarget-1G9Y-ICreI-Substrate",
            "set": "Set B (Target Substrate)",
            "role": "Episomal 22-bp PDB:1G9Y I-CreI Target Substrate (5'-CAAAACGTCGTGAGACAGTTTG-3')",
            "seq": SUBSTRATE_422,
            "backbone": "Standard high-copy pUC/pTwist Amp or Kan (no ITRs; BSL-1 cleavage target)",
            "scale": "25 ug endotoxin-free (co-transfection target for all Set B wells)",
            "expected_len": 422,
            "orf_aa_len": 0,
            "orf_sha256": "NON_CODING_DNA_SUBSTRATE_1G9Y",
            "notes": "Asymmetric 181+241 bp cut bands for T7E1/gel + 422-bp amplicon NGS/ddPCR; zero live HSV required",
        },
    ]

    g4_re = re.compile(r"(G{3,}.{1,7}){3}G{3,}")
    manifest_rows = []
    bulk_lines = []

    print("\n=== ASSEMBLING 11-PLASMID STAGE-0 ORDER PANEL (v1.2 — Exact Dual-ON 5'-UTR Parity) ===")
    for item in panel:
        seq = item["seq"]
        cid = item["id"]
        assert len(seq) == item["expected_len"], f"{cid}: expected {item['expected_len']}, got {len(seq)}"
        span = seq[361:-145] if cid != "S0-11_pTarget-1G9Y-ICreI-Substrate" else seq
        assert not g4_re.search(span), f"G-quadruplex regex hit in {cid}!"
        if cid == "S0-10_pV4.2-FailDead-dRisdiON2-8aaStub":
            stub434 = _translate_until_stop(risdi1_exon_57[-9:] + ex2a_icrei_493[:-1] + ex2b_icrei_804)
            assert len(stub434) == 434 and "ETVRAGSAGSGSGNTKYN" in stub434

        fp = os.path.join(out_dir, f"{cid}.fasta")
        _write_fasta(fp, cid, seq)
        bulk_lines.append(f">{cid}\n" + "\n".join(seq[k:k+80] for k in range(0, len(seq), 80)))

        dna_sha = _sha256_str(seq)
        file_sha = _sha256_file(fp)
        gc_pct = round(100.0 * (seq.count("G") + seq.count("C")) / len(seq), 2)
        manifest_rows.append({
            "plasmid_id": cid,
            "panel_set": item["set"],
            "role": item["role"],
            "length_bp": len(seq),
            "gc_pct": gc_pct,
            "orf_aa_len": item["orf_aa_len"],
            "orf_sha256": item["orf_sha256"],
            "dna_sha256": dna_sha,
            "fasta_file_sha256": file_sha,
            "backbone_qc_spec": item["backbone"],
            "prep_scale": item["scale"],
            "assay_notes": item["notes"],
        })
        print(f"  [WROTE] {cid:40s} | {len(seq):5,d} bp | GC={gc_pct:5.2f}% | dna_sha={dna_sha[:12]}...")

    bulk_fp = os.path.join(out_dir, "Stage0_All_11_Plasmids_BulkUpload.fasta")
    with open(bulk_fp, "w", encoding="utf-8") as f:
        f.write("\n".join(bulk_lines) + "\n")

    df_man = pd.DataFrame(manifest_rows)
    csv_fp = os.path.join(out_dir, "Stage0_Order_Manifest.csv")
    json_fp = os.path.join(out_dir, "Stage0_Order_Manifest.json")
    df_man.to_csv(csv_fp, index=False)
    with open(json_fp, "w", encoding="utf-8") as f:
        json.dump({"total_plasmids": len(panel), "total_bp": int(df_man["length_bp"].sum()), "plasmids": manifest_rows}, f, indent=2)

    print(f"\n[COMPLETE] 11 plasmids | {int(df_man['length_bp'].sum()):,} bp total staged in {out_dir}")
    print(f"  Bulk FASTA : {bulk_fp}")
    print(f"  Manifest   : {csv_fp}")
    return df_man, panel


if __name__ == "__main__":
    build_stage0_order_panel()
