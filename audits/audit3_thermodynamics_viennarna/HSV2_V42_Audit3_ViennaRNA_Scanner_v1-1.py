#!/usr/bin/env python3
"""
HSV-2 V4.2-Freeze â€” Audit 3 ViennaRNA 2.6 Thermodynamic Gate Scanner (v1.1)
=========================================================================
Fixes the 1-bp index offset in Gate 3D (`41:51` -> `42:52`, bulge `-1A` `44` -> `45`)
and runs all four V4.2-Freeze RNA secondary-structure & thermodynamic gates directly
against the frozen v1.4 FASTAs in `/content/drive/MyDrive/V42/`:

  - Gate 3A â€” U1hpII-O2 Hairpin Integrity (EXON1_29: bp 362..390)
  - Gate 3B â€” Global Zero-G4 & Kozak Ribosome-Accessibility Sweep (All 3 Constructs)
  - Gate 3C â€” Stage-0 Carry-Forward Benchmark B (`pV4.2-Tc-iPA`, 2,370 bp) P1 Breathing & Wobble Screen
  - Gate 3D â€” RisdiON-1 & RisdiON-2 5'ss (-4A AGGA|GUAAGU) Local Accessibility Audit

Exports CSV scorecards to `/content/drive/MyDrive/V42/Audit3/`.
"""

import os
import re
from typing import Dict, List, Tuple
import numpy as np
import pandas as pd

V42_DIR = "/content/drive/MyDrive/V42"
AUDIT3_DIR = os.path.join(V42_DIR, "Audit3")


def load_fasta_seq(fp: str) -> str:
    with open(fp, encoding="utf-8") as f:
        return "".join(l.strip() for l in f if l.strip() and not l.startswith(">")).upper()


def dna_to_rna(s: str) -> str:
    return s.upper().replace("T", "U")


def run_pf_analysis(rna_seq: str, gquad: bool = False) -> Tuple[str, float, float, np.ndarray]:
    import RNA
    md = RNA.md()
    md.temperature = 37.0
    md.gquad = 1 if gquad else 0
    fc = RNA.fold_compound(rna_seq, md)
    mfe_ss, mfe_dg = fc.mfe()
    fc.exp_params_rescale(mfe_dg)
    _, ens_dg = fc.pf()
    bpp_raw = fc.bpp()  # 1-indexed upper-triangular matrix (size N+1 x N+1)
    n = len(rna_seq)
    bpp = np.zeros((n, n), dtype=float)
    for i in range(1, n + 1):
        row = bpp_raw[i]
        for j in range(i + 1, n + 1):
            p = float(row[j])
            if p > 0.0:
                bpp[i - 1, j - 1] = p
                bpp[j - 1, i - 1] = p
    return mfe_ss, float(mfe_dg), float(ens_dg), bpp


def audit_u1hpii_o2(rna_ctx: str, label: str, hp_start_0based: int = 7) -> dict:
    """
    Evaluates the 22-nt U1hpII-O2 hairpin (positions hp_start..hp_start+21):
      - 6-bp stem pairs: (0,21), (1,20), (2,19), (3,18), (4,17), (5,16)
      - 10-nt loop     : 6..15 (AUUGCGUUCC)
    """
    mfe_ss, mfe_dg, ens_dg, bpp = run_pf_analysis(rna_ctx)
    hp_seq = rna_ctx[hp_start_0based : hp_start_0based + 22]
    assert hp_seq == "CUGAUCAUUGCGUUCCGAUCAG", f"Unexpected U1hpII-O2 sequence: {hp_seq}"
    hp_ss = mfe_ss[hp_start_0based : hp_start_0based + 22]

    stem_probs = [bpp[hp_start_0based + k, hp_start_0based + 21 - k] for k in range(6)]
    loop_unpaired = [1.0 - bpp[hp_start_0based + k].sum() for k in range(6, 16)]

    hp_idx = set(range(hp_start_0based, hp_start_0based + 22))
    out_idx = [i for i in range(len(rna_ctx)) if i not in hp_idx]
    cross_probs = [bpp[h, out_idx].sum() for h in sorted(hp_idx)]

    mean_stem_ppair = float(np.mean(stem_probs))
    min_stem_ppair  = float(np.min(stem_probs))
    mean_loop_unp   = float(np.mean(loop_unpaired))
    max_pcross      = float(np.max(cross_probs))
    mean_pcross     = float(np.mean(cross_probs))

    gate_pass = (mean_stem_ppair >= 0.90) and (max_pcross < 0.03)
    return {
        "gate": "3A_U1hpII_O2",
        "context": label,
        "window_nt": len(rna_ctx),
        "mfe_hairpin_ss": hp_ss,
        "window_mfe_dg": round(mfe_dg, 2),
        "stem_mean_Ppair": round(mean_stem_ppair, 4),
        "stem_min_Ppair": round(min_stem_ppair, 4),
        "loop_mean_Punp": round(mean_loop_unp, 4),
        "hairpin_max_Pcross": round(max_pcross, 4),
        "hairpin_mean_Pcross": round(mean_pcross, 4),
        "gate_pass": gate_pass,
    }


def audit_tc_ipa_p1_breathing(tc_fa: str) -> Tuple[dict, pd.DataFrame]:
    """
    Stage-0 Carry-Forward Gate 3C: measures apo-state AAUAAA unpaired probability (P_unpaired)
    inside pV4.2-Tc-iPA's 11-bp P1-clamped cb32 stem (isolated 67 nt & full 174-nt intron),
    plus screens 1-nt & 2-nt wobbles in p1_5 (TTTATT) for optimal apo CPSF accessibility.
    """
    tc_intron_174 = dna_to_rna(tc_fa[390:564])  # bp 391..564
    cb32_67 = tc_intron_174[21:88]              # P1_5 (11) + body (45) + P1_3 (11)
    assert cb32_67.startswith("UUUAUUGCCUA") and cb32_67.endswith("UAGGCAAUAAA")

    mfe67, dg67, ens67, bpp67 = run_pf_analysis(cb32_67)
    aauaaa_unp_67 = [1.0 - bpp67[i].sum() for i in range(61, 67)]

    mfe174, dg174, ens174, bpp174 = run_pf_analysis(tc_intron_174)
    aauaaa_unp_174 = [1.0 - bpp174[i].sum() for i in range(21 + 61, 21 + 67)]

    wobble_candidates = [
        ("v1.4_WT_11bp_P1",     "UUUAUUGCCUA"),
        ("wobble_1nt_pos1_C",   "CUUAUUGCCUA"),
        ("wobble_1nt_pos2_C",   "UCUAUUGCCUA"),
        ("wobble_1nt_pos3_C",   "UUCAUUGCCUA"),
        ("wobble_1nt_pos4_G",   "UUUGUUGCCUA"),
        ("wobble_1nt_pos5_C",   "UUUACUGCCUA"),
        ("wobble_2nt_pos1_3_C", "CUCAUUGCCUA"),
        ("wobble_2nt_pos2_4_C", "UCUCUUGCCUA"),
        ("wobble_2nt_pos2_5_C", "UCUACUGCCUA"),
        ("wobble_2nt_pos1_5_C", "CUUACUGCCUA"),
        ("wobble_3nt_outer_C",  "CCCAUUGCCUA"),
    ]
    wrows = []
    for wname, p1_5_rna in wobble_candidates:
        seq67 = p1_5_rna + cb32_67[11:]
        seq174 = tc_intron_174[:21] + seq67 + tc_intron_174[88:]
        m67, d67, e67, b67 = run_pf_analysis(seq67)
        m174, d174, e174, b174 = run_pf_analysis(seq174)
        u67 = [1.0 - b67[i].sum() for i in range(61, 67)]
        u174 = [1.0 - b174[i].sum() for i in range(82, 88)]
        inner_p1_pair = float(np.mean([b67[6 + k, 60 - k] for k in range(5)]))
        wrows.append({
            "variant": wname,
            "p1_5_dna": p1_5_rna.replace("U", "T"),
            "iso67_mfe_dg": round(d67, 2),
            "iso67_aauaaa_mean_Punp": round(float(np.mean(u67)), 4),
            "iso67_aauaaa_min_Punp": round(float(np.min(u67)), 4),
            "iso67_inner_cb32_Ppair": round(inner_p1_pair, 4),
            "intron174_aauaaa_mean_Punp": round(float(np.mean(u174)), 4),
            "iso67_p1_mfe_ss": m67[:11] + "..." + m67[-11:],
        })
    wdf = pd.DataFrame(wrows)

    rec = {
        "gate": "3C_Tc_iPA_cb32_P1_Breathing",
        "context": "pV4.2-Tc-iPA_v1.4_intron174",
        "window_nt": 174,
        "mfe_hairpin_ss": mfe67[:11] + "..." + mfe67[-11:],
        "window_mfe_dg": round(dg67, 2),
        "stem_mean_Ppair": round(float(np.mean([bpp67[k, 66 - k] for k in range(11)])), 4),
        "stem_min_Ppair": round(float(np.min([bpp67[k, 66 - k] for k in range(11)])), 4),
        "loop_mean_Punp": round(float(np.mean(aauaaa_unp_174)), 4),
        "hairpin_max_Pcross": round(float(np.mean(aauaaa_unp_67)), 4),
        "hairpin_mean_Pcross": np.nan,
        "gate_pass": bool(np.mean(aauaaa_unp_174) >= 0.05),
    }
    return rec, wdf


def run_full_audit3(v42_dir: str = V42_DIR, out_dir: str = AUDIT3_DIR) -> Tuple[pd.DataFrame, pd.DataFrame]:
    os.makedirs(out_dir, exist_ok=True)
    fa_t = load_fasta_seq(os.path.join(v42_dir, "pV4.2-Tandem.fasta"))
    fa_s = load_fasta_seq(os.path.join(v42_dir, "pV4.2-SingleRisdiON1.fasta"))
    fa_c = load_fasta_seq(os.path.join(v42_dir, "pV4.2-Tc-iPA.fasta"))
    assert len(fa_t) == 3136 and len(fa_s) == 2854 and len(fa_c) == 2370

    rows = []

    # --- GATE 3A: U1hpII-O2 Hairpin Folding (Pre-mRNA & Mature Dual-ON mRNA) ---
    pre_5p_tandem = dna_to_rna(fa_t[361 : 361 + 120])
    rows.append(audit_u1hpii_o2(pre_5p_tandem, "Tandem_preMRNA_120nt (Exon1+In1A)"))

    mat_5p_on = dna_to_rna(fa_t[361:390] + fa_t[528:585] + fa_t[741 : 741 + 64])
    rows.append(audit_u1hpii_o2(mat_5p_on, "Tandem_DualON_mRNA_150nt (Ex1+R1+Ex2A)"))

    pre_5p_tcipa = dna_to_rna(fa_c[361 : 361 + 120])
    rows.append(audit_u1hpii_o2(pre_5p_tcipa, "Tc_iPA_preMRNA_120nt (Ex1+TcIntron)"))

    # --- GATE 3B: Global Zero-G4 & Kozak Ribosome Accessibility ---
    g4_re = re.compile(r"(G{3,}.{1,7}){3}G{3,}")
    for cid, seq, tss, pa in [
        ("pV4.2-Tandem", fa_t, 362, 2991),
        ("pV4.2-SingleRisdiON1", fa_s, 362, 2709),
        ("pV4.2-Tc-iPA", fa_c, 362, 2225),
    ]:
        tx_dna = seq[tss - 1 : pa]
        regex_g4 = len(g4_re.findall(tx_dna))
        tx_rna = dna_to_rna(tx_dna)
        vienna_g4_windows = 0
        for st in range(0, len(tx_rna), 60):
            win = tx_rna[st : st + 120]
            if len(win) < 30:
                continue
            ss_g4, _, _, _ = run_pf_analysis(win, gquad=True)
            if "+" in ss_g4:
                vienna_g4_windows += 1
        rows.append({
            "gate": "3B_Zero_G4_Sweep",
            "context": f"{cid}_transcribed ({len(tx_dna)} nt)",
            "window_nt": len(tx_dna),
            "mfe_hairpin_ss": f"regex_G4={regex_g4} | vienna_G4_win={vienna_g4_windows}",
            "window_mfe_dg": np.nan,
            "stem_mean_Ppair": np.nan,
            "stem_min_Ppair": np.nan,
            "loop_mean_Punp": np.nan,
            "hairpin_max_Pcross": np.nan,
            "hairpin_mean_Pcross": np.nan,
            "gate_pass": (regex_g4 == 0 and vienna_g4_windows == 0),
        })

    kozak_win = mat_5p_on[48:108]
    k_ss, k_dg, _, k_bpp = run_pf_analysis(kozak_win)
    aug_unp = float(np.mean([1.0 - k_bpp[i].sum() for i in range(29, 32)]))
    rows.append({
        "gate": "3B_Kozak_Scanning",
        "context": "DualON_Kozak_60nt (ACCACC-AUG)",
        "window_nt": len(kozak_win),
        "mfe_hairpin_ss": k_ss[23:38],
        "window_mfe_dg": round(k_dg, 2),
        "stem_mean_Ppair": np.nan,
        "stem_min_Ppair": np.nan,
        "loop_mean_Punp": round(aug_unp, 4),
        "hairpin_max_Pcross": np.nan,
        "hairpin_mean_Pcross": np.nan,
        "gate_pass": (k_dg > -15.0),
    })

    # --- GATE 3C: Tc-iPA cb32 P1 Breathing & Wobble Screen ---
    tc_rec, wobble_df = audit_tc_ipa_p1_breathing(fa_c)
    rows.append(tc_rec)

    # --- GATE 3D: RisdiON-1 & RisdiON-2 5'ss (-4A AGGA|GUAAGU) Accessibility ---
    # donor_1based is the -1A exonic base (585 or 1415); w_start = donor_1based - 45 (1-based)
    # -> 0-based index of -1A is 45, so -4A..+6U (`AGGAGUAAGU`) sits at exact 0-based slice [42:52]!
    for rname, donor_1based in [("RisdiON1_5ss_bp585", 585), ("RisdiON2_5ss_bp1415", 1415)]:
        w_start = donor_1based - 45
        w_rna = dna_to_rna(fa_t[w_start - 1 : w_start - 1 + 90])
        ss_r, dg_r, _, bpp_r = run_pf_analysis(w_rna)
        assert w_rna[42:52] == "AGGAGUAAGU", f"Window alignment error on {rname}: {w_rna[42:52]}"
        donor_unp = float(np.mean([1.0 - bpp_r[i].sum() for i in range(42, 52)]))
        bulge_a_unp = float(1.0 - bpp_r[45].sum())
        rows.append({
            "gate": "3D_RisdiON_5ss_Access",
            "context": f"{rname}_90nt (AGGA|GUAAGU)",
            "window_nt": 90,
            "mfe_hairpin_ss": ss_r[42:52],
            "window_mfe_dg": round(dg_r, 2),
            "stem_mean_Ppair": np.nan,
            "stem_min_Ppair": np.nan,
            "loop_mean_Punp": round(donor_unp, 4),
            "hairpin_max_Pcross": round(bulge_a_unp, 4),
            "hairpin_mean_Pcross": np.nan,
            "gate_pass": (dg_r > -25.0),
        })

    summary_df = pd.DataFrame(rows)
    out_sum = os.path.join(out_dir, "HSV2_V42_Audit3_Thermodynamic_Scorecard.csv")
    out_wob = os.path.join(out_dir, "HSV2_V42_Audit3_Tc_iPA_P1_Wobble_Screen.csv")
    summary_df.to_csv(out_sum, index=False)
    wobble_df.to_csv(out_wob, index=False)

    print(f"[WROTE] {out_sum}\n[WROTE] {out_wob}")
    print("\n=== AUDIT 3 VIENNARNA 2.6 THERMODYNAMIC SCORECARD ===")
    print(summary_df.to_string(index=False))
    print("\n=== BENCHMARK B (pV4.2-Tc-iPA) cb32 P1 APO-BREATHING WOBBLE SCREEN ===")
    print(wobble_df.to_string(index=False))
    return summary_df, wobble_df


if __name__ == "__main__":
    run_full_audit3()
