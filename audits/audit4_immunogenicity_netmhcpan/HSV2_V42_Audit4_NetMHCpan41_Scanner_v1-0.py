#!/usr/bin/env python3
"""
HSV-2 V4.2-Freeze — Audit 4 NetMHCpan 4.1 (EL + BA) HLA-I Immunogenicity Scanner (v1.0)
=======================================================================================
Completes Gate 4 of the Mandatory Day-0 Bioinformatics Guardrail directly against the
frozen v1.4 FASTA (`pV4.2-Tandem.fasta`, 3,136 bp; shared 452-aa Dual-ON ORF):

  1. FASTA-Parity Extraction (Zero Hallucination):
     Directly splices & translates `pV4.2-Tandem.fasta` for BOTH:
       - Dual-ON (+R1/+R2) 452-aa fusion protein (SHA-256 parity locked)
       - +R1/-R2 OFF-state truncated isoform up to Exon 2B nt 15..17 TAA PTC
     Extracts all five V4.2-Freeze Spec windows (8..11-mers):
       (W1) 3-aa Leader - c-Myc-NLS - GS - Domain 1 (1..24, 24 aa)
       (W2) Domain 1 - 26-aa RisdiON-2 IDT - Domain 2 (155..200, 46 aa)
       (W3) +R1/-R2 OFF-state -1-frame junction peptide up to Exon 2B nt 15..17 PTC
       (W4) Domain 2 - GSGGS - SNRPA (2..23) [Y13F] (338..374, 37 aa)
       (W5) SNRPA (82..101) [D92N] (433..452, 20 aa)
     Plus WT human SNRPA comparator windows (W4_WT_SNRPA_Y13, W5_WT_SNRPA_D92) to
     distinguish de novo neo-epitopes from unmodified endogenous human self-peptides.

  2. Live NetMHCpan 4.1 EL + BA Execution via Official IEDB Analysis Resource API:
     Queries `https://tools-cluster-interface.iedb.org/tools_api/mhci/` with BOTH:
       - `method = "netmhcpan_el"` (%Rank_EL, EL score)
       - `method = "netmhcpan_ba"` (IC50 nM, %Rank_BA)
     Across:
       - All 12 canonical HLA-A/B supertypes (Sidney et al. 2008 / DTU reference panel):
         HLA-A*01:01, A*02:01, A*03:01, A*24:02, A*26:01,
         HLA-B*07:02, B*08:01, B*15:01, B*27:05, B*39:01, B*40:01, B*58:01
       - Plus 4 high-frequency HLA-C representatives:
         HLA-C*04:01, C*06:02, C*07:01, C*07:02

  3. Epitope Provenance Classification & Gate 4 Adjudication:
     Every 8..11-mer is tagged as one of:
       - `ENGINEERED_JUNCTION_OR_MUTATION` (spans an engineered seam, IDT/GSGGS linker,
         OFF-state frameshift, or SNRPA Y13F/D92N point mutation -> Primary Gate 4 target)
       - `WT_HUMAN_SELF_EXACT` (100% exact substring of native human SNRPA or c-Myc)
       - `ICREI_PROXY_FLANK_ONLY` (100% inside unmodified Day-0 PDB:1G9Y I-CreI proxy)
     Hard Gate 4 Criterion: 0 Strong Binders (`%Rank_EL < 0.5%` OR `IC50 < 50 nM`) among
     `ENGINEERED_JUNCTION_OR_MUTATION` peptides across all 12 canonical HLA-A/B supertypes
     (with HLA-C and Weak Binders `%Rank_EL < 2.0%` / `IC50 < 500 nM` logged transparently).

  4. Exports to `/content/drive/MyDrive/V42/Audit4/`:
       - `HSV2_V42_Audit4_Junction_Peptides.fasta` (also ready for direct DTU web upload)
       - `HSV2_V42_Audit4_NetMHCpan41_Full_Results.csv`
       - `HSV2_V42_Audit4_Gate_Summary.csv`
       - `HSV2_V42_Audit4_Strong_and_Weak_Binders.csv`
"""

import hashlib
import io
import json
import os
import time
from typing import Dict, List, Tuple
import numpy as np
import pandas as pd
import requests

V42_DIR = "/content/drive/MyDrive/V42"
AUDIT4_DIR = os.path.join(V42_DIR, "Audit4")
IEDB_MHCI_URL = "https://tools-cluster-interface.iedb.org/tools_api/mhci/"

EXPECTED_452_SHA256 = "8c7ddb646b5c169529293edad13f5634f7ab0c7434db3ffeaf524ddb7448887e"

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

# Canonical 12 HLA-A/B supertypes (Sidney et al. 2008 / DTU NetMHCpan-4.1 reference panel)
CANONICAL_12_SUPERTYPES = [
    ("HLA-A*01:01", "A1"),
    ("HLA-A*02:01", "A2"),
    ("HLA-A*03:01", "A3"),
    ("HLA-A*24:02", "A24"),
    ("HLA-A*26:01", "A26"),
    ("HLA-B*07:02", "B7"),
    ("HLA-B*08:01", "B8"),
    ("HLA-B*27:05", "B27"),
    ("HLA-B*39:01", "B39"),
    ("HLA-B*40:01", "B44"),
    ("HLA-B*58:01", "B58"),
    ("HLA-B*15:01", "B62"),
]

# Extended major global HLA-C alleles
EXTENDED_HLA_C = [
    ("HLA-C*04:01", "C4"),
    ("HLA-C*06:02", "C6"),
    ("HLA-C*07:01", "C7a"),
    ("HLA-C*07:02", "C7b"),
]

# WT Human self-protein reference sequences (UniProt P09012 SNRPA 1-101, P01106 c-Myc NLS)
WT_HUMAN_SNRPA_1_101 = (
    "MAVPETRPNHTIYINNLNEKIKKDELKKSLYAIFSQFGQILDILVSRSLKMRGQAFVIFKEVSSATNALRSMQGFPFYDKP"
    "MRIQYAKTDSDIIAKMKGTF"
)
WT_HUMAN_CMYC_NLS_CTX = "AAPAAKRVKLD"  # native human c-Myc (P01106) 320-328 PAAKRVKLD


def translate_until_stop(dna: str) -> str:
    aa = []
    for i in range(0, len(dna) - 2, 3):
        c = CODON_TABLE[dna[i : i + 3]]
        if c == "*":
            break
        aa.append(c)
    return "".join(aa)


def extract_v14_audit4_windows(v42_dir: str = V42_DIR) -> Tuple[Dict[str, dict], str, str]:
    """
    Splices & translates frozen v1.4 `pV4.2-Tandem.fasta` and extracts the exact
    5 Audit 4 Spec junction windows + WT human SNRPA comparators.
    """
    fp = os.path.join(v42_dir, "pV4.2-Tandem.fasta")
    with open(fp, encoding="utf-8") as f:
        seq = "".join(l.strip() for l in f if l.strip() and not l.startswith(">")).upper()
    assert len(seq) == 3136, f"Expected frozen v1.4 pV4.2-Tandem (3,136 bp), got {len(seq)} bp!"

    ex1  = seq[361:390]
    r1   = seq[528:585]
    ex2a = seq[741:1234]
    r2   = seq[1362:1415]
    ex2b = seq[1569:2373]

    # 1. Dual-ON (+R1/+R2) 452-aa protein
    orf_on = r1[-9:] + ex2a + r2 + ex2b
    assert len(orf_on) == 1359 and orf_on.startswith("ATG") and orf_on.endswith("TGA")
    full_452 = translate_until_stop(orf_on)
    assert len(full_452) == 452
    sha = hashlib.sha256(full_452.encode("utf-8")).hexdigest()
    assert sha == EXPECTED_452_SHA256, f"452-aa SHA-256 mismatch: {sha}"

    # 2. +R1/-R2 OFF-state frameshifted isoform up to Exon 2B nt 15..17 TAA PTC
    mrna_r1_only = ex1 + r1 + ex2a + ex2b
    atg_r1 = mrna_r1_only.find("ATG")
    stub_r1_only = translate_until_stop(mrna_r1_only[atg_r1:])
    # Dom1 ends at residue 164 (1-based) in full_452, followed by GSA (165..167) -> total 167 aa shared,
    # then novel -1-frame residues starting at index 167 (1-based 168) up to PTC!
    assert stub_r1_only[:167] == full_452[:167], "Unexpected +R1/-R2 prefix mismatch!"
    novel_oof_tail = stub_r1_only[167:]
    assert len(novel_oof_tail) >= 3, f"Expected novel -1-frame tail, got '{novel_oof_tail}'"

    dom1_seq = full_452[14:164]  # 150 aa
    dom2_seq = full_452[190:347] # 157 aa

    # Exact 5 Spec Windows + 2 WT Human SNRPA Comparator Windows
    # Note: 0-based `engineered_positions` inside each window marks residues belonging to
    # engineered junctions/linkers/mutations so every 8..11-mer can be classified unambiguously.
    w1_seq = full_452[0:24]       # MAG(0..2) + PAAKRVKLD(3..11) + GS(12..13) + Dom1[1..10](14..23)
    w2_seq = full_452[154:200]    # Dom1[-10:](0..9) + IDT26(10..35) + Dom2[:10](36..45)
    w3_seq = stub_r1_only[154:]   # Dom1[-10:](0..9) + GSA(10..12) + novel_oof_tail(13..)
    w4_seq = full_452[337:374]    # Dom2[-10:](0..9) + GSGGS(10..14) + SNRPA[2..23](15..36; Y13F at idx 26!)
    w5_seq = full_452[432:452]    # SNRPA[82..101](0..19; D92N at idx 10!)

    # Verify Y13F and D92N exact indices
    assert w4_seq[26] == "F" and w4_seq[24:31] == "TIFINNL"
    assert w5_seq[10] == "N" and w5_seq[7:15] == "TDSNIIAK"

    windows = {
        "W1_Leader_NLS_GS_Dom1": {
            "seq": w1_seq,
            "role": "SPEC_WINDOW",
            "desc": "3-aa Leader (MAG) - c-Myc-NLS (PAAKRVKLD) - GS - Dom1 (1..10)",
            "seam_spans": [(0, 3), (12, 14)],  # MAG leader + GS linker (any peptide crossing seam or touching MAG/GS)
            "proxy_only_span": (14, 24),
        },
        "W2_Dom1_IDT26_Dom2": {
            "seq": w2_seq,
            "role": "SPEC_WINDOW",
            "desc": "Dom1 (last 10) - 26-aa RisdiON-2 IDT - Dom2 (first 10)",
            "seam_spans": [(10, 36)],  # 26-aa IDT linker + both flanks
            "proxy_only_span": None,
        },
        "W3_OFF_R1only_PTC_Stub": {
            "seq": w3_seq,
            "role": "SPEC_WINDOW",
            "desc": f"+R1/-R2 OFF-state -1-frame stub up to Exon 2B nt 15..17 PTC (novel tail='{novel_oof_tail}', total {len(stub_r1_only)} aa)",
            "seam_spans": [(10, len(w3_seq))],  # GSA + novel -1-frame tail
            "proxy_only_span": (0, 10),
        },
        "W4_Dom2_GSGGS_SNRPA_Y13F": {
            "seq": w4_seq,
            "role": "SPEC_WINDOW",
            "desc": "Dom2 (last 10) - GSGGS - SNRPA (2..23) [Y13F at idx 26]",
            "seam_spans": [(10, 15), (26, 27)],  # GSGGS linker OR Y13F mutation
            "proxy_only_span": (0, 10),
        },
        "W5_SNRPA_82_101_D92N": {
            "seq": w5_seq,
            "role": "SPEC_WINDOW",
            "desc": "SNRPA (82..101) [D92N at idx 10]",
            "seam_spans": [(10, 11)],  # D92N mutation
            "proxy_only_span": None,
        },
        "CTRL_WT_SNRPA_2_23_Y13": {
            "seq": WT_HUMAN_SNRPA_1_101[1:23],
            "role": "WT_HUMAN_SELF_COMPARATOR",
            "desc": "Native WT Human SNRPA (2..23) [WT Y13] comparator for W4",
            "seam_spans": [],
            "proxy_only_span": None,
        },
        "CTRL_WT_SNRPA_82_101_D92": {
            "seq": WT_HUMAN_SNRPA_1_101[81:101],
            "role": "WT_HUMAN_SELF_COMPARATOR",
            "desc": "Native WT Human SNRPA (82..101) [WT D92] comparator for W5",
            "seam_spans": [],
            "proxy_only_span": None,
        },
    }

    print(f"[PARITY LOCKED] pV4.2-Tandem.fasta (3,136 bp) -> 452-aa SHA-256 verified | +R1/-R2 stub={len(stub_r1_only)} aa (novel -1 tail='{novel_oof_tail}')")
    for k, v in windows.items():
        print(f"  {k:26s} ({len(v['seq']):2d} aa): {v['seq']}")
    return windows, dom1_seq, dom2_seq


def classify_peptide(
    win_name: str,
    win_meta: dict,
    pep: str,
    start_0based: int,
    dom1_seq: str,
    dom2_seq: str,
) -> str:
    """Classifies each 8..11-mer as ENGINEERED_JUNCTION_OR_MUTATION, WT_HUMAN_SELF_EXACT, or ICREI_PROXY_FLANK_ONLY."""
    if win_meta["role"] == "WT_HUMAN_SELF_COMPARATOR":
        return "WT_HUMAN_SELF_COMPARATOR"
    # Exact match to endogenous human self-protein (SNRPA WT or c-Myc NLS)?
    if pep in WT_HUMAN_SNRPA_1_101 or pep in WT_HUMAN_CMYC_NLS_CTX:
        return "WT_HUMAN_SELF_EXACT"
    end_0based = start_0based + len(pep)
    # Does it overlap any engineered seam, linker, frameshift, or point mutation?
    for s_lo, s_hi in win_meta["seam_spans"]:
        if start_0based < s_hi and end_0based > s_lo:
            return "ENGINEERED_JUNCTION_OR_MUTATION"
    # Otherwise, check if 100% inside unmodified Day-0 I-CreI proxy flank
    if pep in dom1_seq or pep in dom2_seq:
        return "ICREI_PROXY_FLANK_ONLY"
    return "ENGINEERED_JUNCTION_OR_MUTATION"


def query_iedb_mhci(
    fasta_text: str,
    alleles: List[str],
    lengths: List[int],
    method: str,
    retries: int = 4,
) -> pd.DataFrame:
    """
    Calls official IEDB MHC-I Tools API (`netmhcpan_el` or `netmhcpan_ba`, NetMHCpan 4.1)
    looping cleanly over peptide lengths (8..11) to stay fast and avoid timeout truncation.
    """
    dfs = []
    for L in lengths:
        payload = {
            "method": method,
            "sequence_text": fasta_text,
            "allele": ",".join(alleles),
            "length": ",".join([str(L)] * len(alleles)),
        }
        resp_text = None
        for attempt in range(retries):
            try:
                r = requests.post(IEDB_MHCI_URL, data=payload, timeout=180)
                if r.status_code == 200 and "allele" in r.text.splitlines()[0].lower():
                    resp_text = r.text
                    break
                print(f"  [WARN] IEDB {method} L={L} attempt {attempt+1} status={r.status_code}: {r.text[:160]}")
            except Exception as exc:
                print(f"  [WARN] IEDB {method} L={L} attempt {attempt+1} error: {exc}")
            time.sleep(2.5 * (attempt + 1))
        if resp_text is None:
            raise RuntimeError(f"IEDB API call failed for method={method}, length={L} after {retries} retries.")
        sub = pd.read_csv(io.StringIO(resp_text), sep="\t")
        sub.columns = [c.strip().lower().replace(" ", "_") for c in sub.columns]
        dfs.append(sub)
        print(f"  [IEDB OK] {method:12s} | L={L:2d} | {len(alleles):2d} alleles -> {len(sub):5,d} rows")
        time.sleep(0.4)
    return pd.concat(dfs, ignore_index=True)


def run_full_audit4(
    v42_dir: str = V42_DIR,
    out_dir: str = AUDIT4_DIR,
    include_hla_c: bool = True,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    os.makedirs(out_dir, exist_ok=True)
    windows, dom1_seq, dom2_seq = extract_v14_audit4_windows(v42_dir)

    # 1. Write exact FASTA (also ready for direct DTU NetMHCpan-4.1 web server submission if ever desired)
    win_order = list(windows.keys())
    fasta_lines = []
    for wname in win_order:
        fasta_lines.append(f">{wname}")
        fasta_lines.append(windows[wname]["seq"])
    fasta_text = "\n".join(fasta_lines) + "\n"
    fasta_fp = os.path.join(out_dir, "HSV2_V42_Audit4_Junction_Peptides.fasta")
    with open(fasta_fp, "w", encoding="utf-8") as f:
        f.write(fasta_text)
    print(f"[WROTE] {fasta_fp} ({len(win_order)} sequences)")

    allele_pairs = list(CANONICAL_12_SUPERTYPES) + (list(EXTENDED_HLA_C) if include_hla_c else [])
    alleles = [a for a, _ in allele_pairs]
    supertype_map = {a: st for a, st in allele_pairs}
    panel_map = {a: ("CANONICAL_12_AB" if st in {s for _, s in CANONICAL_12_SUPERTYPES} else "EXTENDED_HLA_C") for a, st in allele_pairs}

    # 2. Query NetMHCpan 4.1 EL & BA via official IEDB API
    print(f"\n[QUERYING IEDB NetMHCpan 4.1 EL & BA] {len(alleles)} alleles x lengths [8, 9, 10, 11]...")
    df_el = query_iedb_mhci(fasta_text, alleles, [8, 9, 10, 11], method="netmhcpan_el")
    df_ba = query_iedb_mhci(fasta_text, alleles, [8, 9, 10, 11], method="netmhcpan_ba")

    # Normalize EL & BA columns and merge on (allele, seq_num, start, end, length, peptide)
    # IEDB columns typically: allele, seq_num, start, end, length, peptide, core, icore, score, percentile_rank (for EL)
    # and allele, seq_num, start, end, length, peptide, core, icore, ic50, percentile_rank (for BA)
    el_rank_col = "percentile_rank" if "percentile_rank" in df_el.columns else "rank"
    el_score_col = "score" if "score" in df_el.columns else df_el.columns[-2]
    ba_ic50_col = "ic50" if "ic50" in df_ba.columns else "score"
    ba_rank_col = "percentile_rank" if "percentile_rank" in df_ba.columns else "rank"

    merge_keys = ["allele", "seq_num", "start", "end", "length", "peptide"]
    df_el_clean = df_el[merge_keys + [el_score_col, el_rank_col]].rename(
        columns={el_score_col: "el_score", el_rank_col: "el_rank_pct"}
    )
    df_ba_clean = df_ba[merge_keys + [ba_ic50_col, ba_rank_col]].rename(
        columns={ba_ic50_col: "ba_ic50_nM", ba_rank_col: "ba_rank_pct"}
    )

    df = pd.merge(df_el_clean, df_ba_clean, on=merge_keys, how="outer")
    df["window"] = df["seq_num"].astype(int).map(lambda idx: win_order[idx - 1])
    df["window_role"] = df["window"].map(lambda w: windows[w]["role"])
    df["supertype"] = df["allele"].map(supertype_map)
    df["allele_panel"] = df["allele"].map(panel_map)

    # Classify each peptide by exact provenance
    df["epitope_class"] = [
        classify_peptide(w, windows[w], pep, int(st) - 1, dom1_seq, dom2_seq)
        for w, pep, st in zip(df["window"], df["peptide"], df["start"])
    ]

    # Numeric coercion & V4.2-Freeze Gate 4 binder flags
    df["el_rank_pct"] = pd.to_numeric(df["el_rank_pct"], errors="coerce")
    df["ba_ic50_nM"]  = pd.to_numeric(df["ba_ic50_nM"], errors="coerce")
    df["ba_rank_pct"] = pd.to_numeric(df["ba_rank_pct"], errors="coerce")

    df["is_strong_el"] = df["el_rank_pct"] < 0.5
    df["is_strong_ba"] = df["ba_ic50_nM"] < 50.0
    df["is_strong_binder"] = df["is_strong_el"] | df["is_strong_ba"]
    df["is_weak_binder"] = (~df["is_strong_binder"]) & ((df["el_rank_pct"] < 2.0) | (df["ba_ic50_nM"] < 500.0))

    # Map WT human comparator scores for W4/W5 peptides if same length/offset (informational)
    df = df.sort_values(["window", "is_strong_binder", "el_rank_pct", "ba_ic50_nM"], ascending=[True, False, True, True])

    full_csv = os.path.join(out_dir, "HSV2_V42_Audit4_NetMHCpan41_Full_Results.csv")
    df.to_csv(full_csv, index=False)

    # 3. Build Gate 4 Summary Table (per window x allele_panel for ENGINEERED_JUNCTION_OR_MUTATION)
    summary_rows = []
    for wname in win_order:
        if windows[wname]["role"] != "SPEC_WINDOW":
            continue
        for panel in (["CANONICAL_12_AB", "EXTENDED_HLA_C"] if include_hla_c else ["CANONICAL_12_AB"]):
            sub_eng = df[
                (df["window"] == wname)
                & (df["allele_panel"] == panel)
                & (df["epitope_class"] == "ENGINEERED_JUNCTION_OR_MUTATION")
            ]
            sub_all = df[(df["window"] == wname) & (df["allele_panel"] == panel)]
            n_sb_el = int(sub_eng["is_strong_el"].sum())
            n_sb_ba = int(sub_eng["is_strong_ba"].sum())
            n_sb_any = int(sub_eng["is_strong_binder"].sum())
            n_wb = int(sub_eng["is_weak_binder"].sum())
            min_el = float(sub_eng["el_rank_pct"].min()) if len(sub_eng) else np.nan
            min_ic50 = float(sub_eng["ba_ic50_nM"].min()) if len(sub_eng) else np.nan
            best_row = sub_eng.sort_values("el_rank_pct").iloc[0] if len(sub_eng) else None
            summary_rows.append({
                "window": wname,
                "allele_panel": panel,
                "engineered_peptides_tested": int(sub_eng["peptide"].nunique()),
                "engineered_pairs_tested": int(len(sub_eng)),
                "strong_EL_lt_0.5": n_sb_el,
                "strong_BA_lt_50nM": n_sb_ba,
                "strong_ANY_count": n_sb_any,
                "weak_binder_count": n_wb,
                "min_EL_rank_pct": round(min_el, 3),
                "min_BA_IC50_nM": round(min_ic50, 1),
                "top_hit_peptide": best_row["peptide"] if best_row is not None else "",
                "top_hit_allele": best_row["allele"] if best_row is not None else "",
                "all_window_SB_incl_proxy_self": int(sub_all["is_strong_binder"].sum()),
                "gate4_pass": (n_sb_any == 0),
            })

    summ_df = pd.DataFrame(summary_rows)
    summ_csv = os.path.join(out_dir, "HSV2_V42_Audit4_Gate_Summary.csv")
    summ_df.to_csv(summ_csv, index=False)

    # 4. Export all Strong & Weak binders for complete forensic review
    binders_df = df[df["is_strong_binder"] | df["is_weak_binder"]].copy()
    binders_csv = os.path.join(out_dir, "HSV2_V42_Audit4_Strong_and_Weak_Binders.csv")
    binders_df.to_csv(binders_csv, index=False)

    print(f"\n[WROTE] {full_csv} ({len(df):,} peptide-allele pairs)")
    print(f"[WROTE] {summ_csv}")
    print(f"[WROTE] {binders_csv} ({len(binders_df):,} strong/weak hits across all classes)")

    print("\n=== AUDIT 4 NETMHCPAN 4.1 (EL + BA) GATE SUMMARY (ENGINEERED JUNCTIONS & MUTATIONS) ===")
    print(summ_df.to_string(index=False))

    sb_eng = df[(df["epitope_class"] == "ENGINEERED_JUNCTION_OR_MUTATION") & (df["is_strong_binder"])]
    if len(sb_eng):
        print(f"\n=== STRONG BINDERS IN ENGINEERED JUNCTIONS/MUTATIONS (n={len(sb_eng)}) ===")
        cols = ["window", "allele_panel", "allele", "supertype", "peptide", "length", "start", "el_rank_pct", "ba_ic50_nM", "ba_rank_pct"]
        print(sb_eng[cols].to_string(index=False))
    else:
        print("\n>>> VERDICT [AUDIT 4 — NETMHCPAN 4.1 EL + BA]: 0 STRONG BINDERS ACROSS ALL 5 ENGINEERED WINDOWS & 16 HLA-A/B/C ALLELES — AUDIT4_PASS! <<<")

    return df, summ_df, binders_df


if __name__ == "__main__":
    run_full_audit4()
