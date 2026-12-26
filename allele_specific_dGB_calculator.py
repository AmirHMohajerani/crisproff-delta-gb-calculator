#!/usr/bin/env python3
"""
Allele-specific dG_B calculator for CRISPRoff / Cas9 guide design.

Computes the gRNA:DNA binding free energy dG_B exactly as defined by Alkan et al.
(2018, Genome Biol 19:177) by calling the UNMODIFIED official CRISPRoff code
(https://github.com/RTH-tools/crisproff) with its official parameter file. No part of
the energy model is re-implemented here, so it is valid for ANY guide:target pair the
official code accepts (including adjacent mismatches and mismatches at the guide ends,
which the Excel workbook flags as out of scope).

    dG_B = delta_PAM * (dG_H - dG_U - dG_O)        CRISPRoff score = -dG_B

PURPOSE
-------
Allele-specific design: compare the SAME guide against a mutant and a wild-type target
(e.g. the ARROW deliberate-mismatch strategy, Bae et al. 2025). Neither the CRISPRoff
webserver (genome-wide off-target scoring) nor CRISPRon (single-target efficiency) makes
this comparison. Using the energy model for it is an extrapolation and is not itself
experimentally validated.

INTERPRETATION
--------------
The official CRISPRoff off-target severity bins (rth.dk/resources/crispr/crisproff/about)
act on the CRISPRoff score = -dG_B of a guide:site pair:
    CRITICAL  dG_B < -6.92        MAJOR     -6.92 <= dG_B < -2.26
    MODERATE  -2.26 <= dG_B < 0.22        MINOR     dG_B >= 0.22
(The page states the MAJOR/MODERATE boundary as ~2.26 once and ~2.6 once; 2.26 is used.
Verify at source.) They were calibrated on nuclease off-target data, so applying them to
dCas9/CRISPRoff outcomes and to allele discrimination is an extrapolation.
Allele-specific criterion used here: mutant site CRITICAL and wild-type site not
MAJOR/CRITICAL; guides are then compared on their margins.

VALIDATION
----------
 * Perfect-match guides R-01 and R-30 reproduce Corsi et al. 2022 (Nat Commun 13:3006,
   Suppl. Table 7) dG_H / dG_O / dG_B exactly at published precision.
 * The companion Excel workbook's formulas agree with this code on 230 of 230 test pairs.

REQUIREMENTS
------------
    git clone https://github.com/RTH-tools/crisproff.git
    pip install ViennaRNA biopython
Set CRISPROFF_REPO_PATH (environment variable or the line below) to your clone.
"""
import importlib.util
import math
import os
import sys

# Path to your clone of RTH-tools/crisproff. Either set the environment variable
# CRISPROFF_REPO_PATH, or edit the fallback below (default: a "crisproff" folder next to this script).
CRISPROFF_REPO_PATH = os.environ.get(
    "CRISPROFF_REPO_PATH",
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "crisproff"))
KT_37C = 0.616                           # kcal/mol (R*T at 310.15 K)
T_CRITICAL, T_MAJOR, T_MODERATE = -6.92, -2.26, 0.22   # dG_B bin boundaries

_PIPELINE = None


def _pipeline(repo_path):
    """Import the official pipeline module once (without running its CLI)."""
    global _PIPELINE
    if _PIPELINE is None:
        spec = importlib.util.spec_from_file_location(
            "crisproff_pipeline", f"{repo_path}/CRISPRspec_CRISPRoff_pipeline.py")
        mod = importlib.util.module_from_spec(spec)
        sys.argv = ["_"]
        spec.loader.exec_module(mod)
        mod.read_energy_parameters(f"{repo_path}/energy_dics.pkl")
        import RNA  # ViennaRNA: replaces the pipeline's RNAfold shell call
        mod.get_rnafold_eng = lambda seq, rid=None: RNA.fold(seq.replace("T", "U"))[1]
        _PIPELINE = mod
    return _PIPELINE


def classify(dG_B):
    """Official CRISPRoff off-target severity bin for a guide:site dG_B."""
    if dG_B < T_CRITICAL:
        return "CRITICAL"
    if dG_B < T_MAJOR:
        return "MAJOR"
    if dG_B < T_MODERATE:
        return "MODERATE"
    return "MINOR"


def score_guide(guide20, target20, pam="TGG", repo_path=CRISPROFF_REPO_PATH):
    """
    dG_H, dG_O, dG_U, dG_B (kcal/mol) for one guide against one target.
    guide20 / target20: 20-nt, DNA alphabet, target = non-template strand (identical to
    the guide where they match). pam: 3 nt after the target (any NGG gives delta_PAM = 1.0).
    """
    cr = _pipeline(repo_path)
    g, t = guide20 + pam, target20 + pam
    raw = cr.calcRNADNAenergy(g, t, False)
    dG_H = sum(s * w for s, w in zip(raw, cr.POS_WGH))
    dG_O = sum(cr.calcDNAopeningScore(t))
    dG_U = cr.get_rnafold_eng(guide20)
    delta_pam = cr.pam_ratios.get(pam, cr.pam_ratios["OTHERS"])
    return dG_H, dG_O, dG_U, delta_pam * (dG_H - dG_U - dG_O)


def compare_alleles(guide20, mutant20, wt20, pam="TGG", repo_path=CRISPROFF_REPO_PATH):
    """
    Score one guide against both alleles and summarise.

    ddG_B = dG_B(WT) - dG_B(mutant)  (positive = mutant favoured).
    ratio = exp(ddG_B / kT) is a DIRECTIONAL indicator only: it assumes two-state
    equilibrium and treats dG_B as a physical free energy, whereas dG_B is an empirically
    corrected composite score and Cas9 engagement is kinetically staged. Values far above
    ~1,000 should be read as 'strongly favours the mutant', not as a literal fold-difference.
    """
    m = score_guide(guide20, mutant20, pam, repo_path)
    w = score_guide(guide20, wt20, pam, repo_path)
    ddG = w[3] - m[3]
    return {
        "mutant": dict(dG_H=m[0], dG_O=m[1], dG_U=m[2], dG_B=m[3], cls=classify(m[3]),
                       margin_below_critical=T_CRITICAL - m[3]),
        "WT": dict(dG_H=w[0], dG_O=w[1], dG_U=w[2], dG_B=w[3], cls=classify(w[3]),
                   margin_above_major=w[3] - T_MAJOR),
        "ddG_B": ddG,
        "ratio_mutant_to_WT": math.exp(ddG / KT_37C),
        "criterion_met": classify(m[3]) == "CRITICAL" and classify(w[3]) in ("MODERATE", "MINOR"),
    }


if __name__ == "__main__":
    # ---- synthetic demo (not a real locus): replace with your own sequences ----
    # Each guide carries one deliberate mismatch relative to the MUTANT target; the WT target
    # differs from the mutant at the SNP (position 5). Targets are the non-template strand.
    MUTANT = "TTGACATCGTATGCAAGCTA"
    WT     = "TTGAAATCGTATGCAAGCTA"
    GUIDES = {"A (mismatch at 13)": "TTGACATCGTATTCAAGCTA",
              "B (mismatch at 17)": "TTGACATCGTATGCAATCTA"}
    print(f"{'Guide':20}{'dG_B mut':>10}{'class':>10}{'margin':>8}  {'dG_B WT':>9}{'class':>10}"
          f"{'margin':>8}  {'ddG_B':>7}{'ratio':>14}  criterion")
    for n, g in GUIDES.items():
        r = compare_alleles(g, MUTANT, WT)
        print(f"{n:<20}{r['mutant']['dG_B']:10.3f}{r['mutant']['cls']:>10}{r['mutant']['margin_below_critical']:8.3f}  "
              f"{r['WT']['dG_B']:9.3f}{r['WT']['cls']:>10}{r['WT']['margin_above_major']:8.3f}  "
              f"{r['ddG_B']:7.3f}{r['ratio_mutant_to_WT']:14,.0f}  {'MET' if r['criterion_met'] else 'NOT MET'}")
