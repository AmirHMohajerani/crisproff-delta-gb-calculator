# Allele-specific ΔG_B calculator (CRISPRoff energy model)

Tools for comparing the **same** guide RNA against a mutant and a wild-type DNA target using the CRISPRoff
binding free energy ΔG_B (Alkan et al. 2018, *Genome Biol* 19:177):

    ΔG_B = δ_PAM × (ΔG_H − ΔG_U − ΔG_O)        CRISPRoff score = −ΔG_B

| File | What it is |
|---|---|
| `CRISPRoff_AlleleSpecific_Calculator_v5.xlsx` | Spreadsheet calculator (no coding). Start at the **How to Use** sheet. Handles isolated mismatches at positions 2–19. |
| `allele_specific_dGB_calculator.py` | Python version. Calls the **unmodified** official CRISPRoff code, so it also covers adjacent mismatches and mismatches at guide ends, and computes ΔG_U with ViennaRNA. |

## Python setup

```bash
git clone https://github.com/RTH-tools/crisproff.git
pip install ViennaRNA biopython
export CRISPROFF_REPO_PATH=/path/to/crisproff     # Windows PowerShell: $env:CRISPROFF_REPO_PATH="C:\path\to\crisproff"
python allele_specific_dGB_calculator.py
```

```python
from allele_specific_dGB_calculator import compare_alleles
r = compare_alleles(guide20, mutant20, wt20, pam="TGG")
```

## Scope and caveats

- 20-nt guides; the target is the non-template strand (identical to the guide where they match).
- The official CRISPRoff severity bins were calibrated on nuclease off-target data. Applying them to dCas9/CRISPRoff
  outcomes or to allele discrimination is an extrapolation and is not experimentally validated.
- The mutant:WT ratio is a directional indicator only, not a literal fold-change.
- Running the script directly executes a synthetic demo (not a real locus); replace the sequences with your own.

## Licence

- Python script: **GPL-3.0** (it loads the official CRISPRoff code at runtime, which is GPL-3.0; see `LICENSE`).
- Workbook: **CC BY 4.0**. Its parameter tables are derived from the official CRISPRoff parameter file.
- The official CRISPRoff code (https://github.com/RTH-tools/crisproff, GPL-3.0) is **not** redistributed here; clone it yourself as shown above.

## Citation

MohajeraniAraghi A. *Allele-Specific ΔG_B Calculator (CRISPRoff energy model)*, version 5.
https://github.com/AmirHMohajerani/crisproff-delta-gb-calculator (ORCID: 0009-0006-1048-6915)

Please also cite Alkan et al. 2018 (energy model, *Genome Biol* 19:177) and the works listed on the workbook's **References** sheet.
