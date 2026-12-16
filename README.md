# RNA recognizability and interdependence analyses

This directory contains the Python analyses associated with the study **“RNA Conformational Ensembles Organize Molecular Recognition Opportunities”** (Simon Chasles and François Major).

The analyses use secondary-structure ensembles generated with **MC-Flashfold** to quantify (i) **recognizability**, the frequency of local RNA substructures compatible with the initiation of molecular recognition, and (ii) **interdependence**, changes in recognizability following an imposed binding-site constraint or an RNA sequence variant.

**Code archive:** [Zenodo](https://doi.org/10.5281/zenodo.23618172)  
**Development repository:** [Major Lab / RINexus](https://github.com/major-lab/RINexus/tree/main/src/main/python/recognizability)

## 1. Organization and inputs

The study uses dataset-specific Python scripts and RNA-sequence files. Each script specifies the transcript, binding sites, initiation sites, recognition-compatible motifs, and exploration settings for that analysis.

A representative pair of files is:

| File | Role |
| --- | --- |
| `TOP2AemFold.py` | Sets up the TOP2A / HuR / miR-548c analysis and invokes the shared analysis module. |
| `TOP2A-201.txt` | Input RNA sequence for the TOP2A-201 transcript (one sequence line, RNA alphabet). |

The analyzed script imports a shared Python module called `EMfold` from **one directory above the script's location**:

```python
sys.path.append(str(Path(__file__).resolve().parents[1]))
import EMfold as em
```

Accordingly, the complete code distribution must also include this module and the MC-Flashfold installation it invokes. Dataset scripts are not standalone programs.

### Coordinates and recognition criteria

In `TOP2AemFold.py`, all RNA intervals are **zero-based and inclusive** (`(start, end)`). The script checks that the supplied coordinates agree with the input sequence.

| Factor | Site type | Coordinates (0-based, inclusive) | Sequence |
| --- | --- | --- | --- |
| miR-548c-3p | Full site | 4934–4964 | `GCUUUCUUUUGUCUUUAAAACCUGAUUUUUA` |
| miR-548c-3p | Initiation site | 4959–4963 | `UUUUU` |
| HuR, site 1 | Full site | 5070–5096 | `UCACUCUUCCUCCUUUUCUACUUUCAG` |
| HuR, site 1 | Initiation site | 5083–5086 | `UUUU` |
| HuR, site 2 | Full site | 5128–5158 | `UAUCUUAGUUUUAUACAUAAUUUACCAUCAG` |
| HuR, site 2 | Initiation site | 5136–5139 | `UUUU` |

For this example, the initiation-motif lists are constructed by calling `compute_k_consecutive_free_motifs(2, length)` in `EMfold`: the recognition criterion requires at least two consecutive nucleotides free under the module's structural-compatibility definition. The full sites and initiation sites serve different purposes; do not substitute one set of coordinates for the other.

## 2. Software and environment

**Required components identified from the provided example:**

- Python 3, to run the dataset scripts.
- The accompanying `EMfold` Python module, imported by the scripts.
- MC-Flashfold, used for secondary-structure ensemble generation. Verify its installation and how the shared `EMfold` module invokes it.

**Release verification needed:** Exact Python version, third-party packages and versions, MC-Flashfold build/version, supported operating systems, installation instructions, and any external executables or environment variables should be documented **after inspecting `EMfold` and testing a clean installation**. These are not identifiable from the dataset script alone. Do not assume that installing the two example files is sufficient.

## 3. Reproducing the TOP2A analysis

1. Obtain the full source distribution, including `EMfold`, the dataset script and the transcript sequence file, and install/configure MC-Flashfold according to the project environment.
2. Arrange files so `EMfold` is importable from the directory immediately above `TOP2AemFold.py`, as expected by the script. Place `TOP2A-201.txt` in the **working directory** from which the script is executed.
3. Open `TOP2AemFold.py`. Its two analysis blocks are supplied as `if 0:` and are therefore **disabled by default**. To run one of them, temporarily replace the corresponding `if 0:` with `if True:` (or `if 1:`). Enable one block at a time for the initial test.
4. From the directory containing the TOP2A sequence file, execute:

   ```bash
   python TOP2AemFold.py
   ```

5. Check that the input-sequence assertions pass, that MC-Flashfold is called successfully through `EMfold`, and that the analysis produces its diagnostic output.

### Analysis settings visible in the TOP2A script

**Block 1 — reciprocal HuR site 1 / miR-548c analysis:**

- miRNA site index `0`, HuR site index `0`.
- Symmetric flanking-context settings: `[1, 2, 3, 5, 8, 13]`.
- Free-energy exploration-threshold settings: `[2, 3, 4, 5]`.
- Main calls: `compute_results_motif(...)`, `print_histograms_motif(...)` and `analyze_gain(...)`.
- Printed diagnostics include probabilities from the gain-analysis routine for HuR → miRNA and miRNA → HuR changes.

**Block 2 — two HuR sites / miR-548c analysis:**

- miRNA site index `0`, HuR site indices `[0, 1]`.
- Symmetric flanking-context settings: `[3, 5, 8]`.
- Free-energy exploration-threshold settings: `[3, 4]`.
- Main calls: `compute_results_motif_rbps(...)` and `analyze_gain(...)`.

Parameter semantics and the numerical units of the exploration threshold should be confirmed in the MC-Flashfold/`EMfold` documentation before using other settings.

## 4. Expected results and verification against the article

**Expected results are reported in the article and Supplementary Materials rather than duplicated in this README.** To validate a run, compare the output of the relevant dataset script with the results for the same transcript, recognition sites, and parameter settings in:

- **Figure 2A–B:** the TOP2A example, including the direction of HuR/miR-548c interdependence and the distributions of recognizability changes.
- **Supplementary Figure 4:** additional interdependence distributions and analysis settings relevant to TOP2A.
- **Supplementary Table 1:** experiment-specific parameter settings, including exploration thresholds and RNA sequence contexts.
- **Supplementary Table 2:** numerical recognizability results for the analyzed systems.

The script's first enabled analysis block prints diagnostics in this format:

```text
RBP -> miR: p(mean > 0) = ...    p(mean < 0) = ...
miR -> RBP: p(mean > 0) = ...    p(mean < 0) = ...
```

These ellipses indicate output fields, **not reference values**. The second analysis block prints the corresponding HuR → miRNA diagnostics for the two-HuR-site analysis. Additional output depends on the implementation of `EMfold`.

When comparing results, use the same transcript, site definitions, energy thresholds, flanking contexts, and analysis settings as reported in the article. If your results differ, first check software versions and parameter settings. Because the values in the paper are the reference, this README intentionally does not maintain a second numerical result table.

## 5. Interpretation

Recognizability classifies each enumerated secondary structure as compatible or incompatible with a specified local recognition motif. In the reported unweighted analyses, each selected structure contributes equally. The resulting frequency is a property of the **enumerated computational ensemble**, not a direct experimental measurement of the equilibrium population of an RNA conformation.

Binding perturbations are represented computationally by constraining occupied nucleotides to prevent intramolecular interactions; sequence variations are evaluated by recomputing the ensemble of the altered sequence. These procedures characterize potential structural effects on molecular recognition opportunities; they are not a three-dimensional docking simulation or direct measurement of regulatory outcomes.

## 6. Citation and data availability

Please cite the accompanying manuscript and the relevant archived code release:

- Chasles, S. and Major, F. *RNA Conformational Ensembles Organize Molecular Recognition Opportunities*. Manuscript associated with this code.
- [Zenodo code record, DOI: 10.5281/zenodo.23618172](https://doi.org/10.5281/zenodo.23618172).

Supplementary Data and system-specific numerical results are provided with the Nucleic Acids Research article. Refer to the relevant figures and supplementary tables when validating a dataset-specific run.

## 7. Maintenance and release checklist

Before an updated GitHub or Zenodo release, verify the exact software dependencies and versions, confirm the repository layout, and test the TOP2A example from a clean environment. Keep the links to manuscript figures and supplementary tables consistent with the published article; do not duplicate numerical outputs unless a specific regression test requires a machine-readable fixture.
