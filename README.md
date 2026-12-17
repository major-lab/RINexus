# RNA recognizability and interdependence analyses

This directory contains the Python analyses associated with the study **“RNA Conformational Ensembles Organize Molecular Recognition Opportunities”** (Simon Chasles and François Major).

The analyses use secondary-structure ensembles generated with **MC-Flashfold** to quantify (i) **recognizability**, the frequency of local RNA substructures compatible with the initiation of molecular recognition, and (ii) **interdependence**, changes in recognizability following an imposed binding-site constraint or an RNA sequence variant.

**Development repository:** [Major Lab / RINexus](https://github.com/major-lab/RINexus/tree/main/src/main/python/recognizability)  
**Archived releases:** Zenodo archives GitHub releases; consult the corresponding release record for its DOI.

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

The analyses reported in the manuscript used the following software versions:

| Component | Version | Purpose |
| --- | --- | --- |
| **Python** | **3.14** | Runs the dataset-specific analysis scripts and the shared `EMfold` module. |
| **MC-Flashfold** | **37.0** | Enumerates alternative RNA secondary structures within the specified free-energy interval. |
| `EMfold` | Accompanying repository source | Shared Python module used by the dataset scripts to run and analyze ensemble calculations. |

**MC-Flashfold download:** https://www.major.iric.ca/software/mc-flashfold/

### Setup

1. Install **Python 3.14** and verify the installation with `python3 --version` (or `python --version`, depending on your environment).
2. Download **MC-Flashfold v37.0** from the laboratory website above and install it according to the instructions for your operating system.
3. Obtain the full RINexus source distribution, including the shared `EMfold` module, dataset-specific scripts, and RNA sequence files. The example scripts are not standalone programs.
4. Configure the MC-Flashfold executable so the `EMfold` module can invoke it. Depending on the configuration, this may involve adding the executable to the system `PATH` or updating the executable path used by the local scripts.
5. Check that the Python packages imported by `EMfold` and the dataset scripts are installed in the Python 3.14 environment.

**Note on additional dependencies:** The complete list of third-party Python packages, platform requirements, and executable configuration should be checked against `EMfold` and the installation instructions in the current repository. This README does not claim a clean-install test or specify package versions that have not been verified.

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

The MC-Flashfold free-energy exploration threshold `t` defines a maximum energy of **MFE + t**, with `t` expressed in **kcal/mol**. Parameter settings used for the reported analyses are provided in Supplementary Table 1.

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

Please cite the accompanying manuscript and the archived code release corresponding to the version used:

- Chasles, S. and Major, F. *RNA Conformational Ensembles Organize Molecular Recognition Opportunities*. Manuscript associated with this code.
- For the software citation, obtain the DOI from the corresponding Zenodo release record. The DOI is intentionally not hard-coded here because release-specific DOIs change with new versions.

Supplementary Data and system-specific numerical results are provided with the Nucleic Acids Research article. Refer to the relevant figures and supplementary tables when validating a dataset-specific run.

## 7. Maintenance and release checklist

Before an updated GitHub or Zenodo release, confirm the repository layout, check additional Python dependencies and their versions, and test the TOP2A example from a clean Python 3.14 / MC-Flashfold v37.0 environment. Keep the links to manuscript figures and supplementary tables consistent with the published article; do not duplicate numerical outputs unless a specific regression test requires a machine-readable fixture.
