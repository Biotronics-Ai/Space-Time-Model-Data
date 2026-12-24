# A Formalism for Variable-Dimensional Space-Time

**Information, Topology, and Quantum Dynamics**

A variable-dimensional matrix formalism for evolving spaces, folding operations, information retention, topology and dynamical interactions. This repository contains the manuscript sources, figures, validation code, saved results and an executed notebook.

**Author:** Onur Kavrık  
**Maintainer:** [Biotronics AI](https://biotronics.ai)

## Cite this work

If you use this framework, its results, or the accompanying code in your research, please cite this work.

```bibtex
@misc{kavrik_2026_25605332,
  author    = {KAVRIK, Onur},
  title     = {A Formalism for Variable-Dimensional Space-Time: Information, Topology, and Quantum Dynamics},
  month     = dec,
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25605332},
  url       = {https://doi.org/10.5281/zenodo.25605332}
}
```

Citation metadata is also provided in [CITATION.cff](CITATION.cff).

## Overview

The formalism represents phases with heterogeneous local dimensions and specifies spatial and cross-phase relations, folding maps and interaction domains. The central finite-family certificate combines target-information loss, graph topology and dynamical leakage. The manuscript develops related results for higher-order observations, constrained coding, changing-rank dynamics and specified operational models.

The repository separates mathematical statements, controlled simulations and data-based evaluations. The saved experiments cover selected interfaces and resource models. Consult the manuscript and protocol for assumptions, baseline definitions and the interpretation of each metric.

## Repository layout

| Path | Contents |
|---|---|
| `paper/HDSR/` | Latest editorial HDSR LaTeX source and bibliography. |
| `paper/SpaceTime_Matrix_Framework_v32_rev13.pdf` | Archived Rev13 compiled manuscript. |
| `paper/SpaceTime_Matrix_Framework_v32_rev13.tex` | Archived Rev13 source corresponding to the earlier build. |
| `paper/figures/` | Vector PDF figures used by the manuscripts. |
| `validation/` | Experiment scripts, tests, protocols and dependency pins. |
| `validation/notebooks/` | Executed notebook for reviewing saved results without retraining. |
| `validation/outputs/` | CSV, JSON and test logs, including earlier exploratory outputs. |
| `validation/prior/` | Historical Rev5 validation archive. |
| `tools/` | Selected numerical audit and figure-generation scripts. |
| `PROOF_AUDIT_REV13.md` | Scope and results of the selected proof and numerical audit. |
| `MANIFEST_SHA256.txt` | SHA-256 checksums of the distributed files. |

The HDSR source incorporates editorial revisions to the Rev13 manuscript. The archived Rev13 PDF is an earlier build. Compile the HDSR source with the journal class to obtain the corresponding layout.

## Review results without running code

Open [the executed notebook](validation/notebooks/Rev6_Mechanisms_and_Comparisons.ipynb) in GitHub or Jupyter to inspect its saved outputs. The notebook reads archived CSVs and includes a plot. Full tables and controls are available under `validation/outputs/`.

The main chronological outputs are in `real_rev6/`. The earlier exploratory analysis without calendar harmonics is in `real_pastonly_rev6/`. The latter is preserved for traceability. The numerical audit is in `audit_rev13.json`, and the saved unit-test log is `tests_rev13.log`.

## Set up the environment

The recorded experiments use Python 3.12 and CPU numerical libraries. From the repository root:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r validation/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
```

On Windows PowerShell, activate with `.venv\Scripts\Activate.ps1` and set thread limits with `$env:OPENBLAS_NUM_THREADS="1"; $env:OMP_NUM_THREADS="1"`. Use `python` if it resolves to Python 3.12. JupyterLab is optional and can be installed separately.

## Reproduce the selected checks

From the repository root:

```bash
(cd validation && python test_rev6.py)
python tools/audit_rev13.py
```

The first command runs seven unit tests. The audit recomputes selected finite identities and bounds, including the four-vertex witness, graph contractions, rank/orientation identities and parity marginals. It writes `validation/outputs/audit_rev13.json`. The audit is numerical and exhaustive for specified finite cases. Read `PROOF_AUDIT_REV13.md` for its scope.

The four-vertex witness gives adaptive loss \(1/8\), fixed loss \(13/36\), and a gap of \(17/72\) under the stated fold dictionary and objective weights. The comparison uses the same admissible dictionary and context access.

## Reproduce controlled studies

Run from the repository root:

```bash
(
  cd validation
  python controlled.py
  python mechanism_checks.py
  python entanglement_case.py
  python temporal_channel.py
)
```

These scripts generate the controlled spatial and temporal comparisons, mechanism checks, state-conditioned examples and ordered-channel simulations. Outputs are written to `controlled_rev6/`, `mechanism_rev6/`, `entanglement_rev6/` and `channel_rev6/` under `validation/outputs/`. See [the protocol](validation/PROTOCOL_REV6.md) for model definitions, seeds, controls and evaluation rules.

## Reproduce chronological data comparisons

The raw datasets are downloaded separately. Network access and sufficient disk space are required. From the repository root:

```bash
(
  cd validation
  python download_data.py
  python real.py
  python real.py --past-only
)
```

The download script verifies SHA-256 checksums and stores data in `validation/data/`. The default run includes calendar harmonics and writes `real_rev6/`. The `--past-only` option reproduces the earlier exploratory run in `real_pastonly_rev6/`. Both use chronological evaluation. See [data sources](validation/DATA_SOURCES.md) and the protocol for split rules, graph construction and controls.

Each dataset directory contains `scores.csv`, `gains.csv`, `test_losses.csv` and `manifest.json`. Positive gain is baseline MSE minus candidate MSE. The 1-, 3- and 7-day block intervals are paired, conditional on fitted models and unadjusted for multiple comparisons. Sensor graphs are predictive hypotheses. PeMS04 and PeMS08 share a provider.

## Figures and manuscript

The included vector figures can be used without rerunning experiments. To regenerate figure assets from the included scripts, run from the repository root:

```bash
python tools/generate_rev8_figures.py
python tools/generate_rev9_figures.py
python tools/generate_rev10_folding_figures.py
```

These commands may overwrite figure files. Use a separate working copy when preserving the archived snapshot.

To rebuild the archived Rev13 manuscript, install a TeX distribution and run:

```bash
bash build_paper_v32_rev13.sh
```

For the HDSR version, install `hdsr.cls` and its dependencies, including Biber and BibLaTeX. Run:

```bash
cd paper/HDSR
pdflatex -interaction=nonstopmode -halt-on-error SpaceTime_Matrix_HDSR_Final_Review.tex
biber SpaceTime_Matrix_HDSR_Final_Review
pdflatex -interaction=nonstopmode -halt-on-error SpaceTime_Matrix_HDSR_Final_Review.tex
pdflatex -interaction=nonstopmode -halt-on-error SpaceTime_Matrix_HDSR_Final_Review.tex
```

The HDSR source references the shared figures in `paper/figures/`. The archived build script supports an article fallback when HDSR is unavailable.

## Interpretation and reproducibility

- Theoretical claims are tied to the hypotheses and comparison classes in the manuscript.
- Controlled examples isolate specified mechanisms. The chronological studies report both favorable and unfavorable comparisons.
- Joint objective values and held-out prediction losses measure different quantities. Compare values only under the same objective and resource accounting.
- A reverse-channel criterion is conditional on the specified process model. Cryptographic thresholds depend on the stated key distribution and access game.
- Numerical checks provide reproducible evidence for selected identities and finite cases. External mathematical review remains a separate process.

Runs may take several minutes and vary slightly with numerical libraries and hardware. Rerunning scripts can overwrite archived outputs and invalidate snapshot checksums. The original validation checksum file refers to its Rev6 snapshot. To verify the distributed root snapshot on systems with GNU coreutils, run `sha256sum -c MANIFEST_SHA256.txt` before rerunning experiments.

## Data attribution

- Beijing Multi-Site Air Quality, UCI, [DOI 10.24432/C5RK5G](https://doi.org/10.24432/C5RK5G).
- TrafficDataSets, Zenodo, [DOI 10.5281/zenodo.7816008](https://doi.org/10.5281/zenodo.7816008), including PeMS04 and PeMS08.

Consult the original data providers' terms before redistributing datasets. The manuscript bibliography lists the cited mathematical literature.

## Future results

New data and results from the future-work programme will be added to this repository or referenced here when hosted elsewhere. For reproducible comparisons, record the release tag or commit used in your work.
