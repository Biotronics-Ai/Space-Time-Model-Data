# SpaceTime Matrix V32 Rev6 validation

Python 3.12 was used. Install the pinned dependencies in a fresh environment.

```bash
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python download_data.py
python controlled.py
python mechanism_checks.py
python entanglement_case.py
python temporal_channel.py
python real.py
python real.py --past-only
python test_rev6.py
```

The download script verifies SHA-256 hashes. Internet access and sufficient disk
space are required for the UCI and Zenodo datasets. Training runs can take
several minutes and may vary slightly by numerical library and hardware.
The figure can be rebuilt with `python figure_rev6.py --out outputs/fig11.pdf`.

The notebook displays saved, executed result tables. It does not retrain models
when opened. The scripts above regenerate the results. Install Jupyter separately
if interactive execution is desired. `outputs/real_rev6/` is the main analysis.
`outputs/real_pastonly_rev6/` is the earlier exploratory analysis without
calendar harmonics, retained for traceability. See `PROTOCOL_REV6.md` for the
amendment, model access, split rules, uncertainty and limitations.

The controlled studies are engineered examples. The sensor graphs are
predictive hypotheses, not observations of physical entanglement. Results do
not demonstrate physical retrocausality, universal superiority, or an
equal-compute advantage. Positive gain means baseline MSE minus candidate MSE.
All tested controls, including negative results, are retained. Intervals are
unadjusted and conditional on fitted models.

`prior/` retains the earlier Rev5 validation package referenced in the paper.
Its data downloads and execution instructions are inside that archive.
The source datasets retain their original licenses and terms. See
`DATA_SOURCES.md` and the download script for source locations and hashes.
