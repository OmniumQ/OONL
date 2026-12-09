# Reproduction / Tekrar üretim

Python 3, NumPy, SciPy, pandas. Use a working copy; original scripts write CSVs next to their source. No experiment was rerun during packaging. Historical timings are CPU measurements, not hardware quantum results.

```sh
python -m pip install -r requirements.txt
cd experiments/OONL_ORNEK_R01
OPENBLAS_NUM_THREADS=1 python check.py
cd ../OONL_KUANTUM_SORT_R02
OPENBLAS_NUM_THREADS=1 python run.py
OPENBLAS_NUM_THREADS=1 python ties.py
```

Shared UCM comparison: in `related_ucm/ONL_UCM_LITERATUR_KARSILASTIRMA/`, run `python check.py`, `python dynamics.py`, `python scale.py`. In `related_ucm/ONL_UCM_BIRLESIK_R01/`, run `python run.py`, `python certificate.py`. Prefer BLAS threads=1. All original raw files and scripts are included; see original READMEs for exact assumptions. No environment lockfile was recorded. Graphical documentation is a reconstruction of the archived discussion and approved diagram, not a new simulation.
