# Reproduce the baseline

From the root of the repository (Python 3.10+ recommended):

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m rdmodel.experiment --output outputs
```

The experiment writes four time-series panels, a linear-dispersion figure, and `baseline.csv` with field means, standard deviations and extrema. All cases use seed 42, float64, and snapshots at five equally spaced times including zero and the final time. Each row of a figure uses fixed colour limits across time. Outputs are not scientific observations; they are simulated nondimensional fields. The original archive and its stored outputs are historical and do not share this reproducibility guarantee.

Executed locally with Python 3.12.16, NumPy 2.3.5 and Matplotlib 3.10.8. The dependency ranges are not a full lockfile; exact environment capture is pending.

Additional experiments (SciPy required):

```sh
python -m rdmodel.validation --output outputs/validation
python -m rdmodel.waves --output outputs/wave
```

The full and reduced kinetics use SciPy Radau integration with relative tolerance 1e-9 and absolute tolerance 1e-11; SciPy 1.17.0 was used locally. requirements-tested.txt records direct dependency versions, not a transitive lockfile. Validation includes 11 tests in total.
