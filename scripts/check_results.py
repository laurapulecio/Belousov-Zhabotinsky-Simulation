"""Compare regenerated CSV evidence with versioned data (float tolerance)."""
from pathlib import Path
import csv
import math

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUTPUTS = ROOT / "outputs"
# Eigenmode rates measured from 1e-6 perturbations can be sensitive to
# floating-point differences between numerical libraries.
RTOL, ATOL = 1e-4, 1e-8


def compare(ref, actual):
    with ref.open(newline="") as a, actual.open(newline="") as b:
        expected, got = csv.DictReader(a), csv.DictReader(b)
        assert expected.fieldnames == got.fieldnames, (ref.name, "columns")
        e, g = list(expected), list(got)
    assert len(e) == len(g), (ref.name, "rows")
    for i, (x, y) in enumerate(zip(e,g)):
        for key, value in x.items():
            other = y[key]
            try:
                v, w = float(value), float(other)
            except ValueError:
                assert value == other, (ref.name, i, key, value, other)
            else:
                if math.isnan(v) and math.isnan(w):
                    continue
                assert math.isclose(v,w,rel_tol=RTOL,abs_tol=ATOL), (ref.name,i,key,v,w)
    print(f"PASS {ref.name}: {len(e)} rows")


if __name__ == "__main__":
    for ref in sorted(RESULTS.glob("*.csv")):
        candidates = list(OUTPUTS.rglob(ref.name))
        assert len(candidates) == 1, (ref.name,"missing/ambiguous output")
        compare(ref,candidates[0])
    assert len(list(RESULTS.glob("*.csv"))) == 10, "missing reference data"
