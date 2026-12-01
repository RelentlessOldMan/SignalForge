"""Writes vectors/cases/signal_count_selection.json, stdlib only.

Signal count selection (conventions: signal count selection; ADR 0673): Wax and Kailath's (1985)
AIC and MDL for complex data on the correlation eigenvalues l_1 >= ... >= l_m, N snapshots. For
k = 0 ... m - 1 with the n = m - k smallest values as noise, L_k = mean(ln l) - ln(mean l) over
those n values (0 when they are equal), and

    AIC(k) = -2 N n L_k + 2 k (2m - k),    MDL(k) = -N n L_k + k (2m - k) ln(N) / 2.

The counts minimize each, the lowest k on a tie. Each case's L_k are written out in its source;
the generator only adds the penalties, by the formulas above.

Run from the repo root: python vectors/generators/signal_count.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys

TOL = {"abs": 1e-12, "rel": 1e-12}
cases = []


def add(cid, lam, n_snap, ell, why):
    """ell: the hand-derived L_k, k = 0 ... m - 1."""
    m = len(lam)
    aic = [-2 * n_snap * (m - k) * ell[k] + 2 * k * (2 * m - k) for k in range(m)]
    mdl = [-n_snap * (m - k) * ell[k] + k * (2 * m - k) * math.log(n_snap) / 2 for k in range(m)]
    want = {"aic": aic, "mdl": mdl, "aic_count": aic.index(min(aic)),
            "mdl_count": mdl.index(min(mdl))}
    cases.append({"id": f"signal_count_selection.{cid}", "op": "signal_count_selection",
                  "args": {"eigenvalues": lam, "num_snapshots": n_snap}, "expected": want,
                  "tol": TOL, "source": why})


def err(cid, why, **args):
    cases.append({"id": f"signal_count_selection.{cid}", "op": "signal_count_selection",
                  "args": args, "error": "invalid_argument", "source": why})


LN2 = math.log(2)
add("one_signal", [4.0, 1.0, 1.0], 10, [-LN2 / 3, 0.0, 0.0],
    "k = 0: mean ln = (ln 4)/3, ln mean = ln 2, L = -(ln 2)/3; k = 1, 2: equal, L = 0. "
    "AIC = 20 ln 2, 10, 16 and MDL = 10 ln 2, (5/2) ln 10, 4 ln 10: both pick 1")
add("unsorted", [1.0, 4.0, 1.0], 10, [-LN2 / 3, 0.0, 0.0],
    "the same values in another order: sorted descending first")
add("all_equal", [3.0, 3.0, 3.0, 3.0], 50, [0.0] * 4,
    "equal values: every L_k = 0, the penalties alone, which grow with k: both pick 0")
add("two_signals", [64.0, 16.0, 1.0, 1.0, 1.0], 100,
    [(6 * LN2 + 4 * LN2) / 5 - math.log(83 / 5), 4 * LN2 / 4 - math.log(19 / 4), 0.0, 0.0, 0.0],
    "k = 0: mean ln = (ln 64 + ln 16)/5, mean = 83/5; k = 1: mean ln = (ln 16)/4, mean = 19/4; "
    "k >= 2: equal")
add("few_snapshots", [64.0, 16.0, 1.0, 1.0, 1.0], 2,
    [(6 * LN2 + 4 * LN2) / 5 - math.log(83 / 5), 4 * LN2 / 4 - math.log(19 / 4), 0.0, 0.0, 0.0],
    "the same values with N = 2: the data term shrinks and the penalties win")
add("wide_range", [2.0**1000, 2.0**-1000], 20,
    [-(math.log(2.0**999 + 2.0**-1001)), 0.0],
    "k = 0: mean ln = 0, mean = 2^999 + 2^-1001: L = -ln(2^999), which a mean of the values "
    "unscaled could not hold beside 2^-1000 and ln of their product does not overflow")
add("large_equal", [1e308, 1e308, 1e308], 7, [0.0, 0.0, 0.0],
    "equal values near the top of the doubles: their sum would overflow, L = 0")
add("one_value", [5.0], 3, [0.0], "m = 1: only k = 0, L = 0")

err("empty", "at least one eigenvalue", eigenvalues=[], num_snapshots=4)
err("zero_value", "eigenvalues must be positive", eigenvalues=[2.0, 1.0, 0.0], num_snapshots=4)
err("negative_value", "eigenvalues must be positive", eigenvalues=[2.0, -1e-17], num_snapshots=4)
err("nan_value", "eigenvalues must be finite", eigenvalues=[2.0, "nan"], num_snapshots=4)
err("inf_value", "eigenvalues must be finite", eigenvalues=["inf", 1.0], num_snapshots=4)
err("no_snapshots", "num_snapshots must be at least 1", eigenvalues=[2.0, 1.0], num_snapshots=0)

doc = {
    "schema": 1,
    "suite": "signal_count_selection",
    "description": "Signal count selection (conventions: signal count selection; ADR 0673).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "signal_count_selection.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/signal_count.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
