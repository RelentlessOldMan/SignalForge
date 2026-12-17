"""Writes vectors/cases/bit_errors.json, stdlib only (ADR 0935).

Bit-error channels (conventions: Channel, Bit errors). The binary symmetric channel flips each
bit when a uniform draw on [0, 1) is below the error probability; the Gilbert-Elliott channel
does the same with the error probability of its state, a two-state Markov chain whose first state
is bad when a uniform is below p_gb/(p_gb + p_bg) and which goes from good to bad when a uniform
is below p_gb and from bad to good when one is below p_bg.

Random streams differ between languages, so the cases are the ones the draws cannot change:
probabilities of 0 and 1, where "below 0" never holds and "below 1" always does. The error rate
is the stationary mix (p_bg e_g + p_gb e_b)/(p_gb + p_bg), worked by hand in exact fractions.
It does not import NumPy or SignalForge.

Run from the repo root: python vectors/generators/bit_errors.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys
from fractions import Fraction as F

cases = []
B = [1, 0, 0, 1, 1, 1, 0, 1, 0, 0]
FLIP = [1 - b for b in B]


def bsc(name, bits, p, want, source):
    cases.append({"id": f"binary_symmetric.{name}", "op": "binary_symmetric",
                  "args": {"bits": bits, "error_probability": p, "seed": 5},
                  "expected": want, "tol": {"abs": 0, "rel": 0}, "source": source})  # fmt: skip


def ge(name, bits, gb, bg, eg, eb, want, source):
    cases.append({"id": f"gilbert_elliott.{name}", "op": "gilbert_elliott",
                  "args": {"bits": bits, "p_good_to_bad": gb, "p_bad_to_good": bg,
                           "error_good": eg, "error_bad": eb, "seed": 9},
                  "expected": want, "tol": {"abs": 0, "rel": 0}, "source": source})  # fmt: skip


def rate(name, gb, bg, eg, eb):
    want = (F(bg) * F(eg) + F(gb) * F(eb)) / (F(gb) + F(bg))
    cases.append({"id": f"gilbert_elliott_error_rate.{name}",
                  "op": "gilbert_elliott_error_rate",
                  "args": {"p_good_to_bad": gb, "p_bad_to_good": bg, "error_good": eg,
                           "error_bad": eb},
                  "expected": float(want), "tol": {"abs": 0, "rel": 1e-14},
                  "source": f"by hand: ({bg} * {eg} + {gb} * {eb}) / ({gb} + {bg}) = {want}"})  # fmt: skip


def bad(op, name, why, **kw):
    base = {"bits": [0, 1, 1], "seed": 1}
    if op == "binary_symmetric":
        base["error_probability"] = 0.5
    else:
        base.update({"p_good_to_bad": 0.1, "p_bad_to_good": 0.5, "error_good": 0.0,
                     "error_bad": 0.5})  # fmt: skip
    if op == "gilbert_elliott_error_rate":
        del base["bits"], base["seed"]
    cases.append({"id": f"{op}.{name}", "op": op, "args": {**base, **kw},
                  "error": "invalid_argument", "source": why})  # fmt: skip


bsc("never", B, 0.0, B, "by hand: no draw on [0, 1) is below 0, so no bit flips")
bsc("always", B, 1.0, FLIP, "by hand: every draw on [0, 1) is below 1, so every bit flips")
bsc("empty", [], 0.5, [], "no bits in, none out")
ge("always_good_clean", B, 0.0, 1.0, 0.0, 1.0, B,
   "by hand: the first state is bad when a draw is below 0/(0 + 1), never, and good never goes "
   "bad (below 0); the good state's errors are below 0, never")  # fmt: skip
ge("always_good_flips", B, 0.0, 0.5, 1.0, 0.0, FLIP,
   "by hand: the chain never leaves the good state, whose errors are below 1, always")  # fmt: skip
ge("always_bad_flips", B, 1.0, 0.0, 0.0, 1.0, FLIP,
   "by hand: the first state is bad when a draw is below 1/(1 + 0), always, and bad never goes "
   "good (below 0); the bad state's errors are below 1, always")  # fmt: skip
ge("always_bad_clean", B, 0.3, 0.0, 1.0, 0.0, B,
   "by hand: the chain starts bad (below 0.3/0.3) and stays there; its errors are below 0, never")  # fmt: skip
ge("both_states_flip", B, 1.0, 1.0, 1.0, 1.0, FLIP,
   "by hand: whatever the states, both flip every bit (below 1)")  # fmt: skip
ge("neither_state_flips", B, 0.4, 0.7, 0.0, 0.0, B,
   "by hand: whatever the states, neither flips a bit (below 0)")  # fmt: skip
ge("empty", [], 0.1, 0.5, 0.0, 0.5, [], "no bits in, none out")

rate("classic_gilbert", 0.01, 0.25, 0.0, 1.0)
rate("elliott", 0.05, 0.2, 0.001, 0.5)
rate("half", 0.5, 0.5, 0.0, 1.0)
rate("always_bad", 1.0, 0.0, 0.25, 0.75)
rate("always_good", 0.0, 0.3, 0.125, 0.75)
rate("subnormal_transitions", 5e-324, 5e-324, 0.5, 0.5)  # p_bg e_g underflowed (ADR 0943)
rate("tiny_everything", 1e-200, 1e-200, 1e-200, 3e-200)
rate("tiny_good_weight", 1.0, 1e-20, 1.0, 0.0)

bad("binary_symmetric", "negative_probability", "error_probability must be in [0, 1]",
    error_probability=-0.1)  # fmt: skip
bad("binary_symmetric", "probability_over_one", "error_probability must be in [0, 1]",
    error_probability=1.5)  # fmt: skip
bad("binary_symmetric", "nan_probability", "error_probability must be in [0, 1]",
    error_probability="nan")  # fmt: skip
bad("binary_symmetric", "bit_two", "bits must be 0 or 1", bits=[0, 2])
bad("binary_symmetric", "negative_seed", "seed must not be negative", seed=-1)
for op in ("gilbert_elliott", "gilbert_elliott_error_rate"):
    bad(op, "both_transitions_zero", "p_good_to_bad + p_bad_to_good must be positive",
        p_good_to_bad=0.0, p_bad_to_good=0.0)  # fmt: skip
    bad(op, "transition_over_one", "p_good_to_bad must be in [0, 1]", p_good_to_bad=1.5)
    bad(op, "negative_transition", "p_bad_to_good must be in [0, 1]", p_bad_to_good=-0.5)
    bad(op, "nan_error_good", "error_good must be in [0, 1]", error_good="nan")
    bad(op, "error_bad_over_one", "error_bad must be in [0, 1]", error_bad=2.0)
bad("gilbert_elliott", "bit_two", "bits must be 0 or 1", bits=[0, 2])
bad("gilbert_elliott", "negative_seed", "seed must not be negative", seed=-1)

doc = {
    "schema": 1,
    "suite": "bit_errors",
    "description": "Binary symmetric and Gilbert-Elliott bit-error channels (conventions: "
    "Channel, Bit errors; ADR 0935).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "bit_errors.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if out.read_text(encoding="utf-8") != text:
        sys.exit(f"{out} is out of date: run python vectors/generators/bit_errors.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
