"""Writes vectors/cases/binary_erasure.json, stdlib only (ADR 0938).

The binary erasure channel (conventions: Channel, Bit errors): each bit is erased when a uniform
draw on [0, 1) is below the erasure probability. The output is a log-likelihood ratio, positive
for bit 0 as the demappers give them: 1 - 2b for a bit that arrives and 0.0 for an erased one,
the value depuncture gives a punctured bit.

Random streams differ between languages, so the cases are the ones the draws cannot change:
probabilities of 0 and 1, where "below 0" never holds and "below 1" always does.
It does not import NumPy or SignalForge.

Run from the repo root: python vectors/generators/binary_erasure.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys

cases = []
B = [1, 0, 0, 1, 1, 1, 0, 1, 0, 0]


def bec(name, bits, p, want, source):
    cases.append({"id": f"binary_erasure.{name}", "op": "binary_erasure",
                  "args": {"bits": bits, "erasure_probability": p, "seed": 5},
                  "expected": want, "tol": {"abs": 0, "rel": 0}, "source": source})  # fmt: skip


def bad(name, why, **kw):
    args = {"bits": [0, 1, 1], "erasure_probability": 0.5, "seed": 1, **kw}
    cases.append({"id": f"binary_erasure.{name}", "op": "binary_erasure", "args": args,
                  "error": "invalid_argument", "source": why})  # fmt: skip


bec("never", B, 0.0, [1.0 - 2.0 * b for b in B],
    "by hand: no draw on [0, 1) is below 0, so every bit arrives as 1 - 2b")  # fmt: skip
bec("always", B, 1.0, [0.0] * len(B),
    "by hand: every draw on [0, 1) is below 1, so every bit is erased to 0")  # fmt: skip
bec("all_ones_kept", [1, 1, 1], 0.0, [-1.0, -1.0, -1.0], "by hand: bit 1 arrives as 1 - 2 = -1")
bec("empty", [], 0.5, [], "no bits in, none out")

bad("negative_probability", "erasure_probability must be in [0, 1]", erasure_probability=-0.1)
bad("probability_over_one", "erasure_probability must be in [0, 1]", erasure_probability=1.5)
bad("nan_probability", "erasure_probability must be in [0, 1]", erasure_probability="nan")
bad("bit_two", "bits must be 0 or 1", bits=[0, 2])
bad("negative_seed", "seed must not be negative", seed=-1)

doc = {
    "schema": 1,
    "suite": "binary_erasure",
    "description": "The binary erasure channel, giving LLRs of +-1 or 0 (conventions: Channel, "
    "Bit errors; ADR 0938).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "binary_erasure.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if out.read_text(encoding="utf-8") != text:
        sys.exit(f"{out} is out of date: run python vectors/generators/binary_erasure.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
