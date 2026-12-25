"""Writes vectors/cases/conv_interleave.json from first principles, using only the Python standard
library. It does not import NumPy or SignalForge.

- convolutional_interleave: the Forney convolutional interleaver with B branches and delay unit M
  (conventions: Convolutional interleaving; ADR 0915). A commutator visits branches 0, 1, ...,
  B - 1, 0, ... one value at a time; branch i is a FIFO of i*M cells (branch 0 passes straight
  through), every cell starting at zero.
- convolutional_deinterleave: the same with branch i holding (B - 1 - i)*M cells.

Simulated here with real FIFOs and a commutator, not with the index formula
out[t] = in[t - i*M*B], i = t mod B. Every case is checked to come back, delayed by (B - 1)*M*B
values, through the deinterleaver. The first case is worked by hand.

Run from the repo root: python vectors/generators/conv_interleave.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import collections
import json
import pathlib
import sys

cases = []


def run(values, lengths):
    fifos = [collections.deque([0] * n) for n in lengths]
    out = []
    for t, v in enumerate(values):
        f = fifos[t % len(fifos)]
        f.append(v)
        out.append(f.popleft())
    return out


def interleave(values, b, m):
    return run(values, [i * m for i in range(b)])


def deinterleave(values, b, m):
    return run(values, [(b - 1 - i) * m for i in range(b)])


def case(cid, op, args, expected, source):
    cases.append(
        {
            "id": f"{op}.{cid}",
            "op": op,
            "args": args,
            "expected": expected,
            "tol": {"abs": 0, "rel": 0},
            "source": source,
        }
    )


# by hand, B = 3, M = 1: branch 0 straight, branch 1 one cell, branch 2 two cells
x = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]
assert interleave(x, 3, 1) == [1, 0, 0, 4, 2, 0, 7, 5, 3, 10, 8, 6]

SRC = "commutator and FIFOs simulated, cells start at zero"
for cid, b, m, n in (
    ("by_hand", 3, 1, 12),
    ("b2_m2", 2, 2, 16),
    ("b4_m3", 4, 3, 60),
    ("dvb", 12, 17, 600),
    ("one_branch", 1, 5, 7),
    ("no_delay", 5, 0, 11),
    ("short", 4, 2, 3),
    ("empty", 3, 2, 0),
):
    x = [float(1 + t) for t in range(n)]
    y = interleave(x, b, m)
    d = (b - 1) * m * b
    padded = interleave(x + [0.0] * d, b, m)
    back = deinterleave(padded, b, m)
    assert back[d:] == x and back[:d] == [0.0] * d
    case(
        cid,
        "convolutional_interleave",
        {"values": x, "branches": b, "delay": m},
        y,
        SRC,
    )
    case(
        cid,
        "convolutional_deinterleave",
        {"values": x, "branches": b, "delay": m},
        deinterleave(x, b, m),
        SRC,
    )
    if n:
        case(
            f"{cid}_round_trip",
            "convolutional_deinterleave",
            {"values": padded, "branches": b, "delay": m},
            [0.0] * d + x,
            f"{SRC}; the interleaved values come back after (B - 1)*M*B = {d}",
        )



def run_lazy(values, length):
    """run() with branch i's FIFO built when the commutator first reaches it, length(i) cells, at
    most len(values): a FIFO at least that long outputs only its starting zeros over the input."""
    fifos = {}
    out = []
    for t, v in enumerate(values):
        f = fifos.setdefault(t % B, collections.deque([0] * min(length(t % B), len(values))))
        f.append(v)
        out.append(f.popleft())
    return out


# B and M so large that i*M*B passes 64 bits (ADR 0972)
B = M = 2**31 - 1
x = [1.0, 2.0, 3.0, 4.0, 5.0]
SRC_BIG = ("commutator and FIFOs simulated, each FIFO's cells capped at the input length (it "
           "outputs only zeros either way); i*M*B passes 64 bits (ADR 0972)")
y = run_lazy(x, lambda i: i * M)
assert y == [1.0, 0.0, 0.0, 0.0, 0.0]
case("huge_branches_and_delay", "convolutional_interleave",
     {"values": x, "branches": B, "delay": M}, y, SRC_BIG)
y = run_lazy(x, lambda i: (B - 1 - i) * M)
assert y == [0.0] * 5
case("huge_branches_and_delay", "convolutional_deinterleave",
     {"values": x, "branches": B, "delay": M}, y, SRC_BIG)

for op in ("convolutional_interleave", "convolutional_deinterleave"):
    for cid, args, source in (
        (
            "branches_zero",
            {"values": [1.0, 2.0], "branches": 0, "delay": 1},
            "no branches",
        ),
        (
            "branches_negative",
            {"values": [1.0], "branches": -2, "delay": 1},
            "negative branches",
        ),
        (
            "delay_negative",
            {"values": [1.0], "branches": 2, "delay": -1},
            "negative delay",
        ),
        (
            "branches_before_delay",
            {"values": [1.0], "branches": 0, "delay": -1},
            "both bad",
        ),
    ):
        cases.append(
            {
                "id": f"{op}.{cid}",
                "op": op,
                "args": args,
                "error": "invalid_argument",
                "source": source,
            }
        )

doc = {
    "schema": 1,
    "suite": "conv_interleave",
    "description": "Convolutional interleaving (conventions: Convolutional interleaving; ADR 0915).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "conv_interleave.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(
            f"{out} is out of date: run python vectors/generators/conv_interleave.py"
        )
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
