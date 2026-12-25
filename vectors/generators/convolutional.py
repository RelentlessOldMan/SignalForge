"""Writes vectors/cases/convolutional.json from first principles, using only the Python standard
library. It does not import NumPy or SignalForge.

- convolutional_encode: a rate 1/n feedforward convolutional code of constraint length K
  (conventions: Convolutional codes; ADR 0907). Generator g's bit K-1-d taps the input d steps
  back, so the code bits of generator j are the GF(2) convolution c_j[t] = XOR_d m[t-d] g_j[K-1-d],
  computed here as a sum over d, not with a shift register; the n streams are interleaved
  c_0[0], c_1[0], .. c_0[1], .. With terminate, K - 1 zeros follow the message.
- viterbi_decode: hard decision. Expected values come from a brute-force search over every
  possible message (2^L of them, L <= 12), which keeps only cases whose message at the least
  Hamming distance from the received bits is unique, so the decoder's tie rule never decides.
- viterbi_decode_soft: soft decision from LLRs, positive for bit 0 (ADR 0908). Expected values
  come from the same brute force, maximizing the correlation sum (1 - 2c) L in exact fractions
  (every LLR is a multiple of 1/4), again keeping only unique best messages. It never forms the
  decoder's discrepancy metric.

The (7, 5) code of K = 3 is checked against the textbook example: 1011 terminated encodes to
11 10 00 01 01 11.

Run from the repo root: python vectors/generators/convolutional.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import itertools
import json
import math
from fractions import Fraction
import pathlib
import random
import sys

cases = []
rng = random.Random(907)


def encode(m, k, gens, terminate=True):
    m = list(m) + [0] * (k - 1 if terminate else 0)
    out = []
    for t in range(len(m)):
        for g in gens:
            c = 0
            for d in range(k):
                if t - d >= 0 and (g >> (k - 1 - d)) & 1:
                    c ^= m[t - d]
            out.append(c)
    return out


def ml(y, k, gens, length, terminate=True):
    """Every message of the given length by Hamming distance; the best one, or None on a tie."""
    scored = sorted(
        (
            sum(a != b for a, b in zip(encode(m, k, gens, terminate), y, strict=True)),
            list(m),
        )
        for m in itertools.product([0, 1], repeat=length)
    )
    if len(scored) > 1 and scored[0][0] == scored[1][0]:
        return None
    return scored[0][1]


assert encode([1, 0, 1, 1], 3, [7, 5]) == [1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1]


def enc_case(cid, m, k, gens, source, terminate=True):
    a = {"bits": m, "constraint_length": k, "generators": gens}
    if not terminate:
        a["terminate"] = False
    cases.append(
        {
            "id": f"convolutional_encode.{cid}",
            "op": "convolutional_encode",
            "args": a,
            "expected": encode(m, k, gens, terminate),
            "tol": {"abs": 0, "rel": 0},
            "source": source,
        }
    )


def dec_case(cid, y, k, gens, length, source, terminate=True):
    want = ml(y, k, gens, length, terminate)
    assert want is not None, cid
    a = {"bits": y, "constraint_length": k, "generators": gens}
    if not terminate:
        a["terminate"] = False
    cases.append(
        {
            "id": f"viterbi_decode.{cid}",
            "op": "viterbi_decode",
            "args": a,
            "expected": want,
            "tol": {"abs": 0, "rel": 0},
            "source": source,
        }
    )


def err(op, cid, a, source):
    cases.append(
        {
            "id": f"{op}.{cid}",
            "op": op,
            "args": a,
            "error": "invalid_argument",
            "source": source,
        }
    )


def flip(c, positions):
    c = list(c)
    for p in positions:
        c[p] ^= 1
    return c


enc_case(
    "textbook_7_5",
    [1, 0, 1, 1],
    3,
    [7, 5],
    "the textbook (7, 5) code of K = 3: 1011 and two tail zeros encode to 11 10 00 01 01 11",
)
enc_case(
    "unterminated_7_5",
    [1, 0, 1, 1],
    3,
    [7, 5],
    "by hand: the textbook example without its tail, 11 10 00 01",
    terminate=False,
)
enc_case(
    "empty_terminated",
    [],
    3,
    [7, 5],
    "by hand: no message, two tail zeros give four zeros",
)
enc_case(
    "empty_unterminated",
    [],
    3,
    [7, 5],
    "by hand: nothing in, nothing out",
    terminate=False,
)
m = [rng.randrange(2) for _ in range(20)]
enc_case("nasa_k7", m, 7, [0o171, 0o133], "GF(2) convolution with the K = 7 (171, 133) code")
enc_case("rate_third_k4", m[:9], 4, [0o13, 0o15, 0o17], "GF(2) convolution, rate 1/3, K = 4")
enc_case("one_generator", m[:6], 3, [5], "GF(2) convolution with one generator, rate 1")
enc_case(
    "delay_only_generator",
    m[:6],
    3,
    [1, 4],
    "GF(2) convolution: generator 1 taps only the input two steps back, 4 only the current one",
)
enc_case("k2", m[:7], 2, [3, 1], "GF(2) convolution, K = 2", terminate=False)

c = encode([1, 0, 1, 1, 0, 0, 1], 3, [7, 5])
dec_case(
    "clean_7_5",
    c,
    3,
    [7, 5],
    7,
    "brute force: the clean code word decodes to its message",
)
dec_case(
    "two_errors_7_5",
    flip(c, [1, 10]),
    3,
    [7, 5],
    7,
    "brute force over all 2^7 messages: "
    "two errors, the free distance is 5, the nearest message is unique",
)
dec_case(
    "burst_7_5",
    flip(c, [4, 5]),
    3,
    [7, 5],
    7,
    "brute force over all 2^7 messages: two adjacent errors",
)
c = encode([0, 1, 1, 0, 1], 3, [7, 5], terminate=False)
dec_case(
    "unterminated_7_5",
    flip(c, [0]),
    3,
    [7, 5],
    5,
    "brute force over all 2^5 messages, no tail: one error in the first pair",
    terminate=False,
)
m = [rng.randrange(2) for _ in range(12)]
c = encode(m, 7, [0o171, 0o133])
dec_case(
    "nasa_k7_four_errors",
    flip(c, [2, 9, 21, 30]),
    7,
    [0o171, 0o133],
    12,
    "brute force over all 2^12 messages: four errors, the free distance is 10",
)
c = encode(m[:8], 4, [0o13, 0o15, 0o17])
dec_case(
    "rate_third_k4",
    flip(c, [0, 7, 14, 25]),
    4,
    [0o13, 0o15, 0o17],
    8,
    "brute force over all 2^8 messages, rate 1/3",
)
dec_case(
    "empty",
    [0, 0, 0, 0],
    3,
    [7, 5],
    0,
    "brute force: the tail alone is the empty message",
)
dec_case("empty_unterminated", [], 3, [7, 5], 0, "nothing in, nothing out", terminate=False)

for op in ("convolutional_encode", "viterbi_decode"):
    err(
        op,
        "bit_two",
        {"bits": [0, 2], "constraint_length": 3, "generators": [7, 5]},
        "a bit must be 0 or 1",
    )
    err(
        op,
        "constraint_length_one",
        {"bits": [0, 1], "constraint_length": 1, "generators": [1]},
        "constraint_length must be at least 2",
    )
    err(
        op,
        "constraint_length_17",
        {"bits": [0, 1], "constraint_length": 17, "generators": [1]},
        "constraint_length above 16 is refused",
    )
    err(
        op,
        "no_generators",
        {"bits": [0, 1], "constraint_length": 3, "generators": []},
        "there must be at least one generator",
    )
    err(
        op,
        "generator_zero",
        {"bits": [0, 1], "constraint_length": 3, "generators": [7, 0]},
        "a generator must be in 1 .. 2^K - 1",
    )
    err(
        op,
        "generator_too_wide",
        {"bits": [0, 1], "constraint_length": 3, "generators": [8]},
        "a generator must be below 2^K",
    )
    err(
        op,
        "bits_before_constraint_length",
        {"bits": [5], "constraint_length": 1, "generators": [1]},
        "both bad: bits first",
    )
    err(
        op,
        "constraint_length_before_generators",
        {"bits": [1], "constraint_length": 0, "generators": []},
        "both bad: constraint_length first",
    )
err(
    "viterbi_decode",
    "odd_length",
    {"bits": [0, 1, 1], "constraint_length": 3, "generators": [7, 5]},
    "the received bits must be a whole number of n-bit groups",
)
err(
    "viterbi_decode",
    "odd_length_past_tail",
    {"bits": [0, 1, 1, 0, 1], "constraint_length": 3, "generators": [7, 5]},
    "five bits are two whole groups and one bit over, more than the tail",
)
err(
    "viterbi_decode",
    "shorter_than_tail",
    {"bits": [0, 1], "constraint_length": 3, "generators": [7, 5]},
    "terminated: one group is shorter than the K - 1 = 2 tail groups",
)


def ml_soft(llrs, k, gens, length, terminate=True):
    """The message maximizing sum (1 - 2c) L, exactly; None unless it is unique."""
    q = [Fraction(v) for v in llrs]
    scored = sorted(
        (
            -sum((1 - 2 * c) * v for c, v in zip(encode(m, k, gens, terminate), q, strict=True)),
            list(m),
        )
        for m in itertools.product([0, 1], repeat=length)
    )
    if len(scored) > 1 and scored[0][0] == scored[1][0]:
        return None
    return scored[0][1]


def noisy(c, rng, scale=2.0, spread=12):
    """LLRs around scale (1 - 2c), each moved by a multiple of 1/4 in -spread/4 .. spread/4."""
    return [scale * (1 - 2 * b) + rng.randint(-spread, spread) / 4 for b in c]


def soft_case(cid, llrs, k, gens, length, source, terminate=True):
    want = ml_soft(llrs, k, gens, length, terminate)
    assert want is not None, cid
    a = {"llrs": llrs, "constraint_length": k, "generators": gens}
    if not terminate:
        a["terminate"] = False
    cases.append(
        {
            "id": f"viterbi_decode_soft.{cid}",
            "op": "viterbi_decode_soft",
            "args": a,
            "expected": want,
            "tol": {"abs": 0, "rel": 0},
            "source": source,
        }
    )
    return want


srng = random.Random(908)
m = [1, 0, 1, 1, 0, 0, 1]
soft_case(
    "clean_7_5",
    [3.0 * (1 - 2 * b) for b in encode(m, 3, [7, 5])],
    3,
    [7, 5],
    7,
    "brute force over all 2^7 messages: LLRs of 3 (1 - 2c) for a clean code word",
)


def huge_case(cid, llrs, e, source):
    """LLRs times 2^e: the costs are linear in the LLRs, so the most likely message is the one
    brute force finds for the unscaled LLRs (ADR 0973)."""
    want = ml_soft(llrs, 3, [7, 5], len(llrs) // 2 - 2)
    assert want is not None, cid
    cases.append(
        {
            "id": f"viterbi_decode_soft.{cid}",
            "op": "viterbi_decode_soft",
            "args": {"llrs": [math.ldexp(v, e) for v in llrs], "constraint_length": 3,
                     "generators": [7, 5]},
            "expected": want,
            "tol": {"abs": 0, "rel": 0},
            "source": source,
        }
    )


assert ml_soft([1, -1, -1, 1, 1, -1], 3, [7, 5], 1) == [1]
huge_case("costs_past_the_doubles_by_hand", [1.0, -1.0, -1.0, 1.0, 1.0, -1.0], 1023,
          "by hand: message [1] encodes to 111011, cost 2a; [0] to 000000, cost 3a; a = 2^1023, "
          "whose costs pass the doubles (ADR 0973)")
hrng = random.Random(973)
c = encode([hrng.randrange(2) for _ in range(7)], 3, [7, 5])
while True:
    y = noisy(c, hrng)
    if ml_soft(y, 3, [7, 5], 7) is not None:
        break
huge_case("noisy_costs_past_the_doubles", y, 1020,
          "brute force over all 2^7 messages, exact correlation, on noisy LLRs 2 (1 - 2c) "
          "+- k/4, then times 2^1020: their path costs pass the doubles (ADR 0973)")

for i in range(3):
    c = encode([srng.randrange(2) for _ in range(7)], 3, [7, 5])
    while True:
        y = noisy(c, srng)
        if ml_soft(y, 3, [7, 5], 7) is not None:
            break
    soft_case(
        f"noisy_7_5_{i}",
        y,
        3,
        [7, 5],
        7,
        "brute force over all 2^7 messages, exact correlation: LLRs 2 (1 - 2c) "
        "plus quarters in -3 .. 3",
    )

# a case where the soft decision differs from hard decisions on the LLRs' signs: two small
# LLRs of the wrong sign outweighed by the confident ones
while True:
    c = encode([srng.randrange(2) for _ in range(6)], 3, [7, 5])
    y = noisy(c, srng, scale=1.0, spread=10)
    s = ml_soft(y, 3, [7, 5], 6)
    h = ml([1 if v < 0 else 0 for v in y], 3, [7, 5], 6)
    if s is not None and h is not None and s != h:
        break
soft_case(
    "soft_beats_hard_7_5",
    y,
    3,
    [7, 5],
    6,
    "brute force over all 2^6 messages: the soft answer differs from the hard-decision one",
)
c = encode([srng.randrange(2) for _ in range(5)], 3, [7, 5], terminate=False)
while True:
    y = noisy(c, srng)
    if ml_soft(y, 3, [7, 5], 5, terminate=False) is not None:
        break
soft_case(
    "unterminated_7_5",
    y,
    3,
    [7, 5],
    5,
    "brute force over all 2^5 messages, no tail",
    terminate=False,
)
c = encode([srng.randrange(2) for _ in range(10)], 7, [0o171, 0o133])
while True:
    y = noisy(c, srng, spread=14)
    if ml_soft(y, 7, [0o171, 0o133], 10) is not None:
        break
soft_case(
    "nasa_k7",
    y,
    7,
    [0o171, 0o133],
    10,
    "brute force over all 2^10 messages with the K = 7 (171, 133) code",
)
c = encode([srng.randrange(2) for _ in range(6)], 4, [0o13, 0o15, 0o17])
while True:
    y = noisy(c, srng)
    if ml_soft(y, 4, [0o13, 0o15, 0o17], 6) is not None:
        break
soft_case(
    "rate_third_k4",
    y,
    4,
    [0o13, 0o15, 0o17],
    6,
    "brute force over all 2^6 messages, rate 1/3",
)
y = [3.0 * (1 - 2 * b) for b in encode([1, 1, 0, 1], 3, [7, 5])]
y[1], y[6] = 0.0, -0.0
c = encode([srng.randrange(2) for _ in range(7)], 3, [7, 5], terminate=False)
while True:
    ys = noisy(c, srng, spread=16)
    if ml_soft(ys, 3, [7, 5], 7, terminate=False) is not None:
        break
soft_case(
    "unterminated_scaled_2_40",
    [v * 2.0**40 for v in ys],
    3,
    [7, 5],
    7,
    "brute force over all 2^7 messages, no tail, the LLRs times 2^40: path costs far above 1",
    terminate=False,
)
soft_case(
    "zero_llrs",
    y,
    3,
    [7, 5],
    4,
    "brute force: two LLRs of 0 (one of them -0) add nothing to any path",
)
soft_case(
    "huge_llrs",
    [1e300 * (1 - 2 * b) for b in encode([0, 1, 1], 3, [7, 5])],
    3,
    [7, 5],
    3,
    "brute force: LLRs of 1e300 (1 - 2c); the decoder's costs stay finite",
)
soft_case("empty", [1.0, -0.5, 0.25, 2.0], 3, [7, 5], 0, "brute force: the tail alone")

base = {"llrs": [1.0, -1.0], "constraint_length": 3, "generators": [7, 5]}
for cid, change, source in (
    ("llr_nan", {"llrs": [1.0, "nan", 1.0, 1.0]}, "an LLR must be finite"),
    ("llr_inf", {"llrs": ["-inf", 1.0, 1.0, 1.0]}, "an LLR must be finite"),
    ("constraint_length_one", {"constraint_length": 1, "generators": [1]}, "K must be at least 2"),
    ("constraint_length_17", {"constraint_length": 17}, "K above 16 is refused"),
    ("no_generators", {"generators": []}, "there must be at least one generator"),
    ("generator_too_wide", {"generators": [7, 8]}, "a generator must be below 2^K"),
    ("odd_length", {"llrs": [1.0, -1.0, 1.0, 1.0, 1.0]}, "a whole number of n-value groups"),
    ("shorter_than_tail", {}, "terminated: one group is shorter than the two tail groups"),
    (
        "llrs_before_constraint_length",
        {"llrs": ["nan"], "constraint_length": 1},
        "both bad: llrs first",
    ),
):
    err("viterbi_decode_soft", cid, {**base, **change}, source)

doc = {
    "schema": 1,
    "suite": "convolutional",
    "description": "Rate 1/n convolutional codes and hard- and soft-decision Viterbi decoding "
    "(conventions: Convolutional codes; ADRs 0907, 0908).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "convolutional.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(f"{out} is out of date: run python vectors/generators/convolutional.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
