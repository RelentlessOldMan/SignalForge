"""Channel coding: error-detecting codes and convolutional codes (conventions: CRCs,
Convolutional codes)."""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._checks import count as _count
from ._checks import flag, reals
from .modulation import _bits
from .waveforms import _poly

__all__ = ["convolutional_encode", "crc", "viterbi_decode", "viterbi_decode_soft"]


def _below(value: int, width: int, what: str) -> int:
    v = _count(value, what)
    if v >> width:
        raise ValueError(f"{what} must be below 2^width")
    return v


def crc(
    bits: ArrayLike,
    width: int,
    poly: int,
    *,
    init: int = 0,
    reflect_in: bool = False,
    reflect_out: bool = False,
    xor_out: int = 0,
) -> NDArray[np.uint8]:
    """The CRC of a bit string in the Rocksoft model, as ``width`` bits, MSB first (conventions:
    CRCs; ADR 0906). ``poly`` is the generator polynomial without its ``x^width`` term; ``init``
    is the register's starting value, ``reflect_in`` reverses each byte's bits (the input must
    then be whole bytes), ``reflect_out`` reverses the register, and ``xor_out`` is XORed last."""
    reflect_in = flag(reflect_in, "reflect_in")
    reflect_out = flag(reflect_out, "reflect_out")
    b = _bits(bits)
    w = _count(width, "width")
    if not 1 <= w <= 64:
        raise ValueError("width must be in 1 .. 64")
    p = _below(poly, w, "poly")
    reg = _below(init, w, "init")
    x = _below(xor_out, w, "xor_out")
    if reflect_in:
        if b.size % 8:
            raise ValueError("reflect_in needs whole bytes: a multiple of 8 bits")
        b = b.reshape(-1, 8)[:, ::-1].reshape(-1)
    top, mask = w - 1, (1 << w) - 1
    for bit in b.tolist():
        if (reg >> top) ^ bit:
            reg = ((reg << 1) & mask) ^ p
        else:
            reg = (reg << 1) & mask
    if reflect_out:
        reg = int(format(reg, f"0{w}b")[::-1], 2)
    reg ^= x
    return np.array([(reg >> (top - i)) & 1 for i in range(w)], dtype=np.uint8)


def _code(
    bits: ArrayLike, constraint_length: int, generators: Sequence[int]
) -> tuple[NDArray[np.uint8], int, list[int]]:
    b = _bits(bits)
    k = _count(constraint_length, "constraint_length")
    if not 2 <= k <= 16:
        raise ValueError("constraint_length must be in 2 .. 16")
    if isinstance(generators, str | bytes) or not isinstance(generators, Sequence | np.ndarray):
        raise ValueError("generators must be a sequence of integers")
    gens = [_count(g, "generators") for g in generators]
    if not gens:
        raise ValueError("generators must not be empty")
    if any(not 0 < g < 1 << k for g in gens):
        raise ValueError("generators must each be in 1 .. 2^constraint_length - 1")
    return b, k, gens


def _outputs(k: int, gens: list[int]) -> NDArray[np.uint8]:
    """The n code bits of every register value r = (input << (K - 1)) | state."""
    r = np.arange(1 << k)
    return np.array(
        [[bin(int(v) & g).count("1") & 1 for g in gens] for v in r], dtype=np.uint8
    ).reshape(1 << k, len(gens))


def convolutional_encode(
    bits: ArrayLike, constraint_length: int, generators: Sequence[int], *, terminate: bool = True
) -> NDArray[np.uint8]:
    """A rate 1/n feedforward convolutional code (conventions: Convolutional codes; ADR 0907).
    Generator ``g``'s bit ``K - 1 - d`` taps the input ``d`` steps back; the ``n`` code bits of
    each input bit come out in the order of ``generators``. With ``terminate``, ``K - 1`` zeros
    follow the message, returning the encoder to state 0."""
    terminate = flag(terminate, "terminate")
    b, k, gens = _code(bits, constraint_length, generators)
    if terminate:
        b = np.concatenate([b, np.zeros(k - 1, dtype=np.uint8)])
    table = _outputs(k, gens)
    out = np.empty((b.size, len(gens)), dtype=np.uint8)
    state = 0
    for t, bit in enumerate(b.tolist()):
        r = (bit << (k - 1)) | state
        out[t] = table[r]
        state = r >> 1
    return out.reshape(-1)


def _length(size: int, k: int, n: int, terminate: bool, what: str) -> int:
    if size % n:
        raise ValueError(f"{what} must be a whole number of groups of len(generators)")
    steps = size // n
    if terminate and steps < k - 1:
        raise ValueError(f"{what} must hold at least the K - 1 tail groups when terminated")
    return steps


def _trellis(
    k: int,
    steps: int,
    branch: Callable[[int], NDArray[Any]],
    inf: Any,
    terminate: bool,
) -> NDArray[np.uint8]:
    """The Viterbi search: ``branch(t)`` is the cost of every register value at step ``t``."""
    ns = 1 << (k - 1)
    s = np.arange(ns)
    s0 = (s << 1) & (ns - 1)  # predecessor with low bit 0; s0 | 1 is the other
    r0 = ((s >> (k - 2)) << (k - 1)) | s0  # the register entering s from s0
    metric = np.full(ns, inf)
    metric[0] = 0
    choice = np.empty((steps, ns), dtype=np.bool_)
    for t in range(steps):
        dist = branch(t)
        m0 = metric[s0] + dist[r0]
        m1 = metric[s0 | 1] + dist[r0 | 1]
        choice[t] = m1 < m0
        metric = np.minimum(np.where(choice[t], m1, m0), inf)
    state = 0 if terminate else int(np.argmin(metric))
    out = np.empty(steps, dtype=np.uint8)
    for t in range(steps - 1, -1, -1):
        out[t] = state >> (k - 2)
        state = int(s0[state] | choice[t, state])
    return out[: steps - (k - 1)] if terminate else out


def viterbi_decode(
    bits: ArrayLike, constraint_length: int, generators: Sequence[int], *, terminate: bool = True
) -> NDArray[np.uint8]:
    """Hard-decision Viterbi decoding of :func:`convolutional_encode`'s code: the message whose
    code word is at the least Hamming distance from ``bits`` (conventions: Convolutional codes;
    ADR 0907). The path starts in state 0, and ends there with ``terminate`` (whose ``K - 1`` tail
    bits are dropped). Ties keep the predecessor state with the 0 low bit, and an unterminated
    end the lowest state."""
    terminate = flag(terminate, "terminate")
    b, k, gens = _code(bits, constraint_length, generators)
    n = len(gens)
    steps = _length(b.size, k, n, terminate, "bits")
    table = _outputs(k, gens).astype(np.int64)
    y = b.reshape(steps, n).astype(np.int64)
    return _trellis(
        k, steps, lambda t: np.abs(table - y[t]).sum(axis=1), np.int64(1) << 40, terminate
    )


def viterbi_decode_soft(
    llrs: ArrayLike, constraint_length: int, generators: Sequence[int], *, terminate: bool = True
) -> NDArray[np.uint8]:
    """Soft-decision Viterbi decoding of :func:`convolutional_encode`'s code from LLRs, positive
    for bit 0 as the demappers give them (conventions: Convolutional codes; ADR 0908). The branch
    cost is the sum of ``|L|`` over the code bits that disagree with the sign of ``L``, added in
    the order of ``generators``; the least-cost path maximizes the correlation of the code word,
    mapped ``1 - 2c``, with the LLRs. Paths and ties as :func:`viterbi_decode`."""
    terminate = flag(terminate, "terminate")
    a = reals(llrs, "llrs")
    if a.ndim != 1:
        raise ValueError("llrs must be one-dimensional")
    if not np.isfinite(a).all():
        raise ValueError("llrs must be finite")
    _, k, gens = _code([], constraint_length, generators)
    n = len(gens)
    steps = _length(a.size, k, n, terminate, "llrs")
    table = _outputs(k, gens)
    y = a.reshape(steps, n)
    hard = (y < 0).astype(np.uint8)
    mag = np.abs(y)
    if a.size and mag.max() > 0:
        # every path cost is below len * 2^e, 2^e above the largest |L|: scaled to stay below
        # 2^1023, so no cost passes the doubles; exact but in the subnormals (ADR 0973)
        shift = math.frexp(float(mag.max()))[1] + a.size.bit_length() - 1023
        if shift > 0:
            mag = np.ldexp(mag, -shift)

    def branch(t: int) -> NDArray[np.float64]:
        d = np.zeros(1 << k)
        for j in range(n):
            d = d + np.where(table[:, j] != hard[t, j], mag[t, j], 0.0)
        return d

    return _trellis(k, steps, branch, np.inf, terminate)


def _pattern(pattern: ArrayLike) -> NDArray[np.bool_]:
    p = np.asarray(pattern)
    if p.ndim != 1:
        raise ValueError("pattern must be one-dimensional")
    if not np.all((p == 0) | (p == 1)):
        raise ValueError("pattern must be 0 or 1")
    if not p.any():
        raise ValueError("pattern must keep at least one position")
    return p.astype(bool)


def puncture(bits: ArrayLike, pattern: ArrayLike) -> NDArray[np.uint8]:
    """The code bits that ``pattern`` keeps: bit ``i`` where ``pattern[i mod P]`` is 1, ``P`` the
    pattern's length (conventions: Puncturing; ADR 0910). The bits need not fill whole periods.
    ``pattern`` holds 0 or 1 and keeps at least one position."""
    b = _bits(bits)
    p = _pattern(pattern)
    return b[np.resize(p, b.size)]


def depuncture(llrs: ArrayLike, pattern: ArrayLike, length: int) -> NDArray[np.float64]:
    """The inverse placement of :func:`puncture` for a receiver (conventions: Puncturing;
    ADR 0910): ``length`` values, the positions ``pattern`` keeps filled with ``llrs`` in order
    and the punctured ones 0.0, an erasure that :func:`viterbi_decode_soft` counts as no
    information. ``llrs`` must have one value per kept position; the values are not checked."""
    a = reals(llrs, "llrs")
    if a.ndim != 1:
        raise ValueError("llrs must be one-dimensional")
    p = _pattern(pattern)
    n = _count(length, "length")
    keep = np.resize(p, n)
    kept = int(keep.sum())
    if a.size != kept:
        raise ValueError(f"llrs must have {kept} values, one per kept position")
    out = np.zeros(n)
    out[keep] = a
    return out


def _blocks(values: ArrayLike, rows: int, columns: int) -> tuple[NDArray[Any], int, int]:
    a = np.asarray(values)
    if a.ndim != 1:
        raise ValueError("values must be one-dimensional")
    r = _count(rows, "rows")
    if r < 1:
        raise ValueError("rows must be at least 1")
    c = _count(columns, "columns")
    if c < 1:
        raise ValueError("columns must be at least 1")
    if a.size % (r * c):
        raise ValueError("values must be a whole number of blocks of rows * columns")
    return a, r, c


def block_interleave(values: ArrayLike, rows: int, columns: int) -> NDArray[Any]:
    """Block interleaving (conventions: Block interleaving; ADR 0911): each block of
    ``rows * columns`` values is written into a ``rows`` x ``columns`` array row by row and read
    out column by column, ``out[c * rows + r] = in[r * columns + c]`` within the block. The length
    must be a whole number of blocks; any 1-D array, its dtype kept."""
    a, r, c = _blocks(values, rows, columns)
    if a.size == 0:  # no blocks: an R x C block may be too big to shape (ADR 0982)
        return a.copy()
    return a.reshape(-1, r, c).transpose(0, 2, 1).flatten()


def block_deinterleave(values: ArrayLike, rows: int, columns: int) -> NDArray[Any]:
    """The inverse of :func:`block_interleave` with the same ``rows`` and ``columns``
    (conventions: Block interleaving; ADR 0911), which is :func:`block_interleave` with the two
    swapped."""
    a, r, c = _blocks(values, rows, columns)
    if a.size == 0:  # no blocks: an R x C block may be too big to shape (ADR 0982)
        return a.copy()
    return a.reshape(-1, c, r).transpose(0, 2, 1).flatten()


def _scrambler(bits: ArrayLike, poly: int, seed: int) -> tuple[NDArray[np.uint8], int, int, int]:
    b = _bits(bits)
    p = _poly(poly, "poly", 62)
    m = p.bit_length() - 1
    s = _count(seed, "seed")
    if s >= 1 << m:
        raise ValueError("seed must be in 0 .. 2^m - 1")
    return b, p >> 1, (1 << m) - 1, s


def scramble(bits: ArrayLike, poly: int, *, seed: int = 0) -> NDArray[np.uint8]:
    """The self-synchronizing (multiplicative) scrambler of ``1 + sum g_i x^i`` of degree ``m``
    (conventions: Scramblers; ADR 0912): ``y[t] = x[t] XOR (XOR over g_i = 1 of y[t - i])``.
    ``poly`` holds ``g_i`` in bit ``i``, bit 0 set, ``1 <= m <= 62``. ``seed`` holds the ``m``
    outputs before the stream, ``y[-m]`` in its most significant position, in
    ``0 .. 2^m - 1``. An additive scrambler is ``bits ^ lfsr_sequence(...)``."""
    b, taps, full, state = _scrambler(bits, poly, seed)
    out = np.empty(b.size, dtype=np.uint8)
    # state holds the last m outputs, y[t - i] in bit i - 1
    for t in range(b.size):
        y = int(b[t]) ^ (bin(state & taps).count("1") & 1)
        out[t] = y
        state = ((state << 1) | y) & full
    return out


def descramble(bits: ArrayLike, poly: int, *, seed: int = 0) -> NDArray[np.uint8]:
    """The inverse of :func:`scramble` (conventions: Scramblers; ADR 0912):
    ``x[t] = y[t] XOR (XOR over g_i = 1 of y[t - i])``, ``seed`` as for :func:`scramble`. The
    output is right from bit ``m`` on whatever the seed, and one wrong input bit makes one wrong
    output bit per term of the polynomial."""
    b, taps, full, state = _scrambler(bits, poly, seed)
    out = np.empty(b.size, dtype=np.uint8)
    for t in range(b.size):
        y = int(b[t])
        out[t] = y ^ (bin(state & taps).count("1") & 1)
        state = ((state << 1) | y) & full
    return out


def _hamming(
    bits: ArrayLike, parity_bits: int, coded: bool, extended: bool = False
) -> tuple[NDArray[np.uint8], int, NDArray[np.uint8], NDArray[np.intp]]:
    b = _bits(bits)
    r = _count(parity_bits, "parity_bits")
    if not 2 <= r <= 16:
        raise ValueError("parity_bits must be in 2 .. 16")
    n = (1 << r) - 1
    size = n + extended if coded else n - r
    if b.size % size:
        raise ValueError(f"bits must be a whole number of blocks of {size}")
    position = np.arange(1, n + 1)
    # check[j, i] = bit j of position i + 1; the data sit where the position is not a power of two
    check = ((position >> np.arange(r)[:, None]) & 1).astype(np.uint8)
    return b.reshape(-1, size), n, check, np.flatnonzero(position & (position - 1))


def hamming_encode(bits: ArrayLike, parity_bits: int) -> NDArray[np.uint8]:
    """The (2^r - 1, 2^r - 1 - r) Hamming code, ``r = parity_bits`` in 2 .. 16, in Hamming's
    positional form (conventions: Hamming codes; ADR 0914): in each block of ``n = 2^r - 1``
    positions numbered from 1, the data fill the positions that are not powers of two, in order, and
    parity bit ``2^j`` makes the XOR over the positions with bit ``j`` set zero. ``bits`` is a whole
    number of blocks of ``n - r``."""
    data, n, check, where = _hamming(bits, parity_bits, False)
    out = np.zeros((data.shape[0], n), dtype=np.uint8)
    out[:, where] = data
    parity = (out.astype(np.int64) @ check.T.astype(np.int64)) % 2
    out[:, (1 << np.arange(check.shape[0])) - 1] = parity
    return out.ravel()


def hamming_decode(bits: ArrayLike, parity_bits: int) -> NDArray[np.uint8]:
    """The data bits of :func:`hamming_encode`'s blocks (conventions: Hamming codes; ADR 0914),
    after correcting one error per block: the syndrome, the XOR of the positions holding a 1, is the
    position in error, 0 for none. Two or more errors in a block decode to a wrong codeword."""
    words, _, check, where = _hamming(bits, parity_bits, True)
    bit = (words.astype(np.int64) @ check.T.astype(np.int64)) % 2
    syndrome = bit @ (1 << np.arange(check.shape[0]))
    rows = np.flatnonzero(syndrome)
    words[rows, syndrome[rows] - 1] ^= 1
    return words[:, where].ravel()


@dataclass(frozen=True, eq=False)
class ExtendedHammingDecoding:
    """The data bits of :func:`extended_hamming_decode` and each block's status (conventions:
    Extended Hamming codes; ADR 0917): 0 no error found, 1 one error corrected, 2 an even number
    of errors found and the block's data left as received."""

    bits: NDArray[np.uint8]
    status: NDArray[np.uint8]


def extended_hamming_encode(bits: ArrayLike, parity_bits: int) -> NDArray[np.uint8]:
    """The (2^r, 2^r - 1 - r) extended Hamming code, ``r = parity_bits`` in 2 .. 16 (conventions:
    Extended Hamming codes; ADR 0917): each block is :func:`hamming_encode`'s block followed by one
    bit that makes the XOR of all ``2^r`` bits zero. ``bits`` is a whole number of blocks of
    ``2^r - 1 - r``."""
    data, n, _, _ = _hamming(bits, parity_bits, False)
    out = np.zeros((data.shape[0], n + 1), dtype=np.uint8)
    out[:, :n] = hamming_encode(data.ravel(), parity_bits).reshape(-1, n)
    out[:, n] = out[:, :n].sum(axis=1) % 2
    return out.ravel()


def extended_hamming_decode(bits: ArrayLike, parity_bits: int) -> ExtendedHammingDecoding:
    """Single-error correction, double-error detection on :func:`extended_hamming_encode`'s
    blocks (conventions: Extended Hamming codes; ADR 0917). With ``s`` the syndrome of the first
    ``2^r - 1`` bits and ``p`` the XOR of all ``2^r``: ``p = 1`` flips position ``s`` (the overall
    bit when ``s = 0``), status 1; ``p = 0``, ``s != 0`` changes nothing, status 2; otherwise
    status 0."""
    words, n, check, where = _hamming(bits, parity_bits, True, True)
    bit = (words[:, :n].astype(np.int64) @ check.T.astype(np.int64)) % 2
    syndrome = bit @ (1 << np.arange(check.shape[0]))
    odd = words.sum(axis=1) % 2 == 1
    rows = np.flatnonzero(odd & (syndrome > 0))
    words[rows, syndrome[rows] - 1] ^= 1
    status = np.where(odd, 1, np.where(syndrome > 0, 2, 0)).astype(np.uint8)
    return ExtendedHammingDecoding(words[:, where].ravel(), status)


def _commutate(values: ArrayLike, branches: int, delay: int, forward: bool) -> NDArray[Any]:
    a = np.asarray(values)
    if a.ndim != 1:
        raise ValueError("values must be one-dimensional")
    b = _count(branches, "branches")
    if b < 1:
        raise ValueError("branches must be at least 1")
    m = _count(delay, "delay")
    step = m * b  # Python ints: B and M may be any size (ADR 0972)
    if step == 0:
        return a.copy()
    i = np.arange(a.size)
    out = np.zeros_like(a)
    if step >= a.size:  # every branch with a cell reaches before the start
        ok = (i % b == (0 if forward else b - 1)) if b <= a.size else (i == 0) & forward
        out[ok] = a[ok]
        return out
    branch = i % b
    # branch i holds i*M cells going in and (B - 1 - i)*M coming out; each cell is B values long;
    # here B <= M*B < len, so the product fits int64
    source = i - (branch if forward else b - 1 - branch) * step
    ok = source >= 0
    out[ok] = a[source[ok]]
    return out


def convolutional_interleave(values: ArrayLike, branches: int, delay: int) -> NDArray[Any]:
    """The Forney convolutional interleaver (conventions: Convolutional interleaving; ADR 0915):
    value ``t`` goes to branch ``i = t mod B``, a FIFO of ``i*M`` cells starting at zero, so
    ``out[t] = in[t - i*M*B]``, zero before the start. ``branches`` ``B`` at least 1, ``delay``
    ``M`` at least 0. Any 1-D array; the dtype is kept and the length is unchanged."""
    return _commutate(values, branches, delay, True)


def convolutional_deinterleave(values: ArrayLike, branches: int, delay: int) -> NDArray[Any]:
    """The inverse of :func:`convolutional_interleave` with the same ``B`` and ``M`` (conventions:
    Convolutional interleaving; ADR 0915): branch ``i`` holds ``(B - 1 - i)*M`` cells. The pair
    delays every value by ``(B - 1)*M*B``; append that many fill values to flush the tail."""
    return _commutate(values, branches, delay, False)
