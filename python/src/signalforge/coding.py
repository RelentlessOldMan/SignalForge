"""Channel coding: error-detecting codes (conventions: CRCs)."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._checks import count as _count
from .modulation import _bits

__all__ = ["crc"]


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
