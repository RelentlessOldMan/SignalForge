"""Every public bool flag takes only True or False (a bool or NumPy bool), as C#'s ``bool``
does, and checks it before any other argument (ADR 0983)."""

from __future__ import annotations

import inspect
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def _flagged() -> list[tuple[str, str]]:
    out = []
    for name in sorted(dir(sf)):
        f = getattr(sf, name)
        if name.startswith("_") or not inspect.isfunction(f):
            continue
        for p in inspect.signature(f).parameters.values():
            if p.annotation == "bool":
                out.append((name, p.name))
    return out


FLAGS = _flagged()


def _call(f: Callable[..., Any], flag: str, value: object) -> object:
    args: list[object] = []
    kwargs: dict[str, object] = {}
    for p in inspect.signature(f).parameters.values():
        if p.name == flag:
            kwargs[p.name] = value
        elif p.default is inspect.Parameter.empty:
            if p.kind is inspect.Parameter.KEYWORD_ONLY:
                kwargs[p.name] = None
            else:
                args.append(None)
    return f(*args, **kwargs)


def test_flags_are_found() -> None:
    assert ("tone", "complex") in FLAGS and ("crc", "reflect_in") in FLAGS
    assert len(FLAGS) > 40


@pytest.mark.parametrize(("name", "flag"), FLAGS)
@pytest.mark.parametrize("bad", ["yes", "", 1, 0, 1.0, None, [True], np.array(True), 1j])
def test_flags_refuse_anything_but_a_bool(name: str, flag: str, bad: object) -> None:
    with pytest.raises(ValueError, match=f"{flag} must be True or False"):
        _call(getattr(sf, name), flag, bad)


def test_numpy_bools_are_flags() -> None:
    no, yes = np.False_, np.True_
    assert sf.tone(1.0, 2, 0.0, complex=no).dtype == np.float64  # type: ignore[arg-type]
    assert sf.tone(1.0, 2, 0.0, complex=yes).dtype == np.complex128  # type: ignore[arg-type]
    np.testing.assert_array_equal(
        sf.fft_frequencies(4, 1.0, shifted=np.True_),  # type: ignore[arg-type]
        sf.fft_frequencies(4, 1.0, shifted=True),
    )
