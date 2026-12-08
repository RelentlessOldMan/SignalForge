"""Short-time Fourier transform and its inverse (ADR 0684)."""

from __future__ import annotations

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf


def _direct(
    x: NDArray[np.complex128], w: NDArray[np.float64], step: int, m: int
) -> NDArray[np.complex128]:
    """The defining sum, term by term, without an FFT."""
    n = w.size
    rows = []
    for s in range((x.size - n) // step + 1):
        seg = w * x[s * step : s * step + n]
        rows.append(
            [sum(seg[j] * np.exp(-2j * np.pi * k * j / m) for j in range(n)) for k in range(m)]
        )
    return np.asarray(rows, dtype=np.complex128)


def _matrix(length: int, w: NDArray[np.float64], step: int, m: int) -> NDArray[np.complex128]:
    """The STFT as one linear map from the samples to the stacked rows."""
    n = w.size
    count = (length - n) // step + 1
    a = np.zeros((count * m, length), dtype=np.complex128)
    for s in range(count):
        for k in range(m):
            for j in range(n):
                a[s * m + k, s * step + j] = w[j] * np.exp(-2j * np.pi * k * j / m)
    return a


def test_rows_by_hand() -> None:
    # segments [1,2] and [3,4]: sums 3 and 7, differences -1 and -1
    r = sf.stft([1.0, 2.0, 3.0, 4.0], 1.0, 2, noverlap=0, window="rectangular")
    assert r.values.tolist() == [[3, -1], [7, -1]]
    assert r.frequencies.tolist() == [0.0, -0.5]
    assert r.times.tolist() == [1.0, 3.0]
    assert (r.nperseg, r.noverlap, r.nfft, r.num_segments, r.sample_rate) == (2, 0, 2, 2, 1.0)


def test_matches_the_defining_sum() -> None:
    rng = np.random.default_rng(3)
    x = rng.standard_normal(37) + 1j * rng.standard_normal(37)
    r = sf.stft(x, 8.0, 10, noverlap=4, nfft=13)
    w = sf.window("hann", 10)
    np.testing.assert_allclose(r.values, _direct(x, w, 6, 13), rtol=0, atol=1e-12)
    assert r.values.shape == (5, 13)
    np.testing.assert_allclose(r.frequencies, sf.fft_frequencies(13, 8.0))
    np.testing.assert_allclose(r.times, (np.arange(5) * 6 + 5) / 8.0)


@pytest.mark.parametrize(
    ("window", "n", "noverlap", "nfft"),
    [
        ("hann", 16, None, None),
        ("hann", 15, 10, 20),
        ("rectangular", 8, 0, None),
        ("hamming", 12, 9, 16),
    ],
)
def test_inverse_recovers_every_weighted_sample(
    window: str, n: int, noverlap: int | None, nfft: int | None
) -> None:
    rng = np.random.default_rng(4)
    x = rng.standard_normal(61) + 1j * rng.standard_normal(61)
    r = sf.stft(x, 1.0, n, noverlap=noverlap, window=window, nfft=nfft)
    y = sf.istft(r.values, n, noverlap=noverlap, window=window)
    step = n - r.noverlap
    assert y.size == (r.num_segments - 1) * step + n
    w = sf.window(window, n)
    covered = np.zeros(y.size, dtype=bool)
    for s in range(r.num_segments):
        covered[s * step : s * step + n] |= w != 0
    np.testing.assert_allclose(y[covered], x[: y.size][covered], rtol=0, atol=1e-12)
    assert np.all(y[~covered] == 0)


def test_sample_zero_under_a_periodic_hann_is_zero() -> None:
    y = sf.istft(sf.stft(np.ones(8), 1.0, 4).values, 4)
    assert y[0] == 0
    np.testing.assert_allclose(y[1:].real, 1.0, rtol=0, atol=1e-15)


def test_modified_rows_give_the_least_squares_signal() -> None:
    rng = np.random.default_rng(5)
    rows = rng.standard_normal((4, 9)) + 1j * rng.standard_normal((4, 9))
    w = sf.window("hann", 7)
    a = _matrix(3 * 3 + 7, w, 3, 9)
    expected = np.linalg.pinv(a) @ rows.ravel()
    np.testing.assert_allclose(sf.istft(rows, 7, noverlap=4), expected, rtol=0, atol=1e-12)


def test_a_window_edge_whose_square_underflows_keeps_the_least_squares_value() -> None:
    # Kaiser at beta 700 has w[0] near 6.5e-303, whose square is 0 in doubles. A constant row
    # inverts to [c, 0, ...], and sample 0 lies in segment 0 alone, so it is w0*c / w0^2 = c/w0.
    w = sf.window("kaiser", 16, beta=700.0)
    rows = np.zeros((2, 16), dtype=np.complex128)
    rows[0, :] = 1e-300
    y = sf.istft(rows, 16, window="kaiser", beta=700.0)
    assert y[0] == pytest.approx(1e-300 / w[0], rel=1e-12, abs=0)


@pytest.mark.parametrize(
    "call",
    [
        lambda: sf.stft([1.0, 2.0], 1.0, 3),
        lambda: sf.stft([1.0, 2.0, 3.0], 1.0, 0),
        lambda: sf.stft([1.0, 2.0, 3.0], 1.0, 2, noverlap=2),
        lambda: sf.stft([1.0, 2.0, 3.0], 1.0, 2, nfft=1),
        lambda: sf.stft([1.0, 2.0, 3.0], 0.0, 2),
        lambda: sf.stft([[1.0, 2.0]], 1.0, 1),
        lambda: sf.stft([1.0, 2.0, 3.0], 1.0, 3, window="kaiser"),
        lambda: sf.istft(np.ones((2, 3)), 4),
        lambda: sf.istft(np.ones((0, 4)), 4),
        lambda: sf.istft(np.ones(4), 4),
        lambda: sf.istft(np.ones((2, 4)), 4, noverlap=4),
        lambda: sf.istft(np.ones((2, 4)), 0),
    ],
)
def test_bad_arguments(call: object) -> None:
    with pytest.raises(ValueError):
        call()  # type: ignore[operator]
