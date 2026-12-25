"""Waveform generators: tones, multitones, chirps, oscillators (naive, band-limited, PolyBLEP,
DPW, BLIT, hard-synced, phase distortion, feedback FM, wavetable, supersaw), pulse trains, ADSR
envelopes, PRBS, LFSR sequences, Gold, Barker and Zadoff-Chu codes. Definitions in
docs/conventions.md."""

from __future__ import annotations

import math
import operator

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._checks import count as _count
from ._checks import flag, positive, real, reals

#: ITU-T O.150 PRBS polynomials ``x^m + x^k + 1`` as ``order -> k``.
PRBS_TAPS: dict[int, int] = {7: 6, 9: 5, 11: 9, 15: 14, 20: 3, 23: 18, 31: 28}


def tone(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
    *,
    complex: bool = True,
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """``amplitude * exp(j(2*pi*f*n/fs + phase))``, or ``amplitude * cos(...)`` when not complex.

    ``amplitude`` is the peak amplitude and ``phase`` is in radians.
    """
    complex = flag(complex, "complex")
    sample_rate = positive(sample_rate, "sample_rate")
    num_samples = _count(num_samples, "num_samples")
    frequency, amplitude = real(frequency, "frequency"), real(amplitude, "amplitude")
    phase = real(phase, "phase")
    # The exact remainder first (ADR 0667): n/fs overflows at a subnormal rate, f/fs past 2^1023
    nu = math.fmod(frequency, sample_rate) / sample_rate
    arg = 2.0 * np.pi * nu * np.arange(num_samples) + phase
    if complex:
        return _parts(amplitude * np.cos(arg), amplitude * np.sin(arg))
    return np.asarray(amplitude * np.cos(arg), dtype=np.float64)


def _parts(re: NDArray[np.float64], im: NDArray[np.float64]) -> NDArray[np.complex128]:
    """``re + j im`` part by part; ``1j * im`` turns an imaginary ``-0`` into ``+0`` (ADR 0980)."""
    out = np.empty(re.shape, np.complex128)
    out.real, out.imag = re, im
    return out


def _finite_vector(v: ArrayLike, what: str) -> NDArray[np.float64]:
    a = np.asarray(v)
    if a.ndim != 1:
        raise ValueError(f"{what} must be a 1-D real array")
    a = reals(a, what)
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{what} must be finite")
    return a


def multitone(
    sample_rate: float,
    num_samples: int,
    frequencies: ArrayLike,
    amplitudes: ArrayLike | None = None,
    phases: ArrayLike | None = None,
    *,
    complex: bool = True,
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The sum of one :func:`tone` per frequency (conventions: Tones, Multitone)."""
    complex = flag(complex, "complex")
    f = _finite_vector(frequencies, "frequencies")
    if f.size == 0:
        raise ValueError("frequencies needs at least one value")
    a = np.ones(f.size) if amplitudes is None else _finite_vector(amplitudes, "amplitudes")
    p = np.zeros(f.size) if phases is None else _finite_vector(phases, "phases")
    if a.size != f.size or p.size != f.size:
        raise ValueError("amplitudes and phases need one value per frequency")
    out = tone(sample_rate, num_samples, f[0], a[0], p[0], complex=complex)
    with np.errstate(over="ignore", invalid="ignore"):  # past the doubles: again below
        for k in range(1, f.size):
            out = out + tone(sample_rate, num_samples, f[k], a[k], p[k], complex=complex)
    bad = ~np.isfinite(out)
    if bad.any():  # those samples summed again at 2^-b, 2^b above the tone count (ADR 0977)
        b = f.size.bit_length()
        part = np.zeros(int(bad.sum()), out.dtype)
        for k in range(f.size):
            t = tone(sample_rate, num_samples, f[k], a[k], p[k], complex=complex)[bad]
            part = part + (
                _parts(np.ldexp(t.real, -b), np.ldexp(t.imag, -b)) if complex else np.ldexp(t, -b)
            )
        with np.errstate(over="ignore"):
            out[bad] = (
                _parts(np.ldexp(part.real, b), np.ldexp(part.imag, b))
                if complex
                else np.ldexp(part, b)
            )
        if not np.isfinite(out).all():
            raise ValueError("the sum of the tones is past the doubles")
    return out


def newman_phases(count: int) -> NDArray[np.float64]:
    """Newman's low-crest-factor phases ``pi * k**2 / count`` for ``k = 0 .. count - 1``."""
    n = _count(count, "count")
    if n < 1:
        raise ValueError("count must be at least 1")
    k = np.arange(n, dtype=np.float64)
    return np.asarray(np.pi * (k * k) / n, dtype=np.float64)  # grouped as in C# (ADR 0981)


def chirp(
    sample_rate: float,
    num_samples: int,
    start: float,
    stop: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
    *,
    complex: bool = True,
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Linear chirp from ``start`` Hz at the first sample to ``stop`` Hz at ``num_samples/fs``
    (conventions: Tones, Linear chirp)."""
    complex = flag(complex, "complex")
    fs = real(sample_rate, "sample_rate")
    if fs <= 0:
        raise ValueError("sample_rate must be positive")
    n = _count(num_samples, "num_samples")
    f0, f1 = real(start, "start"), real(stop, "stop")
    amp, ph = real(amplitude, "amplitude"), real(phase, "phase")
    # in cycles per sample, f/fs first: n/fs overflows at a subnormal rate
    k = np.arange(n, dtype=np.float64)
    nu0, nu1 = f0 / fs, f1 / fs
    with np.errstate(over="ignore", invalid="ignore"):
        arg = 2.0 * np.pi * (nu0 * k + (nu1 - nu0) * (k * k) / (2 * n)) + ph
    # a phase past the doubles would give NaN samples (ADR 0866)
    if not np.isfinite(arg).all():
        raise ValueError("the phase is past the doubles")
    if complex:
        return _parts(amp * np.cos(arg), amp * np.sin(arg))
    return np.asarray(amp * np.cos(arg), dtype=np.float64)


def _integer(value: int, what: str) -> int:
    if isinstance(value, bool | np.bool_):
        raise ValueError(f"{what} must be an integer")
    try:
        return operator.index(value)
    except TypeError:
        raise ValueError(f"{what} must be an integer") from None


def pulse_train(
    num_samples: int, period: int, width: int, amplitude: float = 1.0, delay: int = 0
) -> NDArray[np.float64]:
    """Rectangular pulses, in whole samples: ``amplitude`` where ``(n - delay) mod period < width``
    (conventions: Tones, Pulse train)."""
    n = _count(num_samples, "num_samples")
    p = _count(period, "period")
    w = _count(width, "width")
    d = _integer(delay, "delay")
    amp = real(amplitude, "amplitude")
    if p < 1:
        raise ValueError("period must be at least 1")
    if w > p:
        raise ValueError("width must be at most period")
    # the phase of sample 0 in Python ints, so a delay or period past int64 neither wraps nor
    # overflows: (n - d) mod p = (n + s) mod p with s = (-d) mod p in [0, p)
    s = (-d) % p
    i = np.arange(n, dtype=np.int64)
    if p <= 1 << 62:
        on = (i + s) % p < w  # i + s stays below 2^63
    else:
        # fewer than p samples, so (i + s) mod p wraps at most once, at i = p - s
        k = p - s
        on = (i < max(w - s, 0)) | ((i >= min(k, n)) & (i < min(k + w, n)))
    return np.where(on, amp, 0.0).astype(np.float64)


def _cycle(
    sample_rate: float, num_samples: int, frequency: float, amplitude: float, phase: float
) -> tuple[NDArray[np.float64], float]:
    """The phase in cycles, ``u = t - floor(t)``, and the checked amplitude."""
    fs = real(sample_rate, "sample_rate")
    if not fs > 0:
        raise ValueError("sample_rate must be positive and finite")
    size = _count(num_samples, "num_samples")
    f = real(frequency, "frequency")
    amp = real(amplitude, "amplitude")
    p = real(phase, "phase")
    # The exact remainder first (ADR 0668): n/fs overflows at a subnormal rate, and f/fs, or
    # (f/fs)·n, past 2^1023; u only needs the fraction
    t = (math.fmod(f, fs) / fs) * np.arange(size, dtype=np.float64) + p
    return t - np.floor(t), amp


def sawtooth(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Naive sawtooth ``A(2u - 1)``, ``phase`` in cycles (conventions: Oscillators; ADR 0305)."""
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    y: NDArray[np.float64] = amp * (2 * u - 1)
    return y


def square(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    duty: float = 0.5,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Naive square, ``A`` for the first ``duty`` of each cycle and ``-A`` after, ``phase`` in
    cycles (conventions: Oscillators; ADR 0305)."""
    d = real(duty, "duty")
    if not 0 <= d <= 1:
        raise ValueError("duty must be in [0, 1]")
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    return np.where(u < d, amp, -amp).astype(np.float64)


def triangle(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Naive triangle ``A(4|u - 1/2| - 1)``, peaking at the start of each cycle, ``phase`` in
    cycles (conventions: Oscillators; ADR 0305)."""
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    y: NDArray[np.float64] = amp * (4 * np.abs(u - 0.5) - 1)
    return y


def fm_tone(
    sample_rate: float,
    num_samples: int,
    carrier: float,
    modulator: float,
    index: float,
    amplitude: float = 1.0,
) -> NDArray[np.float64]:
    """Two-operator FM, ``A cos(2 pi fc n/fs + I sin(2 pi fm n/fs))`` (conventions: FM tone;
    ADR 0306)."""
    fs = real(sample_rate, "sample_rate")
    if not fs > 0:
        raise ValueError("sample_rate must be positive and finite")
    size = _count(num_samples, "num_samples")
    fc = real(carrier, "carrier")
    fm = real(modulator, "modulator")
    i = real(index, "index")
    amp = real(amplitude, "amplitude")
    k = np.arange(size)  # the exact remainders first (ADR 0667): n/fs and f/fs can overflow
    nc, nm = math.fmod(fc, fs) / fs, math.fmod(fm, fs) / fs
    y: NDArray[np.float64] = amp * np.cos(2.0 * np.pi * nc * k + i * np.sin(2.0 * np.pi * nm * k))
    return y


def bandlimited_sawtooth(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Sawtooth from its Fourier series up to the Nyquist frequency, ``phase`` in cycles
    (conventions: Band-limited sawtooth; ADR 0307)."""
    f = real(frequency, "frequency")
    if f == 0:
        raise ValueError("frequency must not be 0")
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    acc = np.zeros(u.size)
    for k in range(1, _top_harmonic(sample_rate, f) + 1):
        acc += np.sin((2 * np.pi * k) * u) / k
    y: NDArray[np.float64] = ((-2 * amp) / np.pi) * acc
    return y


_MAX_HARMONICS = 2**20


def _top_harmonic(sample_rate: float, frequency: float) -> int:
    """The largest ``k >= 0`` with ``k |f| < fs/2``, tested in floating point."""
    half = 0.5 * float(sample_rate)
    af = abs(frequency)
    # K past 2^20 ran for ever, or overflowed int() (ADR 0868); the product may overflow to inf
    if (_MAX_HARMONICS + 1) * af < half:
        raise ValueError("frequency is too low: over 2^20 harmonics below Nyquist")
    top = int(half / af)
    while (top + 1) * af < half:
        top += 1
    while top > 0 and top * af >= half:
        top -= 1
    return top


def _nonzero_frequency(frequency: float) -> float:
    f = real(frequency, "frequency")
    if f == 0:
        raise ValueError("frequency must not be 0")
    return f


def bandlimited_square(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Square at duty 1/2 from its odd harmonics up to the Nyquist frequency, ``phase`` in
    cycles (conventions: Band-limited square and triangle; ADR 0309)."""
    f = _nonzero_frequency(frequency)
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    acc = np.zeros(u.size)
    for k in range(1, _top_harmonic(sample_rate, f) + 1, 2):
        acc += np.sin((2 * np.pi * k) * u) / k
    y: NDArray[np.float64] = ((4 * amp) / np.pi) * acc
    return y


def bandlimited_triangle(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Triangle from its odd harmonics up to the Nyquist frequency, peaking at the start of
    each cycle, ``phase`` in cycles (conventions: Band-limited square and triangle; ADR 0309)."""
    f = _nonzero_frequency(frequency)
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    acc = np.zeros(u.size)
    for k in range(1, _top_harmonic(sample_rate, f) + 1, 2):
        acc += np.cos((2 * np.pi * k) * u) / (k * k)
    y: NDArray[np.float64] = ((8 * amp) / (np.pi * np.pi)) * acc
    return y


def hard_sync_sawtooth(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    sync_frequency: float,
    amplitude: float = 1.0,
) -> NDArray[np.float64]:
    """Naive sawtooth at ``frequency`` restarted each time a master at ``sync_frequency``
    starts a cycle (conventions: Hard-synced sawtooth; ADR 0315)."""
    m, amp = _cycle(sample_rate, num_samples, sync_frequency, amplitude, 0.0)
    fm = real(sync_frequency, "sync_frequency")
    if not fm > 0:
        raise ValueError("sync_frequency must be positive")
    ratio = real(frequency, "frequency") / fm  # not the raw argument: float32 (ADR 0979)
    # past the doubles it gave NaN samples (ADR 0869)
    if math.isinf(ratio):
        raise ValueError("frequency/sync_frequency is past the doubles")
    s = ratio * m
    y: NDArray[np.float64] = amp * (2 * (s - np.floor(s)) - 1)
    return y


def dpw_sawtooth(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Differentiated parabolic waveform: the scaled first difference of the squared naive
    sawtooth, ``phase`` in cycles (conventions: DPW sawtooth; ADR 0317)."""
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    sample_rate = float(sample_rate)  # a float32 rate would compute in float32 (ADR 0979)
    phase = float(phase)
    f = real(frequency, "frequency")
    if not abs(f) <= 0.5 * sample_rate:
        raise ValueError("|frequency| must be at most sample_rate/2")
    x = 2 * u - 1
    if f == 0:
        y: NDArray[np.float64] = amp * x
        return y
    t = -(f / sample_rate) + phase  # -1/fs overflows at a subnormal rate
    before = 2 * (t - math.floor(t)) - 1
    prev = np.concatenate(([before], x[:-1]))
    with np.errstate(over="ignore", invalid="ignore"):
        y = amp * (
            (x * x - prev * prev) * (sample_rate / f / 4)
        )  # 4f overflows at fs/2 near 2^1023
    # fs/f/4 past the doubles gave NaN samples (ADR 0867)
    if not np.isfinite(y).all():
        raise ValueError("the samples are past the doubles: fs/f too large for DPW")
    return y


def polyblep_sawtooth(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Naive sawtooth with the PolyBLEP residual taken off at the jump, ``phase`` in cycles
    (conventions: PolyBLEP sawtooth; ADR 0310)."""
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    sample_rate = float(sample_rate)  # a float32 rate would compute in float32 (ADR 0979)
    f = real(frequency, "frequency")
    if not abs(f) <= 0.5 * sample_rate:
        raise ValueError("|frequency| must be at most sample_rate/2")
    y: NDArray[np.float64] = amp * ((2 * u - 1) - _blep(u, abs(f) / sample_rate))
    return y


def _blep(u: NDArray[np.float64], dt: float) -> NDArray[np.float64]:
    """The PolyBLEP residual at phase ``u`` for a jump at ``u = 0`` (ADR 0310)."""
    r = np.zeros(u.size)
    after = u < dt
    t = u[after] / dt
    r[after] = t + t - t * t - 1
    before = ~after & (u > 1 - dt)
    t = (u[before] - 1) / dt
    r[before] = t * t + t + t + 1
    return r


def polyblep_square(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    duty: float = 0.5,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Naive square with the PolyBLEP residual at both edges, ``phase`` in cycles
    (conventions: PolyBLEP square; ADR 0311)."""
    d = real(duty, "duty")
    if not 0 <= d <= 1:
        raise ValueError("duty must be in [0, 1]")
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    sample_rate = float(sample_rate)  # a float32 rate would compute in float32 (ADR 0979)
    f = real(frequency, "frequency")
    if not abs(f) <= 0.5 * sample_rate:
        raise ValueError("|frequency| must be at most sample_rate/2")
    return _blep_square(u, d, amp, abs(f) / sample_rate)


def _blep_square(
    u: NDArray[np.float64], d: float | NDArray[np.float64], amp: float, dt: float
) -> NDArray[np.float64]:
    """The square with duty ``d`` and the PolyBLEP residual at both edges (ADR 0311)."""
    low = u < d
    v = u - d
    v[low] += 1
    naive = np.where(low, amp, -amp)
    y: NDArray[np.float64] = naive + amp * _blep(u, dt) - amp * _blep(v, dt)
    return y


def polyblep_pwm(
    duty: ArrayLike,
    sample_rate: float,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Pulse-width modulation with the PolyBLEP residual at both edges, ``phase`` in cycles
    (conventions: PolyBLEP pulse-width modulation; ADR 0313)."""
    d = _finite_vector(duty, "duty")
    if not np.all((d >= 0) & (d <= 1)):
        raise ValueError("duty must be in [0, 1]")
    u, amp = _cycle(sample_rate, d.size, frequency, amplitude, phase)
    sample_rate = float(sample_rate)  # a float32 rate would compute in float32 (ADR 0979)
    f = real(frequency, "frequency")
    if not abs(f) <= 0.5 * sample_rate:
        raise ValueError("|frequency| must be at most sample_rate/2")
    return _blep_square(u, d, amp, abs(f) / sample_rate)


def pwm(
    duty: ArrayLike,
    sample_rate: float,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Square whose duty changes every sample, ``A`` while ``u < duty[n]`` and ``-A`` after,
    ``phase`` in cycles (conventions: Pulse-width modulation; ADR 0312)."""
    d = _finite_vector(duty, "duty")
    if not np.all((d >= 0) & (d <= 1)):
        raise ValueError("duty must be in [0, 1]")
    u, amp = _cycle(sample_rate, d.size, frequency, amplitude, phase)
    return np.where(u < d, amp, -amp).astype(np.float64)


def polyblep_triangle(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Naive triangle with the PolyBLAMP residual at both corners, ``phase`` in cycles
    (conventions: PolyBLEP triangle; ADR 0314)."""
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    sample_rate = float(sample_rate)  # a float32 rate would compute in float32 (ADR 0979)
    f = real(frequency, "frequency")
    if not abs(f) <= 0.5 * sample_rate:
        raise ValueError("|frequency| must be at most sample_rate/2")
    dt = abs(f) / sample_rate
    c = np.zeros(u.size)
    d = np.minimum(u, 1 - u)
    near = d < dt
    w = 1 - d[near] / dt
    c[near] -= w * w * w / 6
    d = np.abs(u - 0.5)
    near = d < dt
    w = 1 - d[near] / dt
    c[near] += w * w * w / 6
    y: NDArray[np.float64] = amp * ((4 * np.abs(u - 0.5) - 1) + 8 * dt * c)
    return y


def phase_distortion(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    knee: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Phase-distortion oscillator: ``-A cos(2 pi w(u))`` with ``w`` piecewise linear through
    ``(0, 0)``, ``(knee, 1/2)``, ``(1, 1)`` (conventions: Phase-distortion oscillator; ADR 0319)."""
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    k = real(knee, "knee")
    if not 0 < k < 1:
        raise ValueError("knee must be between 0 and 1, exclusive")
    w = np.where(u < k, u / (2 * k), 0.5 + (u - k) / (2 * (1 - k)))
    y: NDArray[np.float64] = -amp * np.cos(2 * np.pi * w)
    return y


def blit(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """Bandlimited impulse train: every harmonic below ``sample_rate/2`` at amplitude ``2A/M``,
    peak ``A`` (conventions: Bandlimited impulse train; ADR 0320)."""
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    sample_rate = float(sample_rate)  # a float32 rate would compute in float32 (ADR 0979)
    f = abs(real(frequency, "frequency"))
    if not 0 < f <= 0.5 * sample_rate:
        raise ValueError("frequency must be non-zero with |frequency| at most sample_rate/2")
    q = sample_rate / (2 * f)
    # from 2^52 M = 2H + 1 is no exact odd integer and M pi v keeps no phase; past the doubles
    # it overflowed (ADR 0871)
    if not q < 2.0**52:
        raise ValueError("frequency is too low: sample_rate/(2|frequency|) must be below 2^52")
    h = math.floor(q)
    if h * f >= sample_rate / 2:
        h -= 1
    m = 2 * h + 1
    v = np.where(u <= 0.5, u, u - 1)
    safe = np.where(v == 0, 1.0, np.sin(np.pi * v))
    y: NDArray[np.float64] = np.where(v == 0, amp, amp * (np.sin(m * (np.pi * v)) / (m * safe)))
    return y


def feedback_fm(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    feedback: float,
    amplitude: float = 1.0,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """An FM operator modulated by its own last output, ``s[n] = sin(2 pi u[n] + feedback
    s[n-1])``, ``y = A s`` (conventions: Feedback FM operator; ADR 0322)."""
    u, amp = _cycle(sample_rate, num_samples, frequency, amplitude, phase)
    b = real(feedback, "feedback")
    if not 0 <= b <= 1.5:
        raise ValueError("feedback must be between 0 and 1.5")
    s = np.empty(u.size)
    prev = 0.0
    for n, theta in enumerate((2 * math.pi * u).tolist()):
        prev = math.sin(theta + b * prev)
        s[n] = prev
    y: NDArray[np.float64] = amp * s
    return y


def supersaw(
    sample_rate: float,
    num_samples: int,
    frequency: float,
    detune: float,
    voices: int = 7,
    amplitude: float = 1.0,
) -> NDArray[np.float64]:
    """The mean of ``voices`` PolyBLEP sawtooths spread evenly over ``+-detune`` cents, voice
    ``k`` starting at phase ``k/voices`` (conventions: Supersaw; ADR 0316)."""
    v = _integer(voices, "voices")
    if v < 1:
        raise ValueError("voices must be at least 1")
    c = real(detune, "detune")
    if not c >= 0:
        raise ValueError("detune must be at least 0")
    f = real(frequency, "frequency")
    amp = real(amplitude, "amplitude")
    acc = np.zeros(_count(num_samples, "num_samples"))
    for k in range(v):
        cents = 0.0 if v == 1 else c * (2 * k / (v - 1) - 1)
        try:
            r = 2 ** (cents / 1200)
        except OverflowError:  # past the doubles, so above sample_rate/2 (ADR 0872)
            r = math.inf
        acc += polyblep_sawtooth(sample_rate, num_samples, f * r, 1.0, k / v)
    y: NDArray[np.float64] = amp * (acc / v)
    return y


def wavetable(
    table: ArrayLike,
    sample_rate: float,
    num_samples: int,
    frequency: float,
    phase: float = 0.0,
) -> NDArray[np.float64]:
    """One cycle of ``table`` played at ``frequency`` with linear interpolation that wraps,
    ``phase`` in cycles (conventions: Wavetable oscillator; ADR 0308)."""
    t = _finite_vector(table, "table")
    if t.size < 1:
        raise ValueError("table must hold at least one entry")
    u, _ = _cycle(sample_rate, num_samples, frequency, 1.0, phase)
    size = t.size
    p = u * size
    i = np.floor(p).astype(np.int64)
    r = p - i
    i[i >= size] -= size
    y: NDArray[np.float64] = t[i] * (1 - r) + t[(i + 1) % size] * r
    return y


def adsr(
    num_samples: int, attack: int, decay: int, sustain: float, release: int, gate: int
) -> NDArray[np.float64]:
    """Attack-decay-sustain-release envelope in whole samples, let go at ``gate``
    (conventions: ADSR envelope; ADR 0303)."""
    size = _count(num_samples, "num_samples")
    if size < 1:
        raise ValueError("num_samples must be at least 1")
    a = _count(attack, "attack")
    d = _count(decay, "decay")
    r = _count(release, "release")
    g = _count(gate, "gate")
    s = real(sustain, "sustain")
    if not 0 <= s <= 1:
        raise ValueError("sustain must be in [0, 1]")

    def held(n: int) -> float:
        if n < a:
            return n / a
        if n < a + d:
            return 1 - (1 - s) * ((n - a) / d)
        return s

    level = held(g)
    out = np.empty(size)
    for n in range(size):
        if n < g:
            out[n] = held(n)
        elif n - g < r:
            out[n] = level * (1 - (n - g) / r)
        else:
            out[n] = 0.0
    return out


def prbs(
    order: int, num_bits: int, *, seed: int | None = None, invert: bool = False
) -> NDArray[np.uint8]:
    """Maximal-length PRBS bits (``uint8``) for the O.150 polynomial of the given order.

    The sequence satisfies ``a[i] = a[i-m] XOR a[i-k]`` for ``x^m + x^k + 1``. ``seed`` gives the
    first ``m`` bits, first bit in the most significant position; the default is all ones.
    """
    invert = flag(invert, "invert")
    order = _count(order, "order")
    num_bits = _count(num_bits, "num_bits")
    if order not in PRBS_TAPS:
        raise ValueError(f"unsupported PRBS order {order}; supported: {sorted(PRBS_TAPS)}")
    m, k = order, PRBS_TAPS[order]
    full = (1 << m) - 1
    state = full if seed is None else _count(seed, "seed")
    if not 0 < state <= full:
        raise ValueError(f"seed must be in 1..{full}")

    period = full
    count = min(num_bits, period)
    out = np.empty(count, dtype=np.uint8)
    # state holds the last m bits, oldest (a[i-m]) in the most significant position.
    for i in range(count):
        bit = (state >> (m - 1)) & 1
        out[i] = bit
        new = bit ^ ((state >> (k - 1)) & 1)  # a[i] = a[i-m] ^ a[i-k], for the bit m ahead
        state = ((state << 1) & full) | new
    if num_bits > period:
        out = np.resize(out, num_bits)
    if invert:
        out ^= 1
    return out


def _poly(value: int, what: str, top: int) -> int:
    p = _count(value, what)
    if not p & 1:
        raise ValueError(f"{what} must have its constant term 1")
    if not 1 <= p.bit_length() - 1 <= top:
        raise ValueError(f"{what} must have degree 1 .. {top}")
    return p


def _lfsr(poly: int, num_bits: int, state: int) -> NDArray[np.uint8]:
    m = poly.bit_length() - 1
    taps, full = poly >> 1, (1 << m) - 1
    out = np.empty(num_bits, dtype=np.uint8)
    # state holds the next m bits, the next one out in the most significant position; the bit m
    # ahead is the parity of the taps, a[t - i] sitting at position i - 1
    for i in range(num_bits):
        out[i] = state >> (m - 1)
        state = ((state << 1) & full) | (bin(state & taps).count("1") & 1)
    return out


def lfsr_sequence(poly: int, num_bits: int, *, seed: int | None = None) -> NDArray[np.uint8]:
    """The bits of a Fibonacci LFSR (``uint8``) for the polynomial ``1 + sum g_i x^i`` of degree
    ``m`` (conventions: LFSR sequences and Gold codes; ADR 0909): ``a[t] = XOR over g_i = 1 of
    a[t - i]``. ``poly`` holds ``g_i`` in bit ``i``, its bit 0 set, ``1 <= m <= 30``. ``seed``
    gives the first ``m`` bits, ``a[0]`` in its most significant position; the default is all
    ones, as for :func:`prbs`."""
    p = _poly(poly, "poly", 30)
    n = _count(num_bits, "num_bits")
    m = p.bit_length() - 1
    state = (1 << m) - 1 if seed is None else _count(seed, "seed")
    if not 0 < state < 1 << m:
        raise ValueError("seed must be in 1 .. 2^m - 1")
    return _lfsr(p, n, state)


def gold_code(poly1: int, poly2: int, shift: int) -> NDArray[np.uint8]:
    """One period of a Gold code (``uint8``), ``c[t] = a[t] XOR b[(t - shift) mod N]`` for
    ``N = 2^m - 1`` (conventions: LFSR sequences and Gold codes; ADR 0909). ``a`` and ``b`` are
    :func:`lfsr_sequence` of the two polynomials from all ones, of the same degree
    ``2 <= m <= 24``. Gold's three-valued correlation needs a preferred pair of primitive
    polynomials, which is not checked."""
    p1 = _poly(poly1, "poly1", 24)
    if p1.bit_length() - 1 < 2:
        raise ValueError("poly1 must have degree 2 .. 24")
    p2 = _poly(poly2, "poly2", 24)
    m = p1.bit_length() - 1
    if p2.bit_length() - 1 != m:
        raise ValueError("poly2 must have the degree of poly1")
    n = (1 << m) - 1
    s = _count(shift, "shift")
    if s >= n:
        raise ValueError("shift must be in 0 .. 2^m - 2")
    a = _lfsr(p1, n, n)
    b = _lfsr(p2, n, n)
    return a ^ np.roll(b, s)


_BARKER = {
    2: "+-",
    3: "++-",
    4: "++-+",
    5: "+++-+",
    7: "+++--+-",
    11: "+++---+--+-",
    13: "+++++--++-+-+",
}


def barker_code(length: int) -> NDArray[np.float64]:
    """The Barker code of ``length`` 2, 3, 4, 5, 7, 11 or 13 as +1 and -1, starting with +1
    (conventions: Barker codes; ADR 0913): every aperiodic autocorrelation sidelobe is at most 1
    in magnitude. Of the two codes of length 2 and of length 4, ``+-`` and ``++-+``."""
    n = _integer(length, "length")
    if n not in _BARKER:
        raise ValueError("length must be 2, 3, 4, 5, 7, 11 or 13")
    return np.array([1.0 if c == "+" else -1.0 for c in _BARKER[n]])


def zadoff_chu(root: int, length: int, *, q: int = 0) -> NDArray[np.complex128]:
    """The Zadoff-Chu sequence ``exp(-j pi u n (n + c_f + 2q) / N)``, ``c_f = N mod 2``, for a
    root ``u`` in ``1 .. N - 1`` coprime to ``N`` (conventions: Zadoff-Chu sequences; ADR 0905)."""
    n = _integer(length, "length")
    if not 2 <= n <= 2**30:
        raise ValueError("length must be in 2 .. 2^30")
    u = _integer(root, "root")
    if not 0 < u < n or math.gcd(u, n) != 1:
        raise ValueError("root must be in 1 .. length - 1 and coprime to length")
    shift = _integer(q, "q") % n
    m = 2 * n
    i = np.arange(n, dtype=np.int64)
    # the phase index u n (n + c_f + 2q) mod 2N, exact in int64 since N <= 2^30
    k = (u * i % m) * ((i + n % 2 + 2 * shift) % m) % m
    theta = math.pi * k / n
    out = np.empty(n, dtype=np.complex128)
    out.real = np.cos(theta)
    out.imag = -np.sin(theta)
    return out
