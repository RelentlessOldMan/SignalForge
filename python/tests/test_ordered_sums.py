"""The index functions of ADRs 0607-0620, the divergences and distances between two records, and the
concentration, diversity, evenness and richness indices, entropy estimators, diversity profiles,
overlap, selection and beta indices, Cohen's d, Glass's delta, the Brier score and log loss sum
in record order, and the Chebyshev distance takes its largest, without a Python loop per value
(ADR 0623), as do the moving RMS and average: the Python lines they run do not grow with the
input, and each sum is bit for bit the left-to-right sum the C# library takes."""

from __future__ import annotations

import decimal
import math
import sys
import warnings
from collections.abc import Callable
from types import FrameType
from typing import Any

import numpy as np
import pytest

import signalforge as sf
from signalforge import dsp, measurements
from signalforge.measurements import _ordered_sum, _singleton_series


def _counts(n: int) -> list[float]:
    return [float(v) for v in np.random.default_rng(n).integers(0, 9, n)] + [3.0]


def _dists(n: int, seed: int = 0) -> list[float]:
    return list(np.random.default_rng((n, seed)).uniform(0.1, 5.0, n))


def _outcomes(n: int) -> list[int]:
    return [i % 2 for i in range(n)]


CALLS: dict[str, Callable[[int], object]] = {
    "strauss_selection": lambda n: sf.strauss_selection(_dists(n), _dists(n, 1)),
    "johnson_rank_preference": lambda n: sf.johnson_rank_preference(_dists(n), _dists(n, 1)),
    "lloyd_mean_crowding": lambda n: sf.lloyd_mean_crowding(_counts(n)),
    "lloyd_patchiness": lambda n: sf.lloyd_patchiness(_counts(n)),
    "green_index": lambda n: sf.green_index(_counts(n)),
    "morisita_dispersion": lambda n: sf.morisita_dispersion(_counts(n)),
    "david_moore_clumping": lambda n: sf.david_moore_clumping(_counts(n)),
    "cassie_index": lambda n: sf.cassie_index(_counts(n)),
    "fisher_dispersion": lambda n: sf.fisher_dispersion(_counts(n)),
    "clark_evans_ratio": lambda n: sf.clark_evans_ratio(_dists(n), 0.5),
    "clark_evans_z": lambda n: sf.clark_evans_z(_dists(n), 0.5),
    "hopkins_statistic": lambda n: sf.hopkins_statistic(_dists(n), _dists(n, 1)),
    "pielou_nonrandomness": lambda n: sf.pielou_nonrandomness(_dists(n), 0.5),
    "eberhardt_index": lambda n: sf.eberhardt_index(_dists(n)),
    "johnson_zimmer_index": lambda n: sf.johnson_zimmer_index(_dists(n)),
    "kl_divergence": lambda n: sf.kl_divergence(_dists(n), _dists(n, 1)),
    "js_divergence": lambda n: sf.js_divergence(_dists(n), _dists(n, 1)),
    "hellinger_distance": lambda n: sf.hellinger_distance(_dists(n), _dists(n, 1)),
    "bhattacharyya_distance": lambda n: sf.bhattacharyya_distance(_dists(n), _dists(n, 1)),
    "total_variation_distance": lambda n: sf.total_variation_distance(_dists(n), _dists(n, 1)),
    "chi_square_divergence": lambda n: sf.chi_square_divergence(_dists(n), _dists(n, 1)),
    "jeffreys_divergence": lambda n: sf.jeffreys_divergence(_dists(n), _dists(n, 1)),
    "cross_entropy": lambda n: sf.cross_entropy(_dists(n), _dists(n, 1)),
    "triangular_discrimination": lambda n: sf.triangular_discrimination(_dists(n), _dists(n, 1)),
    "wasserstein_distance": lambda n: sf.wasserstein_distance(_dists(n), _dists(n, 1)),
    "energy_distance": lambda n: sf.energy_distance(_dists(n), _dists(n, 1)),
    "cramer_von_mises": lambda n: sf.cramer_von_mises(_dists(n), _dists(n, 1)),
    "canberra_distance": lambda n: sf.canberra_distance(_dists(n), _dists(n, 1)),
    "bray_curtis": lambda n: sf.bray_curtis(_dists(n), _dists(n, 1)),
    "rarefied_richness": lambda n: sf.rarefied_richness(_counts(n), 5),
    "brillouin_index": lambda n: sf.brillouin_index(_counts(n)),
    "brillouin_evenness": lambda n: sf.brillouin_evenness(_counts(n)),
    "brier_score": lambda n: sf.brier_score(_outcomes(n), np.array(_dists(n)) / 6),
    "log_loss": lambda n: sf.log_loss(_outcomes(n), np.array(_dists(n)) / 6),
    "chebyshev_distance": lambda n: sf.chebyshev_distance(_dists(n), _dists(n, 1)),
    "cohen_d": lambda n: sf.cohen_d(_dists(n), _dists(n, 1)),
    "glass_delta": lambda n: sf.glass_delta(_dists(n), _dists(n, 1)),
    "whittaker_beta": lambda n: sf.whittaker_beta(_counts(n), _counts(n)[::-1]),
    "simpson_beta": lambda n: sf.simpson_beta(_counts(n), _counts(n)[::-1]),
    "nestedness_beta": lambda n: sf.nestedness_beta(_counts(n), _counts(n)[::-1]),
    "jaccard_turnover": lambda n: sf.jaccard_turnover(_counts(n), _counts(n)[::-1]),
    "jaccard_nestedness": lambda n: sf.jaccard_nestedness(_counts(n), _counts(n)[::-1]),
    "bray_curtis_balanced": lambda n: sf.bray_curtis_balanced(_counts(n), _counts(n)[::-1]),
    "bray_curtis_gradient": lambda n: sf.bray_curtis_gradient(_counts(n), _counts(n)[::-1]),
    "podani_replacement": lambda n: sf.podani_replacement(_counts(n), _counts(n)[::-1]),
    "podani_richness_difference": lambda n: sf.podani_richness_difference(
        _counts(n), _counts(n)[::-1]
    ),
    "ruzicka_replacement": lambda n: sf.ruzicka_replacement(_counts(n), _counts(n)[::-1]),
    "ruzicka_richness_difference": lambda n: sf.ruzicka_richness_difference(
        _counts(n), _counts(n)[::-1]
    ),
    "podani_nestedness": lambda n: sf.podani_nestedness(_counts(n), _counts(n)[::-1]),
    "harrison_beta": lambda n: sf.harrison_beta(_counts(n), _counts(n)[::-1]),
    "cody_beta": lambda n: sf.cody_beta(_counts(n), _counts(n)[::-1]),
    "wilson_shmida_beta": lambda n: sf.wilson_shmida_beta(_counts(n), _counts(n)[::-1]),
    "magurran_beta": lambda n: sf.magurran_beta(_counts(n), _counts(n)[::-1]),
    "williams_beta": lambda n: sf.williams_beta(_counts(n), _counts(n)[::-1]),
    "lennon_gradient_beta": lambda n: sf.lennon_gradient_beta(_counts(n), _counts(n)[::-1]),
    "routledge_information_beta": lambda n: sf.routledge_information_beta(
        _counts(n), _counts(n)[::-1]
    ),
    "routledge_exponential_beta": lambda n: sf.routledge_exponential_beta(
        _counts(n), _counts(n)[::-1]
    ),
    "routledge_overlap_beta": lambda n: sf.routledge_overlap_beta(_counts(n), _counts(n)[::-1]),
    "pianka_overlap": lambda n: sf.pianka_overlap(_dists(n), _dists(n, 1)),
    "czekanowski_similarity": lambda n: sf.czekanowski_similarity(_dists(n), _dists(n, 1)),
    "morisita_horn_overlap": lambda n: sf.morisita_horn_overlap(_dists(n), _dists(n, 1)),
    "horn_overlap": lambda n: sf.horn_overlap(_dists(n), _dists(n, 1)),
    "ruzicka_similarity": lambda n: sf.ruzicka_similarity(_dists(n), _dists(n, 1)),
    "schoener_overlap": lambda n: sf.schoener_overlap(_dists(n), _dists(n, 1)),
    "petraitis_overlap": lambda n: sf.petraitis_overlap(_dists(n), _dists(n, 1)),
    "manly_alpha": lambda n: sf.manly_alpha(_dists(n), _dists(n, 1)),
    "ivlev_electivity": lambda n: sf.ivlev_electivity(_dists(n), _dists(n, 1)),
    "jacobs_selectivity": lambda n: sf.jacobs_selectivity(_dists(n), _dists(n, 1)),
    "savage_selection_ratio": lambda n: sf.savage_selection_ratio(_dists(n), _dists(n, 1)),
    "morisita_overlap": lambda n: sf.morisita_overlap(_counts(n), _counts(n)[::-1]),
    "hurlbert_overlap": lambda n: sf.hurlbert_overlap(_dists(n), _dists(n, 1), _dists(n, 2)),
    "hurlbert_niche_breadth": lambda n: sf.hurlbert_niche_breadth(_dists(n), _dists(n, 1)),
    "hurlbert_niche_breadth_standardized": lambda n: sf.hurlbert_niche_breadth(
        _dists(n), _dists(n, 1), standardized=True
    ),
    "minkowski_distance": lambda n: sf.minkowski_distance(_dists(n), _dists(n, 1), 3.0),
    "bonferroni_index": lambda n: sf.bonferroni_index(_dists(n)),
    "zenga_index": lambda n: sf.zenga_index(_dists(n)),
    "wolfson_index": lambda n: sf.wolfson_index(_dists(n)),
    "herfindahl_index": lambda n: sf.herfindahl_index(_dists(n)),
    "concentration_ratio": lambda n: sf.concentration_ratio(_dists(n), n // 2),
    "hall_tideman_index": lambda n: sf.hall_tideman_index(_dists(n)),
    "kwoka_dominance_index": lambda n: sf.kwoka_dominance_index(_dists(n)),
    "hannah_kay_index": lambda n: sf.hannah_kay_index(_dists(n), 2.0),
    "hannah_kay_index_at_1": lambda n: sf.hannah_kay_index(_dists(n), 1.0),
    "pielou_evenness": lambda n: sf.pielou_evenness(_dists(n)),
    "simpson_diversity": lambda n: sf.simpson_diversity(_dists(n)),
    "berger_parker_index": lambda n: sf.berger_parker_index(_dists(n)),
    "heip_evenness": lambda n: sf.heip_evenness(_dists(n)),
    "simpson_evenness": lambda n: sf.simpson_evenness(_dists(n)),
    "camargo_evenness": lambda n: sf.camargo_evenness(_dists(n)),
    "smith_wilson_evenness": lambda n: sf.smith_wilson_evenness(_dists(n)),
    "bulla_evenness": lambda n: sf.bulla_evenness(_dists(n)),
    "hill_ratio_evenness": lambda n: sf.hill_ratio_evenness(_dists(n)),
    "alatalo_evenness": lambda n: sf.alatalo_evenness(_dists(n)),
    "sheldon_evenness": lambda n: sf.sheldon_evenness(_dists(n)),
    "mcintosh_dominance": lambda n: sf.mcintosh_dominance(_dists(n)),
    "mcintosh_evenness": lambda n: sf.mcintosh_evenness(_dists(n)),
    "menhinick_index": lambda n: sf.menhinick_index(_counts(n)),
    "margalef_index": lambda n: sf.margalef_index(_counts(n)),
    "gleason_index": lambda n: sf.gleason_index(_counts(n)),
    "goods_coverage": lambda n: sf.goods_coverage(_counts(n)),
    "chao1_richness": lambda n: sf.chao1_richness(_counts(n)),
    "hurlbert_pie": lambda n: sf.hurlbert_pie(_counts(n)),
    # zeros pad the record, so the root search, which grows with the count above 0, does not
    "fisher_alpha": lambda n: sf.fisher_alpha([0.0] * n + [3.0, 1.0, 2.0, 5.0]),
    "ace_richness": lambda n: sf.ace_richness(_counts(n)),
    "strong_dominance": lambda n: sf.strong_dominance(_dists(n)),
    "chao_jost_coverage": lambda n: sf.chao_jost_coverage(_counts(n)),
    "chao_shen_entropy": lambda n: sf.chao_shen_entropy(_counts(n)),
    "miller_madow_entropy": lambda n: sf.miller_madow_entropy(_counts(n)),
    "hutcheson_variance": lambda n: sf.hutcheson_variance(_counts(n)),
    "jackknife_entropy": lambda n: sf.jackknife_entropy(_counts(n)),
    "grassberger_entropy": lambda n: sf.grassberger_entropy(_counts(n)),
    "hutcheson_t": lambda n: sf.hutcheson_t(_counts(n), _counts(n + 1)),
    "bonachela_entropy": lambda n: sf.bonachela_entropy(_counts(n)),
    # every count from 1 to 8 present, so the products, one pass per distinct count, are the same
    "zhang_entropy": lambda n: sf.zhang_entropy([float(v) for v in range(1, 9)] + _counts(n)),
    "chao_wang_jost_entropy": lambda n: sf.chao_wang_jost_entropy(
        [2.0 if v == 1 else v for v in _counts(n)]
    ),
    # with singletons and doubletons, the series of the singleton term, in one block
    "chao_wang_jost_entropy_singletons": lambda n: sf.chao_wang_jost_entropy(_counts(n)),
    "hill_number_1_0": lambda n: sf.hill_number(_counts(n), 1.0),
    "hill_number_0_7": lambda n: sf.hill_number(_counts(n), 0.7),
    "hill_number_2_5": lambda n: sf.hill_number(_counts(n), 2.5),
    "renyi_diversity_1_0": lambda n: sf.renyi_diversity(_counts(n), 1.0),
    "renyi_diversity_0_7": lambda n: sf.renyi_diversity(_counts(n), 0.7),
    "renyi_diversity_2_5": lambda n: sf.renyi_diversity(_counts(n), 2.5),
    "tsallis_diversity_1_0": lambda n: sf.tsallis_diversity(_counts(n), 1.0),
    "tsallis_diversity_2_5": lambda n: sf.tsallis_diversity(_counts(n), 2.5),
    "patil_taillie_diversity_0_0": lambda n: sf.patil_taillie_diversity(_counts(n), 0.0),
    "patil_taillie_diversity_1_5": lambda n: sf.patil_taillie_diversity(_counts(n), 1.5),
}


def _lines_in_measurements(call: Callable[[], object], target: str = measurements.__file__) -> int:
    count = 0

    def tracer(frame: FrameType, event: str, arg: Any) -> Any:
        nonlocal count
        if frame.f_code.co_filename != target:
            return None
        if event == "line":
            count += 1
        return tracer

    old = sys.gettrace()
    sys.settrace(tracer)
    try:
        call()
    finally:
        sys.settrace(old)
    return count


@pytest.mark.parametrize("name", sorted(CALLS))
def test_python_lines_do_not_grow_with_the_input(name: str) -> None:
    small = _lines_in_measurements(lambda: CALLS[name](8))
    large = _lines_in_measurements(lambda: CALLS[name](800))
    assert small > 0
    assert large == small


def _left_to_right(values: np.ndarray) -> float:
    s = 0.0
    for v in values.tolist():
        s += v
    return s


def test_ordered_sum_is_the_left_to_right_sum() -> None:
    rng = np.random.default_rng(623)
    t = rng.standard_normal(5000) * np.exp(rng.uniform(-20, 20, 5000))
    expected = _left_to_right(t)
    assert expected != float(np.sum(t))  # pairwise summation would round differently here
    assert _ordered_sum(t.copy()) == expected
    assert _ordered_sum(np.empty(0)) == 0.0
    start = 1e3 * float(t[0])
    s = start
    for v in t.tolist():
        s += v
    assert _ordered_sum(t.copy(), start) == s  # start + t[0] first, as a loop from start adds
    assert _ordered_sum(np.empty(0), 2.5) == 2.5


def test_energy_distance_matches_a_left_to_right_loop() -> None:
    # several row blocks of gaps, each continuing the running sum of the last
    rng = np.random.default_rng(6231)
    x = rng.standard_normal(1100) * np.exp(rng.uniform(-20, 20, 1100))
    y = rng.standard_normal(1000) * np.exp(rng.uniform(-20, 20, 1000))

    def mean_gap(p: list[float], q: list[float]) -> float:
        total = 0.0
        for u in p:
            for v in q:
                total += abs(u - v)
        return total / (len(p) * len(q))

    xs, ys = x.tolist(), y.tolist()
    e = 2.0 * mean_gap(xs, ys) - mean_gap(xs, xs) - mean_gap(ys, ys)
    assert sf.energy_distance(x, y) == max(e, 0.0)


def test_eberhardt_matches_a_left_to_right_loop() -> None:
    rng = np.random.default_rng(6230)
    a = rng.uniform(0.0, 1.0, 3001) ** 6
    top = float(np.max(a))
    s1 = s2 = 0.0
    for v in a.tolist():
        u = v / top
        s1 += u
        s2 += u * u
    assert sf.eberhardt_index(a) == min(max(a.size * s2 / (s1 * s1), 1.0), float(a.size))


def _pow_loop(values: list[float], a: float) -> float:
    s = 0.0
    for v in values:
        s += math.pow(v, a)
    return s


# NumPy takes x**2, x**0.5 and x**-1 as a square, a square root or a reciprocal, which can
# differ in the last bit from C pow, which the old loops and C# Math.Pow take; each record was
# found by search to show the difference


def test_minkowski_powers_match_a_math_pow_loop() -> None:
    x, y = [0.299057, 0.483015, 0.686484], [0.461594, 0.862752, 0.844831]
    d = [abs(u - v) for u, v in zip(x, y, strict=True)]
    m = max(d)
    expected = m * math.pow(_pow_loop([v / m for v in d], 2.0), 0.5)
    assert sf.minkowski_distance(x, y, 2.0) == expected


@pytest.mark.parametrize(
    ("x", "y", "a"),
    [
        ([0.285215, 0.674251, 0.986271], [0.714764, 0.831048, 0.178397], 2.0),
        ([0.917677, 0.762891, 0.875543], [0.755801, 0.896508, 0.96124], 0.5),
    ],
)
def test_renyi_powers_match_a_math_pow_loop(x: list[float], y: list[float], a: float) -> None:
    pv, ps, qv, qs = measurements._distribution_pair(x, y)
    s = 0.0
    for u, v in zip(pv.tolist(), qv.tolist(), strict=True):
        s += math.pow(u / ps, a) * math.pow(v / qs, 1.0 - a)
    assert sf.renyi_divergence(x, y, a) == max(math.log(s) / (a - 1.0), 0.0)


@pytest.mark.parametrize(
    ("x", "a"), [([0.643616, 0.576245, 0.40283], 2.0), ([0.372293, 0.786209, 0.886184], 0.5)]
)
def test_hannah_kay_powers_match_a_math_pow_loop(x: list[float], a: float) -> None:
    top = max(x)
    v = [t / top for t in x]
    total = _pow_loop(v, 1.0)
    expected = math.pow(_pow_loop([t / total for t in v], a), 1.0 / (1.0 - a))
    assert sf.hannah_kay_index(x, a) == expected


@pytest.mark.parametrize("name", ["mcintosh_dominance", "mcintosh_evenness"])
def test_overflow_is_quiet_and_scaled(name: str) -> None:
    # a square and the total overflow; the sums are taken again scaled (ADR 0879), without a
    # NumPy warning, and the value is the true one
    x = [1e200, 1.5e308, 1.5e308]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = getattr(sf, name)(x)
    with decimal.localcontext() as ctx:
        ctx.prec = 50
        d = [decimal.Decimal(v) for v in x]
        total = sum(d, decimal.Decimal(0))
        length = sum((v * v for v in d), decimal.Decimal(0)).sqrt()
        rest = total - (total.sqrt() if name == "mcintosh_dominance" else total / ctx.sqrt(3))
        expected = float((total - length) / rest)
    assert r == pytest.approx(expected, rel=1e-14, abs=0)


def test_bonachela_matches_a_left_to_right_loop_past_one_block() -> None:
    # the running harmonic sum is taken in blocks of 2^20 terms, each carrying on the last
    x = [1048577.0, 3.0, 0.0, 1048575.0]
    total = sum(x)
    harm = 0.0
    marks = {}
    for j in range(1, int(total) + 3):
        harm += 1.0 / j
        marks[j] = harm
    acc = 0.0
    for v in x:
        if v > 0:
            acc += (v + 1.0) * (harm - marks[int(v) + 1])
    assert sf.bonachela_entropy(x) == acc / (total + 2.0)


def test_brillouin_matches_left_to_right_loops_past_one_block() -> None:
    # the logarithms of every range are taken in blocks of 2^20 terms, each carrying on the
    # last, and a block can hold the end of one range and the start of the next
    x = [1048577.0, 3.0, 0.0, 1.0, 1048575.0]
    parts = 0.0
    for v in x:
        for j in range(2, int(v) + 1):
            parts += math.log(j)
    whole = 0.0
    for j in range(2, int(sum(x)) + 1):
        whole += math.log(j)
    assert sf.brillouin_index(x) == (whole - parts) / sum(x)


def test_chao_wang_jost_series_matches_a_left_to_right_loop_past_one_block() -> None:
    # 2 singletons, no doubletons: a = 2/(total + 1), so over a million terms count, past
    # one block of 2^20, the next block carrying on the last's power and sum
    x = [1.0, 1.0, 100000.0]
    total = sum(x)
    a = 2.0 / ((total - 1.0) * 1 + 2.0)
    q = 1.0 - a
    w = 1.0
    part = 0.0
    m = 0
    while True:
        term = w / (total + m)
        if part + term == part:
            break
        part += term
        w *= q
        m += 1
    assert m > 1 << 20
    assert a * total >= 1.0
    assert _singleton_series(q, a, total) == part


def test_chao_wang_jost_series_carries_power_sum_and_step_across_blocks() -> None:
    # a = 0.5 sizes the blocks at 56 terms while q = 0.999 runs the series about 37 000, so
    # hundreds of blocks each carry on the last's power, sum and step
    q = 0.999
    total = 7.0
    w = 1.0
    part = 0.0
    m = 0
    while True:
        term = w / (total + m)
        if part + term == part:
            break
        part += term
        w *= q
        m += 1
    assert m > 100 * 56
    assert _singleton_series(q, 0.5, total) == part


def test_rarefied_richness_matches_a_left_to_right_loop_past_one_block() -> None:
    # each kind's ratios are multiplied in blocks of 2^20; the first kind runs past one block
    # with a product far from 0, so the next block carries it on
    x = [1048580.0, 3.0, 0.0, 5.0]
    total = sum(x)
    draws = 3
    acc = 0.0
    for value in x:
        if value > 0:
            miss = 1.0
            for j in range(int(value)):
                miss *= (total - draws - j) / (total - j)
            acc += 1.0 - miss
    assert sf.rarefied_richness(x, draws) == acc


@pytest.mark.parametrize("name", ["moving_rms", "moving_average"])
def test_dsp_window_lines_do_not_grow_with_the_input(name: str) -> None:
    def call(n: int) -> object:
        return getattr(sf, name)(_dists(n), 5)

    small = _lines_in_measurements(lambda: call(8), dsp.__file__)
    large = _lines_in_measurements(lambda: call(800), dsp.__file__)
    assert small > 0
    assert large == small


def test_moving_rms_matches_a_left_to_right_loop_past_one_block() -> None:
    # windows of 3000 run 349 to a block of 2^20 values, so 1000 samples take three blocks;
    # magnitudes far apart give each window its own power of 2
    rng = np.random.default_rng(7)
    m = 3000
    x = rng.normal(size=1000) * np.ldexp(1.0, rng.integers(-1000, 1000, 1000))
    a = np.abs(x).tolist()
    want = []
    for n in range(len(a)):
        window = a[max(0, n - m + 1) : n + 1]
        top = max(window)
        e = math.frexp(top)[1] - 1 if top > 0 else 0
        acc = 0.0
        for v in window:
            t = math.ldexp(v, -e)
            acc += t * t
        want.append(math.ldexp(math.sqrt(acc / m), e))
    assert sf.moving_rms(x, m).tolist() == want


def test_moving_average_matches_a_left_to_right_loop_past_one_block() -> None:
    # windows of 3000 run 349 to a block of 2^20 values, so 1000 samples take three blocks;
    # each window's sum starts from its first sample, so a window of -0 alone stays -0
    rng = np.random.default_rng(8)
    m = 3000
    x = rng.normal(size=1000) * np.ldexp(1.0, rng.integers(-60, 60, 1000))
    x[0] = -0.0
    for c in (x, x + 1j * rng.normal(size=1000)):
        want = []
        for n in range(c.size):
            acc = c[max(0, n - m + 1)]
            for k in range(max(0, n - m + 1) + 1, n + 1):
                acc = acc + c[k]
            want.append(acc / m)
        got = sf.moving_average(c, m)
        assert got.tobytes() == np.array(want, dtype=c.dtype).tobytes()
