"""Measures of a 2x2 table whose products of three or four counts pass 2^63 (ADR 0643): each
expected value is the convention's formula in doubles, worked out here from the counts."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def _table(tp: int, fn: int, fp: int, tn: int) -> tuple[np.ndarray, np.ndarray]:
    truth = np.concatenate((np.ones(tp + fn), np.zeros(fp + tn)))
    decision = np.concatenate((np.ones(tp), np.zeros(fn), np.ones(fp), np.zeros(tn)))
    return truth, decision


def test_risk_difference_standard_error_and_wald_z() -> None:
    # (TP + FP)^3 passes 2^63 for TP + FP past 2 097 151
    tp, fn, fp, tn = 1_200_000.0, 3.0, 1_000_000.0, 5.0
    t, d = _table(int(tp), int(fn), int(fp), int(tn))
    a, b = tp + fp, fn + tn
    se = math.sqrt(tp * fp / a**3 + fn * tn / b**3)
    assert sf.risk_difference_standard_error(t, d) == pytest.approx(se, rel=1e-12, abs=0)
    assert sf.risk_difference_wald_z(t, d) == pytest.approx(
        (tp / a - fn / b) / se, rel=1e-12, abs=0
    )


def test_log_odds_ratio_yule_q_and_haldane() -> None:
    # TP FN FP TN passes 2^63 with every count past about 55 109
    tp, fn, fp, tn = 60_000.0, 61_000.0, 62_000.0, 63_000.0
    t, d = _table(int(tp), int(fn), int(fp), int(tn))
    s = 1 / tp + 1 / fn + 1 / fp + 1 / tn
    assert sf.log_odds_ratio_standard_error(t, d) == pytest.approx(math.sqrt(s), rel=1e-12, abs=0)
    z = math.log(tp * tn / (fn * fp)) / math.sqrt(s)
    assert sf.log_odds_ratio_wald_z(t, d) == pytest.approx(z, rel=1e-12, abs=0)
    x, y = tp * tn, fn * fp
    q = 2 * x * y / (x + y) ** 2 * math.sqrt(s)
    assert sf.yule_q_standard_error(t, d) == pytest.approx(q, rel=1e-12, abs=0)
    h = 1 / (tp + 0.5) + 1 / (fn + 0.5) + 1 / (fp + 0.5) + 1 / (tn + 0.5)
    assert sf.haldane_log_odds_ratio_standard_error(t, d) == pytest.approx(
        math.sqrt(h), rel=1e-12, abs=0
    )


def test_yule_y_standard_error() -> None:
    # FN FP TN passes 2^63 with every count past about 1 321 122
    tp, fn, fp, tn = 1_350_000.0, 1_360_000.0, 1_370_000.0, 1_380_000.0
    t, d = _table(int(tp), int(fn), int(fp), int(tn))
    s = 1 / tp + 1 / fn + 1 / fp + 1 / tn
    rx, ry = math.sqrt(tp * tn), math.sqrt(fn * fp)
    want = rx * ry / (rx + ry) ** 2 * math.sqrt(s)
    assert sf.yule_y_standard_error(t, d) == pytest.approx(want, rel=1e-12, abs=0)


def test_log_relative_risk_standard_error_and_wald_z() -> None:
    # TP (TP + FP) FN (FN + TN) passes 2^63 with TP and FN past about 55 109
    tp, fn, fp, tn = 60_000.0, 61_000.0, 7.0, 9.0
    t, d = _table(int(tp), int(fn), int(fp), int(tn))
    se = math.sqrt(fp / (tp * (tp + fp)) + tn / (fn * (fn + tn)))
    assert sf.log_relative_risk_standard_error(t, d) == pytest.approx(se, rel=1e-12, abs=0)
    z = math.log(tp / (tp + fp) / (fn / (fn + tn))) / se
    assert sf.log_relative_risk_wald_z(t, d) == pytest.approx(z, rel=1e-12, abs=0)


def test_fossum_coefficient() -> None:
    # N (2 TP - 1)^2 passes 2^63 with TP past about 1 321 121
    tp, fn, fp, tn = 1_400_000.0, 3.0, 5.0, 7.0
    t, d = _table(int(tp), int(fn), int(fp), int(tn))
    n, s = tp + fn + fp + tn, 2 * tp - 1
    want = n * s * s / (4 * (tp + fn) * (tp + fp))
    assert sf.fossum_coefficient(t, d) == pytest.approx(want, rel=1e-12, abs=0)


def test_dennis_coefficient() -> None:
    # N (TP + FN)(TP + FP) passes 2^63 with TP past about 2 097 151
    tp, fn, fp, tn = 2_200_000.0, 3.0, 5.0, 7.0
    t, d = _table(int(tp), int(fn), int(fp), int(tn))
    n = tp + fn + fp + tn
    want = (tp * tn - fn * fp) / math.sqrt(n * (tp + fn) * (tp + fp))
    assert sf.dennis_coefficient(t, d) == pytest.approx(want, rel=1e-12, abs=0)
