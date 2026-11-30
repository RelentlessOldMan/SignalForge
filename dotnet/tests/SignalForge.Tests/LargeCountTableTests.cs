using Xunit;

namespace SignalForge.Tests;

/// <summary>
/// Measures of a 2x2 table whose products of three or four counts pass 2^63 (ADR 0643): each
/// expected value is the convention's formula in doubles, worked out here from the counts.
/// </summary>
public class LargeCountTableTests
{
    private static (double[] Truth, double[] Decision) Table(int tp, int fn, int fp, int tn)
    {
        int n = tp + fn + fp + tn;
        double[] truth = new double[n], decision = new double[n];
        for (int i = 0; i < tp + fn; i++)
            truth[i] = 1;
        for (int i = 0; i < tp; i++)
            decision[i] = 1;
        for (int i = tp + fn; i < tp + fn + fp; i++)
            decision[i] = 1;
        return (truth, decision);
    }

    private static void Near(double expected, double actual) =>
        Assert.True(Math.Abs(actual - expected) <= 1e-12 * Math.Abs(expected), $"expected {expected}, got {actual}");

    [Fact]
    public void RiskDifferenceStandardErrorAndWaldZ()
    {
        // (TP + FP)^3 passes 2^63 for TP + FP past 2 097 151
        const double tp = 1_200_000, fn = 3, fp = 1_000_000, tn = 5;
        var (t, d) = Table((int)tp, (int)fn, (int)fp, (int)tn);
        double a = tp + fp, b = fn + tn;
        double se = Math.Sqrt((tp * fp / (a * a * a)) + (fn * tn / (b * b * b)));
        Near(se, Measurements.RiskDifferenceStandardError(t, d));
        Near(((tp / a) - (fn / b)) / se, Measurements.RiskDifferenceWaldZ(t, d));
    }

    [Fact]
    public void LogOddsRatioYuleQAndHaldane()
    {
        // TP FN FP TN passes 2^63 with every count past about 55 109
        const double tp = 60_000, fn = 61_000, fp = 62_000, tn = 63_000;
        var (t, d) = Table((int)tp, (int)fn, (int)fp, (int)tn);
        double sum = (1 / tp) + (1 / fn) + (1 / fp) + (1 / tn);
        Near(Math.Sqrt(sum), Measurements.LogOddsRatioStandardError(t, d));
        Near(Math.Log(tp * tn / (fn * fp)) / Math.Sqrt(sum), Measurements.LogOddsRatioWaldZ(t, d));
        double x = tp * tn, y = fn * fp;
        Near(2 * x * y / ((x + y) * (x + y)) * Math.Sqrt(sum), Measurements.YuleQStandardError(t, d));
        double h = (1 / (tp + 0.5)) + (1 / (fn + 0.5)) + (1 / (fp + 0.5)) + (1 / (tn + 0.5));
        Near(Math.Sqrt(h), Measurements.HaldaneLogOddsRatioStandardError(t, d));
    }

    [Fact]
    public void YuleYStandardError()
    {
        // FN FP TN passes 2^63 with every count past about 1 321 122
        const double tp = 1_350_000, fn = 1_360_000, fp = 1_370_000, tn = 1_380_000;
        var (t, d) = Table((int)tp, (int)fn, (int)fp, (int)tn);
        double sum = (1 / tp) + (1 / fn) + (1 / fp) + (1 / tn);
        double rx = Math.Sqrt(tp * tn), ry = Math.Sqrt(fn * fp);
        Near(rx * ry / ((rx + ry) * (rx + ry)) * Math.Sqrt(sum), Measurements.YuleYStandardError(t, d));
    }

    [Fact]
    public void LogRelativeRiskStandardErrorAndWaldZ()
    {
        // TP (TP + FP) FN (FN + TN) passes 2^63 with TP and FN past about 55 109
        const double tp = 60_000, fn = 61_000, fp = 7, tn = 9;
        var (t, d) = Table((int)tp, (int)fn, (int)fp, (int)tn);
        double se = Math.Sqrt((fp / (tp * (tp + fp))) + (tn / (fn * (fn + tn))));
        Near(se, Measurements.LogRelativeRiskStandardError(t, d));
        Near(Math.Log(tp / (tp + fp) / (fn / (fn + tn))) / se, Measurements.LogRelativeRiskWaldZ(t, d));
    }

    [Fact]
    public void FossumCoefficient()
    {
        // N (2 TP - 1)^2 passes 2^63 with TP past about 1 321 121
        const double tp = 1_400_000, fn = 3, fp = 5, tn = 7;
        var (t, d) = Table((int)tp, (int)fn, (int)fp, (int)tn);
        double n = tp + fn + fp + tn, s = (2 * tp) - 1;
        Near(n * s * s / (4 * (tp + fn) * (tp + fp)), Measurements.FossumCoefficient(t, d));
    }

    [Fact]
    public void DennisCoefficient()
    {
        // N (TP + FN)(TP + FP) passes 2^63 with TP past about 2 097 151
        const double tp = 2_200_000, fn = 3, fp = 5, tn = 7;
        var (t, d) = Table((int)tp, (int)fn, (int)fp, (int)tn);
        double n = tp + fn + fp + tn;
        Near(((tp * tn) - (fn * fp)) / Math.Sqrt(n * (tp + fn) * (tp + fp)), Measurements.DennisCoefficient(t, d));
    }
}
