using Xunit;

namespace SignalForge.Tests;

/// <summary>The energy distance (ADR 0404).</summary>
public class EnergyDistanceTests
{
    [Fact]
    public void HandTwo() =>
        Assert.Equal(1.5, Measurements.EnergyDistance([0.0, 0.0], [0.0, 3.0]), 1e-15);

    [Fact]
    public void RejectsAnEmptySample() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.EnergyDistance([1.0], []));

    [Fact]
    public void RecordsPastTheDoublesScaleTheDistance()
    {
        // the distance is computed at a power-of-2 scale, exactly, and scaled back (ADR 0692)
        double[] x = [3.0, 1.0, 4.0, 1.0, 5.0], y = [2.0, 7.0, 1.0, 8.0, 2.0];
        double want = Math.ScaleB(Measurements.EnergyDistance(x, y), 1020);
        Assert.Equal(want, Measurements.EnergyDistance([.. x.Select(v => Math.ScaleB(v, 1020))], [.. y.Select(v => Math.ScaleB(v, 1020))]));
    }

    [Fact]
    public void EqualRecordsPastTheDoublesAre0()
    {
        // every gap 3 2^1023 overflowed, and inf - inf gave NaN
        double[] x = [Math.ScaleB(1.5, 1023), Math.ScaleB(-1.5, 1023)];
        Assert.Equal(0.0, Measurements.EnergyDistance(x, x));
    }

    [Fact]
    public void ADistancePastTheDoublesIsInfinite() =>
        Assert.Equal(double.PositiveInfinity, Measurements.EnergyDistance([Math.ScaleB(-1.5, 1023)], [Math.ScaleB(1.5, 1023)]));

    [Fact]
    public void ACrossSumNearTheBoundStaysFinite()
    {
        // 1205 of the 2025 cross gaps are 2a = 3.5 2^1023: a shift 2 short of the rule overflows
        // their sum; by hand E = 2 (p - q)^2 2a with p = 40/45, q = 17/45 (ADR 0692)
        double a = Math.ScaleB(1.75, 1023);
        double[] x = [.. Enumerable.Repeat(a, 40), .. Enumerable.Repeat(-a, 5)];
        double[] y = [.. Enumerable.Repeat(a, 17), .. Enumerable.Repeat(-a, 28)];
        double want = 2 * (23.0 / 45 * (23.0 / 45)) * 3.5 * Math.ScaleB(1.0, 1023);
        Assert.Equal(want, Measurements.EnergyDistance(x, y), 1e-14 * want);
    }
}
