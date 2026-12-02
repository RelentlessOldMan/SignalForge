using Xunit;

namespace SignalForge.Tests;

/// <summary>Runs test (ADR 0361).</summary>
public class RunsTestTests
{
    [Fact]
    public void ByHand()
    {
        // + + − − + −: four runs, the mean of four for n1 = n2 = 3.
        var got = Measurements.RunsTest([1.0, 2.0, -1.0, -2.0, 3.0, -3.0]);
        Assert.Equal(4, got.Runs);
        Assert.Equal(0.0, got.Z);
    }

    [Fact]
    public void SamplesAtTheMeanAreDropped()
    {
        // + − + −: four runs; n = 4, μ = 3, σ² = 2/3.
        var got = Measurements.RunsTest([0.0, 1.0, -1.0, 0.0, 1.0, -1.0, 0.0]);
        Assert.Equal(4, got.Runs);
        Assert.Equal(1 / Math.Sqrt(2.0 / 3), got.Z, 1e-15);
    }

    [Fact]
    public void RejectsAConstantRecord() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.RunsTest([1.0, 1.0, 1.0]));

    public static TheoryData<double[], int> PastTheDoubles() => new()
    {
        { [3.0, 1.0, 4.0, 1.0, 5.0, 9.0, 2.0, 6.0], 1020 },
        { [1.75, 1.5, 1.75, 1.5, 1.75, 1.5, 1.75, 1.5, 1.75, 1.5, 1.75, 1.5, 1.75, 1.5, 1.75], 1023 },
    };

    [Theory]
    [MemberData(nameof(PastTheDoubles))]
    public void ARecordPastTheDoublesHasTheRunsOfTheUnscaledOne(double[] x, int shift)
    {
        // the plain sum overflows, so the mean was +inf and every sample below it; the second
        // record's sum is 24.5 * 2^1023, so the scale must take it down by 2^5 (ADR 0689)
        Assert.Equal(Measurements.RunsTest(x), Measurements.RunsTest([.. x.Select(v => Math.ScaleB(v, shift))]));
    }

    [Fact]
    public void ASubnormalRecordHasTheRunsOfTheUnscaledOne()
    {
        // 0, a, 0, a, 0 with a = 2^-1074: the plain mean 2a/5 rounds to 0, dropping the zeros
        double[] x = [0.0, 1.0, 0.0, 1.0, 0.0];
        Assert.Equal(Measurements.RunsTest(x), Measurements.RunsTest([.. x.Select(v => Math.ScaleB(v, -1074))]));
    }

    [Fact]
    public void ValuesFarBelowTheLargestKeepTheirSide()
    {
        // 2^1000, -2^1000, t, -t, t with t = 2^-80: the mean is t/5, so the signs are + - + - +;
        // n1 = 3, n2 = 2, 5 runs, z = (5 - 12/5 - 1)/sqrt(12*7/(25*4)) (ADR 0689)
        double t = Math.ScaleB(1.0, -80), big = Math.ScaleB(1.0, 1000);
        RunsTest r = Measurements.RunsTest([big, -big, t, -t, t]);
        Assert.Equal(5, r.Runs);
        double expected = 1.6 / Math.Sqrt(0.84);
        Assert.True(Math.Abs(r.Z - expected) <= 1e-15 * expected, $"{r.Z} vs {expected}");
    }
}
