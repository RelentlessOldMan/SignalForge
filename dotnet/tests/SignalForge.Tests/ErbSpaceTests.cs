using Xunit;

namespace SignalForge.Tests;

/// <summary>ERB-spaced frequencies (conventions: ERB-spaced frequencies; ADR 0162).</summary>
public class ErbSpaceTests
{
    [Fact]
    public void AscendingWithExactEndpointsAndEqualErbSteps()
    {
        double[] f = Units.ErbSpace(80, 7600, 40);
        Assert.Equal(80.0, f[0]);
        Assert.Equal(7600.0, f[^1]);
        double step = (Units.HzToErbRate(7600) - Units.HzToErbRate(80)) / 39;
        for (int i = 1; i < f.Length; i++)
            Assert.Equal(step, Units.HzToErbRate(f[i]) - Units.HzToErbRate(f[i - 1]), 1e-10);
    }

    /// <summary>The round trip through the ERB rate is not exact, so a point a few steps of the
    /// doubles from an end could pass it (ADR 1000).</summary>
    [Theory]
    [InlineData(28139.951487260827, 28139.951487260834, 6)]
    [InlineData(0.019835196831098273, 0.019835196831098294, 11)]
    [InlineData(6048.086280478664, 6048.086280478669, 7)]
    public void NeverDescendsNorLeavesTheRangeWhereMinAndMaxAreClose(double lo, double hi, int n)
    {
        double[] f = Units.ErbSpace(lo, hi, n);
        Assert.Equal(lo, f[0]);
        Assert.Equal(hi, f[^1]);
        Assert.True(InOrder(f, lo, hi), string.Join(", ", f));
    }

    [Fact]
    public void NeverDescendsNorLeavesTheRangeForRandomCloseEnds()
    {
        var rng = new Random(1000);
        for (int k = 0; k < 2000; k++)
        {
            double lo = Math.Pow(10, -3 + (7.5 * rng.NextDouble()));
            double hi = Math.BitIncrement(lo);
            for (int j = rng.Next(1, 8); j > 0; j--)
                hi = Math.BitIncrement(hi);
            double[] f = Units.ErbSpace(lo, hi, rng.Next(3, 12));
            Assert.True(InOrder(f, lo, hi), $"{lo:R} {hi:R}: {string.Join(", ", f)}");
        }
    }

    private static bool InOrder(double[] f, double lo, double hi)
    {
        for (int i = 0; i < f.Length; i++)
        {
            if (f[i] < lo || f[i] > hi || (i > 0 && f[i] < f[i - 1]))
                return false;
        }
        return true;
    }
}
