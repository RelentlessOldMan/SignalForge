using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Cross-correlation (conventions: Cross-correlation; ADR 0190).</summary>
public class CrossCorrelationTests
{
    [Fact]
    public void LagsFromZeroAreTheUnscaledAutocorrelation()
    {
        var rng = new Random(36);
        var x = new double[12];
        for (int n = 0; n < x.Length; n++)
            x[n] = rng.NextDouble() - 0.5;
        var r = Dsp.CrossCorrelation(x, x);
        var a = Dsp.Autocorrelation(x, null, CorrelationScaling.None);
        for (int k = 0; k < a.Length; k++)
            Assert.Equal(a[k], r[k + 11], 1e-14);
    }

    [Fact]
    public void CancellingProductsNearTheLargestDoubleGiveFiniteLags()
    {
        // ADR 0832: (1 + z)^2 (1 - z)^2 = (1 - z^2)^2, so the products 4 a^2 passed the doubles
        // though every lag is at most 2 a^2
        double a = 1.25 * Math.ScaleB(1, 511), s = a * a;
        foreach (int e in new[] { 0, 489, -489 }) // both large, or only x, or only y
        {
            double c = Math.ScaleB(1, e);
            double[] x = [a * c, 2 * a * c, a * c], y = [a / c, -2 * a / c, a / c];
            Assert.Equal([s, 0, -2 * s, 0, s], Dsp.CrossCorrelation(x, y));
            Complex[] got = Dsp.CrossCorrelation([.. x.Select(v => new Complex(v, 0))], [.. y.Select(v => new Complex(0, v))]);
            Assert.Equal([new Complex(0, -s), Complex.Zero, new Complex(0, 2 * s), Complex.Zero, new Complex(0, -s)], got);
        }
    }

    [Fact]
    public void ProductsBelowTheDoublesKeepTheirDigits()
    {
        // ADR 0832: each product lost the digits below 2^-1074, though their sum is larger
        double v = Math.ScaleB(1 + Math.ScaleB(1, -20), -520);
        double[] got = Dsp.CrossCorrelation([.. Enumerable.Repeat(v, 64)], [.. Enumerable.Repeat(v, 64)]);
        Assert.Equal(Math.ScaleB(1 + Math.ScaleB(1, -19) + Math.ScaleB(1, -40), -1034), got[63]);
    }
}
