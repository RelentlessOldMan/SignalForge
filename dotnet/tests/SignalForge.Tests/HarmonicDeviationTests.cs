using Xunit;

namespace SignalForge.Tests;

/// <summary>Harmonic spectral deviation (conventions: Spectra, Harmonic deviation; ADR 0144).</summary>
public class HarmonicDeviationTests
{
    private static readonly double[] Heights = [5, 3, 2, 1, 0.5, 0.25, 7];
    private static readonly int[] Orders = [1, 2, 3, 4, 5, 9, 0];

    [Fact]
    public void ScalingHeightsLeavesItUnchanged()
    {
        double a = Spectral.HarmonicDeviation(Heights, Orders);
        double b = Spectral.HarmonicDeviation([.. Heights.Select(h => 6 * h)], Orders);
        Assert.Equal(a, b, 1e-12 * a);
    }

    [Fact]
    public void LinearFallDeviatesOnlyAtTheEnds()
    {
        // Amplitudes 12, 11, ..., 1: each inner envelope equals its amplitude, and each end's
        // envelope is half a step off, so the deviation is (1/2 + 1/2) / 78.
        int[] m = [.. Enumerable.Range(1, 12)];
        double got = Spectral.HarmonicDeviation([.. m.Select(k => Math.Pow(13 - k, 2))], m);
        Assert.Equal(1.0 / 78, got, 1e-14);
    }

    [Fact]
    public void HeightsNearTheLargestDoubleKeepTheDeviation()
    {
        // ADR 0826: order 1's power passed the doubles, giving nan
        double[] h = [1.5, 1.5, 1.5, 0.5, 0.25];
        int[] m = [1, 1, 1, 2, 3];
        Assert.Equal(Spectral.HarmonicDeviation(h, m), Spectral.HarmonicDeviation([.. h.Select(v => Math.ScaleB(v, 1022))], m));
    }

    [Fact]
    public void AHugeOrderCostsNothing()
    {
        // ADR 0826: an array of every order up to the largest ran out of memory
        Assert.Equal(5.0 / 6, Spectral.HarmonicDeviation([16.0, 4], [1, int.MaxValue]), 1e-15);
    }

    [Fact]
    public void BadHeightsAreNamedBeforeBadOrders()
    {
        // ADR 0834: Python checks every height before any order; C# checked them pair by pair
        var e = Assert.ThrowsAny<ArgumentException>(() => Spectral.HarmonicDeviation([1, double.NaN], [-1, 2]));
        Assert.Equal("heights", e.ParamName);
    }
}
