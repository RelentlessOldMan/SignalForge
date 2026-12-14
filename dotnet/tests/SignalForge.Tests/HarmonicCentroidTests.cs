using Xunit;

namespace SignalForge.Tests;

/// <summary>Harmonic centroid and spread (conventions: Spectra, Harmonic centroid; ADR 0145).</summary>
public class HarmonicCentroidTests
{
    private static readonly double[] Tones = [101, 199, 302, 405, 150];
    private static readonly double[] Heights = [5, 3, 2, 1, 7];
    private static readonly int[] Orders = [1, 2, 3, 4, 0];

    [Fact]
    public void ScalingHeightsLeavesItUnchanged()
    {
        var a = Spectral.HarmonicCentroid(Tones, Heights, Orders);
        var b = Spectral.HarmonicCentroid(Tones, [.. Heights.Select(h => 6 * h)], Orders);
        Assert.Equal(a.Centroid, b.Centroid, 1e-12 * a.Centroid);
        Assert.Equal(a.Spread, b.Spread, 1e-12 * a.Spread);
    }

    [Fact]
    public void ScalingFrequenciesScalesBoth()
    {
        var a = Spectral.HarmonicCentroid(Tones, Heights, Orders);
        var b = Spectral.HarmonicCentroid([.. Tones.Select(t => 2.5 * t)], Heights, Orders);
        Assert.Equal(2.5 * a.Centroid, b.Centroid, 1e-12 * b.Centroid);
        Assert.Equal(2.5 * a.Spread, b.Spread, 1e-12 * b.Spread);
    }

    [Theory]
    [InlineData(900, 0)]
    [InlineData(-1000, 0)]
    [InlineData(-1040, -535)]
    [InlineData(0, -535)]
    [InlineData(0, 509)]
    public void ScaledFrequenciesAndHeights(int j, int i)
    {
        // ADR 0823: frequencies times 2^j scale both by 2^j, heights times 2^(2i) change nothing;
        // near the largest double the sums passed it, below 2^-511 the squares lost digits, and
        // subnormal heights on tiny frequencies gave 0
        double[] t = [100, 300, 250], h = [9, 4, 1];
        int[] m = [1, 2, 0];
        var want = Spectral.HarmonicCentroid(t, h, m);
        var got = Spectral.HarmonicCentroid([.. t.Select(v => Math.ScaleB(v, j))], [.. h.Select(v => Math.ScaleB(v, 2 * i))], m);
        Assert.Equal(Math.ScaleB(want.Centroid, j), got.Centroid);
        Assert.Equal(Math.ScaleB(want.Spread, j), got.Spread);
    }
}
