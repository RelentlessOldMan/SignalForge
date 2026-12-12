using Xunit;

namespace SignalForge.Tests;

/// <summary>Spectral crest factor (conventions: Spectra, Spectral crest factor; ADR 0125).</summary>
public class SpectralCrestTests
{
    private static readonly double[] Ten = [.. Enumerable.Range(0, 10).Select(k => (double)k)];
    private static readonly double[] Uneven = [0, 1, 3, 2, 5, 0.5, 0, 4, 1, 0];

    [Fact]
    public void ScalingChangesNothing()
    {
        var want = Spectral.SpectralCrest(Ten, Uneven);
        foreach (double k in new[] { 1e-9, 3.0, 1e9 })
        {
            var got = Spectral.SpectralCrest(Ten, [.. Uneven.Select(v => k * v)]);
            Assert.Equal(want.Crest, got.Crest, 1e-12 * want.Crest);
            Assert.Equal(want.CrestDb, got.CrestDb, 1e-12 * Math.Abs(want.CrestDb));
        }
    }

    [Fact]
    public void ToneInWhiteNoise()
    {
        // Exponential bins of mean 1 (a white-noise periodogram) and one tone bin of height h.
        const int N = 512;
        const double H = 1000;
        var rng = new Random(9);
        double[] p = [.. Enumerable.Range(0, N).Select(_ => -Math.Log(1 - rng.NextDouble()))];
        p[200] = H;
        double[] f = [.. Enumerable.Range(0, N).Select(k => (double)k)];
        var got = Spectral.SpectralCrest(f, p);
        Assert.Equal(H, got.Peak);
        double want = H * N / (N - 1 + H);
        Assert.InRange(got.Crest, want * 0.94, want * 1.06);
    }

    [Fact]
    public void CrestIsNeverBelowOne()
    {
        var rng = new Random(3);
        double[] f = [.. Enumerable.Range(0, 17).Select(k => (double)k)];
        for (int t = 0; t < 50; t++)
        {
            double[] p = [.. Enumerable.Range(0, 17).Select(_ => rng.NextDouble() > 0.3 ? rng.NextDouble() : 0)];
            if (!p.Any(v => v > 0))
                continue;
            var got = Spectral.SpectralCrest(f, p);
            Assert.True(got.Crest >= 1.0);
            Assert.True(got.CrestDb >= -1e-12);
        }
    }

    [Fact]
    public void FlatIsOne()
    {
        var got = Spectral.SpectralCrest(Ten, [.. Enumerable.Repeat(3.5, 10)]);
        Assert.Equal(1.0, got.Crest);
        Assert.Equal(0.0, got.CrestDb);
    }

    private static double[] Scaled(double[] v, int e) => [.. v.Select(x => Math.ScaleB(x, e))];

    [Theory]
    [InlineData(-60, -1000, false)]
    [InlineData(-20, -1015, false)]
    [InlineData(-200, -900, false)]
    [InlineData(-60, -1000, true)]
    [InlineData(-20, -1015, true)]
    [InlineData(-200, -900, true)]
    [InlineData(-10, 1021, false)]
    [InlineData(-10, 1021, true)]
    [InlineData(-1068, 0, false)]
    [InlineData(-1068, 0, true)]
    public void TinyBinsOnATinyPsdScaleExactly(int j, int k, bool banded)
    {
        // ADR 0814: the bin powers psd·Δ and the products width·density are subnormal or 0
        double[] f = [0, 1, 2, 3, 4, 5, 6], p = [0.3, 1.7, 2.9, 0.1, 5.3, 0.0, 1.1];
        (double, double)? band = banded ? (0.25, 5.75) : null;
        var a = Spectral.SpectralCrest(f, p, band);
        var b = Spectral.SpectralCrest(Scaled(f, j), Scaled(p, k),
            banded ? (Math.ScaleB(0.25, j), Math.ScaleB(5.75, j)) : null);
        Assert.Equal((Math.ScaleB(a.Peak, k), Math.ScaleB(a.Mean, k), a.Crest), (b.Peak, b.Mean, b.Crest));
        Assert.Equal(a.CrestDb, b.CrestDb, 1e-13 * Math.Abs(a.CrestDb)); // log10 differences
    }
}
