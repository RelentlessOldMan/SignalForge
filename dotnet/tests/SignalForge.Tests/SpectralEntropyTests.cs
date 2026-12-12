using Xunit;

namespace SignalForge.Tests;

/// <summary>Spectral entropy (conventions: Spectra, Spectral entropy; ADR 0128).</summary>
public class SpectralEntropyTests
{
    private const double EulerGamma = 0.5772156649015329;
    private static readonly double[] P = [0, 1, 3, 2, 5, 0.5, 0, 4, 1, 0.2];
    private static readonly double[] Ten = [.. Enumerable.Range(0, 10).Select(k => (double)k)];

    private static double[] Axis(int n) => [.. Enumerable.Range(0, n).Select(k => (double)k)];

    [Fact]
    public void ScalingThePsdChangesNothing()
    {
        var want = Spectral.SpectralEntropy(Ten, P);
        var got = Spectral.SpectralEntropy(Ten, [.. P.Select(v => 1e7 * v)]);
        Assert.Equal(want.Entropy, got.Entropy, 1e-12 * Math.Abs(want.Entropy));
        Assert.Equal(want.Normalized, got.Normalized, 1e-12 * want.Normalized);
    }

    [Fact]
    public void StretchingTheAxisScalesTheBandwidth()
    {
        var want = Spectral.SpectralEntropy(Ten, P);
        var got = Spectral.SpectralEntropy([.. Ten.Select(f => 250 * f)], P);
        Assert.Equal(250 * want.EntropyBandwidth, got.EntropyBandwidth, 1e-11 * got.EntropyBandwidth);
        Assert.Equal(want.Normalized, got.Normalized, 1e-11 * want.Normalized);
    }

    [Fact]
    public void ToneOverALowFloorIsNarrow()
    {
        double[] p = [.. Enumerable.Repeat(1e-6, 1000)];
        p[400] = 1;
        Assert.True(Spectral.SpectralEntropy(Axis(1000), p).Normalized < 0.005);
    }

    [Fact]
    public void WhiteNoisePeriodogram()
    {
        const int N = 200_000;
        var rng = new Random(11);
        double[] p = [.. Enumerable.Range(0, N).Select(_ => -Math.Log(1 - rng.NextDouble()))];
        double want = Math.Exp(EulerGamma - 1);
        Assert.Equal(want, Spectral.SpectralEntropy(Axis(N), p).Normalized, 0.01 * want);
    }

    [Theory]
    [InlineData(-1060, 1000)]
    [InlineData(-1000, 0)]
    [InlineData(1000, -1000)]
    [InlineData(1020, -1020)]
    public void PowersOfTwoOnTheAxisAddKLn2(int k, int j)
    {
        // the axis times 2^k adds k ln 2 to the entropy and scales the bandwidth by 2^k; the PSD
        // times 2^j changes nothing (ADR 0810)
        double[] g = [.. Ten.Select(f => f - 4.5)];
        var want = Spectral.SpectralEntropy(g, P);
        var got = Spectral.SpectralEntropy([.. g.Select(f => Math.ScaleB(f, k))], [.. P.Select(v => Math.ScaleB(v, j))]);
        double h = want.Entropy + k * Math.Log(2), w = Math.ScaleB(want.EntropyBandwidth, k);
        Assert.Equal(h, got.Entropy, Math.Abs(h) * 1e-14);
        if (double.IsInfinity(w))
            Assert.Equal(w, got.EntropyBandwidth);
        else
            Assert.Equal(w, got.EntropyBandwidth, w * 1e-13);
        Assert.Equal(want.Normalized, got.Normalized, want.Normalized * 1e-13);
    }

    [Fact]
    public void FlatNormalizedIsAtMostOne()
    {
        // e^h rounds up on 0.1 Hz bins; the exact value is 1 (ADR 0810)
        Assert.Equal(1.0, Spectral.SpectralEntropy([.. Ten.Select(f => f * 0.1)], [.. Ten.Select(_ => 1.0)]).Normalized);
    }

    private static double[] Scaled(double[] v, int e) => [.. v.Select(x => Math.ScaleB(x, e))];

    [Theory]
    [InlineData(-60, -1000)]
    [InlineData(-20, -1015)]
    [InlineData(-200, -900)]
    [InlineData(-1068, 0)]
    [InlineData(-10, 1021)]
    public void TinyBinsOnATinyPsdScaleExactly(int j, int k)
    {
        // ADR 0815: the bin powers psd·Δ are subnormal or 0, but the densities are not
        foreach (bool banded in new[] { false, true })
        {
            var a = Spectral.SpectralEntropy(Ten, P, banded ? (0.25, 8.75) : null);
            var b = Spectral.SpectralEntropy(Scaled(Ten, j), Scaled(P, k),
                banded ? (Math.ScaleB(0.25, j), Math.ScaleB(8.75, j)) : null);
            Assert.Equal((Math.ScaleB(a.EntropyBandwidth, j), a.Normalized), (b.EntropyBandwidth, b.Normalized));
            Assert.Equal(a.Entropy + j * Math.Log(2), b.Entropy, 1e-12);
        }
    }
}
