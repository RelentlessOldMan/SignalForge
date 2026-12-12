using Xunit;

namespace SignalForge.Tests;

/// <summary>Band energy ratio (conventions: Spectra, Band energy ratio; ADR 0134).</summary>
public class BandEnergyRatioTests
{
    private static readonly double[] Ten = [.. Enumerable.Range(0, 10).Select(k => (double)k)];
    private static readonly double[] P = [3, 1, 3, 2, 5, 0.5, 0.1, 4, 1, 0.2];

    [Fact]
    public void LowAndHighAddToTheChannelPower()
    {
        var got = Spectral.BandEnergyRatio(Ten, P, 3.7, (0.25, 8.6));
        double want = Spectral.ChannelPower(Ten, P, 0.25, 8.6);
        Assert.Equal(want, got.Low + got.High, 1e-12 * want);
    }

    [Fact]
    public void MirroringInvertsTheRatio()
    {
        var there = Spectral.BandEnergyRatio(Ten, P, 4.5);
        var back = Spectral.BandEnergyRatio(Ten, [.. P.Reverse()], 4.5);
        Assert.Equal(1 / there.Ratio, back.Ratio, 1e-12 * back.Ratio);
        Assert.Equal(-there.RatioDb, back.RatioDb, 1e-12 * Math.Abs(back.RatioDb));
    }

    [Fact]
    public void NoLowPowerIsInfinite()
    {
        var got = Spectral.BandEnergyRatio(Ten, [.. P.Select((v, k) => k < 5 ? 0 : v)], 4.5);
        Assert.Equal(0, got.Low);
        Assert.Equal(double.PositiveInfinity, got.Ratio);
        Assert.Equal(double.PositiveInfinity, got.RatioDb);
    }

    [Fact]
    public void NoHighPowerIsZero()
    {
        var got = Spectral.BandEnergyRatio(Ten, [.. P.Select((v, k) => k < 5 ? v : 0)], 4.5);
        Assert.Equal(0, got.Ratio);
        Assert.Equal(double.NegativeInfinity, got.RatioDb);
    }

    [Theory]
    [InlineData(100)]
    [InlineData(500)]
    [InlineData(700)]
    [InlineData(1000)]
    public void RatiosPastTheDoublesKeepTheirDb(int k)
    {
        // 2^-k below the split and 2^k above: ratio 2^2k, whose dB is finite though the ratio
        // need not be (ADR 0809)
        double[] p = [.. Ten.Select(f => Math.ScaleB(1, f < 5 ? -k : k))];
        double want = 20 * k * Math.Log10(2);
        Assert.Equal(want, Spectral.BandEnergyRatio(Ten, p, 4.5).RatioDb, want * 1e-14);
        Assert.Equal(-want, Spectral.BandEnergyRatio(Ten, [.. p.Select(v => 1 / v)], 4.5).RatioDb, want * 1e-14);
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
        // ADR 0815: the bin powers psd·Δ and the products width·density are subnormal or 0
        foreach (bool banded in new[] { false, true })
        {
            var a = Spectral.BandEnergyRatio(Ten, P, 3.5, banded ? (0.25, 8.75) : null);
            var b = Spectral.BandEnergyRatio(Scaled(Ten, j), Scaled(P, k), Math.ScaleB(3.5, j),
                banded ? (Math.ScaleB(0.25, j), Math.ScaleB(8.75, j)) : null);
            Assert.Equal(a with { Low = Math.ScaleB(a.Low, j + k), High = Math.ScaleB(a.High, j + k) }, b);
        }
    }
}
