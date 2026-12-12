using Xunit;

namespace SignalForge.Tests;

/// <summary>Spectral slope (conventions: Spectra, Spectral slope; ADR 0127).</summary>
public class SpectralSlopeTests
{
    private static readonly double[] P = [0, 1, 3, 2, 5, 0.5, 0, 4, 1, 0.2];
    private static readonly double[] Ten = [.. Enumerable.Range(0, 10).Select(k => (double)k)];

    private static double[] Axis(int m) => [.. Enumerable.Range(0, m).Select(k => (double)k)];

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(7)]
    [InlineData(64)]
    [InlineData(501)]
    public void ASampledLineGivesTheStaircaseSlope(int m)
    {
        double[] f = Axis(m);
        var got = Spectral.SpectralSlope(f, [.. f.Select(v => 5.0 + 0.3 * v)]);
        double want = 0.3 * (1 - 1.0 / ((double)m * m));
        Assert.Equal(want, got.Slope, 1e-11 * want);
        Assert.Equal(5.0 + 0.3 * (m - 1) / 2, got.Level, 1e-12 * got.Level);
    }

    [Fact]
    public void LevelTimesWidthIsTheBandPower()
    {
        var got = Spectral.SpectralSlope(Ten, P, band: (1.2, 7.9));
        double power = Spectral.SpectralMoments(Ten, P, band: (1.2, 7.9)).Power;
        Assert.Equal(power, got.Level * (7.9 - 1.2), 1e-12 * power);
        Assert.Equal(4.55, got.Center, 1e-12);
    }

    [Fact]
    public void MirroringNegatesTheSlope()
    {
        var got = Spectral.SpectralSlope(Ten, P);
        var mirrored = Spectral.SpectralSlope(Ten, [.. P.Reverse()]);
        Assert.Equal(-got.Slope, mirrored.Slope, 1e-12 * Math.Abs(got.Slope));
        Assert.Equal(got.Level, mirrored.Level, 1e-12 * got.Level);
    }

    [Fact]
    public void ShiftingTheAxisChangesOnlyTheCenter()
    {
        var want = Spectral.SpectralSlope(Ten, P);
        var got = Spectral.SpectralSlope([.. Ten.Select(f => f + 1e4)], P);
        Assert.Equal(want.Center + 1e4, got.Center, 1e-9);
        Assert.Equal(want.Level, got.Level, 1e-12 * want.Level);
        Assert.Equal(want.Slope, got.Slope, 1e-8 * Math.Abs(want.Slope));
    }

    [Fact]
    public void DbOfAnExponentialPsd()
    {
        // 10 log10 of 10^(-0.05 f) is -0.5 f dB: a dB line, flattened by the staircase.
        const int M = 40;
        double[] f = Axis(M);
        var got = Spectral.SpectralSlope(f, [.. f.Select(v => Math.Pow(10, -0.05 * v))], db: true);
        double want = -0.5 * (1 - 1.0 / (M * M));
        Assert.Equal(want, got.Slope, 1e-11 * Math.Abs(want));
    }

    [Theory]
    [InlineData(-1000, 0)]
    [InlineData(-400, 0)]
    [InlineData(400, 0)]
    [InlineData(1000, 0)]
    [InlineData(0, -1000)]
    [InlineData(0, 1000)]
    [InlineData(600, -900)]
    public void PowersOfTwoScaleTheFitExactly(int k, int j)
    {
        // the axis over 2^s and the PSD over 2^e before the sums, exactly, so no width cubed or
        // product leaves the doubles: the unit-scale fit scaled to the bit (ADR 0806)
        var want = Spectral.SpectralSlope(Ten, P);
        var got = Spectral.SpectralSlope([.. Ten.Select(v => Math.ScaleB(v, k))], [.. P.Select(v => Math.ScaleB(v, j))]);
        Assert.Equal(Math.ScaleB(want.Center, k), got.Center);
        Assert.Equal(Math.ScaleB(want.Level, j), got.Level);
        Assert.Equal(Math.ScaleB(want.Slope, j - k), got.Slope);
    }

    [Fact]
    public void ABandInsideOneTinyBinHasPower()
    {
        // density 2^-1000 over 2^-80 Hz: the band power underflows to 0, but the density is
        // positive, and the flat fit is that density (ADR 0806)
        double[] f = [.. Enumerable.Range(0, 4).Select(k => Math.ScaleB(k, -50))];
        double edge = Math.ScaleB(1.0, -50);
        var got = Spectral.SpectralSlope(f, [.. Enumerable.Repeat(Math.ScaleB(1.0, -1000), 4)],
            band: (edge, edge + Math.ScaleB(1.0, -80)));
        Assert.Equal(Math.ScaleB(1.0, -1000), got.Level);
        Assert.Equal(0.0, got.Slope);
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
        // ADR 0816: the bin powers psd·Δ are subnormal or 0, but the densities are not
        foreach (bool banded in new[] { false, true })
        {
            (double, double)? band = banded ? (0.25, 8.75) : null, scaled = banded ? (Math.ScaleB(0.25, j), Math.ScaleB(8.75, j)) : null;
            var a = Spectral.SpectralSlope(Ten, P, band);
            var b = Spectral.SpectralSlope(Scaled(Ten, j), Scaled(P, k), scaled);
            Assert.Equal(new SpectralSlope(Math.ScaleB(a.Center, j), Math.ScaleB(a.Level, k), Math.ScaleB(a.Slope, k - j)), b);
        }
    }
}
