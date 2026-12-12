using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Spectral flatness (conventions: Spectra, Spectral flatness; ADR 0120).</summary>
public class SpectralFlatnessTests
{
    private static double Gauss(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());

    private static double[] Axis(int n) => [.. Enumerable.Range(0, n).Select(k => (double)k)];

    [Theory]
    [InlineData(1.0, 10.0, 100)]
    [InlineData(0.5, 2.0, 37)]
    [InlineData(3.0, 1e-3, 250)]
    public void TwoLevelClosedForm(double x, double y, int count)
    {
        const int N = 1000;
        double[] psd = [.. Enumerable.Range(0, N).Select(k => k < count ? x : y)];
        double a = (double)count / N;
        double want = Math.Pow(x, a) * Math.Pow(y, 1 - a) / (a * x + (1 - a) * y);
        var r = Spectral.SpectralFlatness(Axis(N), psd);
        Assert.Equal(want, r.Flatness, want * 1e-12);
        Assert.Equal(10 * Math.Log10(want), r.FlatnessDb, 1e-10);
    }

    [Fact]
    public void AToneIsFarFromFlat()
    {
        const int N = 4096;
        var rng = new Random(120);
        double[] x = [.. Enumerable.Range(0, N).Select(n => Math.Cos(2 * Math.PI * 200 * n / N) + 1e-6 * Gauss(rng))];
        var d = Spectral.WelchPsd(x, 1.0, nperseg: N);
        Assert.True(Spectral.SpectralFlatness(d.Frequencies, d.Psd).Flatness < 1e-6);
    }

    [Fact]
    public void WhiteNoiseIsNearlyFlat()
    {
        // a periodogram bin of white noise is exponential, so E ln d = ln E d − Euler's γ
        const int N = 1 << 16;
        var rng = new Random(1200);
        var x = new Complex[N];
        for (int i = 0; i < N; i++)
            x[i] = new Complex(Gauss(rng), Gauss(rng));
        var d = Spectral.WelchPsd(x, 1.0, nperseg: N, window: WindowType.Rectangular);
        double want = Math.Exp(-0.5772156649);
        Assert.Equal(want, Spectral.SpectralFlatness(d.Frequencies, d.Psd).Flatness, want * 1e-2);
    }

    [Fact]
    public void ScalingThePsdLeavesTheFlatness()
    {
        var rng = new Random(3);
        double[] p = [.. Enumerable.Range(0, 64).Select(_ => 0.1 + 1.9 * rng.NextDouble())];
        double[] q = [.. p.Select(v => 1e6 * v)];
        var a = Spectral.SpectralFlatness(Axis(64), p, (10.3, 40.8));
        var b = Spectral.SpectralFlatness(Axis(64), q, (10.3, 40.8));
        Assert.Equal(a.Flatness, b.Flatness, a.Flatness * 1e-12);
        Assert.Equal(1e6 * a.ArithmeticMean, b.ArithmeticMean, 1e6 * a.ArithmeticMean * 1e-12);
    }

    [Fact]
    public void FlatnessIsAtMostOne()
    {
        var rng = new Random(4);
        for (int t = 0; t < 20; t++)
        {
            double[] p = [.. Enumerable.Range(0, 50).Select(_ => rng.NextDouble())];
            double f = Spectral.SpectralFlatness(Axis(50), p).Flatness;
            Assert.InRange(f, 0, 1 + 1e-15);
        }
    }

    [Theory]
    [InlineData(-900)]
    [InlineData(-500)]
    [InlineData(500)]
    [InlineData(900)]
    public void FlatPsdFarFromOne(int k)
    {
        // a flat PSD has G = A = its level and flatness exactly 1; the logs of a level near 2^±900
        // are near ±624, whose rounding exp used to magnify 600 times (ADR 0703)
        double level = Math.ScaleB(1.7, k);
        SpectralFlatness r = Spectral.SpectralFlatness(Axis(10), [.. Enumerable.Repeat(level, 10)]);
        Assert.InRange(r.Flatness, 1 - 4.5e-16, 1);
        Assert.Equal(level, r.GeometricMean, level * 4.5e-16);
        Assert.InRange(r.FlatnessDb, -2e-15, 0);
    }

    [Fact]
    public void FlatPsdRoundingAboveTheMean()
    {
        // at this level the mean log rounds just above ln A: flatness is still exactly 1, and G is
        // within an ulp of the level but not above A
        double level = BitConverter.Int64BitsToDouble(0x416F35196BBC152A);
        SpectralFlatness r = Spectral.SpectralFlatness(Axis(6), [.. Enumerable.Repeat(level, 6)]);
        Assert.Equal(1.0, r.Flatness);
        Assert.Equal(0.0, r.FlatnessDb);
        Assert.True(r.GeometricMean <= r.ArithmeticMean);
        Assert.InRange(r.GeometricMean, Math.BitDecrement(level), Math.BitIncrement(level));
    }

    [Fact]
    public void SubnormalGeometricMean()
    {
        // G = 3^0.5 2^-1037, subnormal with 37 bits; A = (2^-1074 + 3 2^-1000)/2, so to well below an
        // ulp G/A = 2^-36 / 3^0.5, which G/A computed from the subnormal G would miss by about 1e-11
        SpectralFlatness r = Spectral.SpectralFlatness(Axis(2), [double.Epsilon, Math.ScaleB(3.0, -1000)]);
        double f = Math.ScaleB(1.0, -36) / Math.Sqrt(3), db = -360 * Math.Log10(2) - 5 * Math.Log10(3);
        Assert.Equal(f, r.Flatness, f * 1e-14);
        Assert.Equal(db, r.FlatnessDb, -db * 1e-14);
    }

    [Fact]
    public void GeometricMeanFarBelowTheMean()
    {
        // G = 2^-25.5 while A = 2^1022: ln(G/A) is about -726, past exp's range; the mean log's
        // rounding, near 1e-13 for this spread, passes to G
        SpectralFlatness r = Spectral.SpectralFlatness(Axis(2), [double.Epsilon, Math.ScaleB(1.0, 1023)]);
        double g = Math.ScaleB(Math.Sqrt(2), -26);
        Assert.Equal(g, r.GeometricMean, g * 1e-12);
        Assert.Equal(Math.ScaleB(1.0, 1022), r.ArithmeticMean);
        Assert.Equal(-10475 * Math.Log10(2), r.FlatnessDb, 10475 * Math.Log10(2) * 1e-15);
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
        double[] f = [0, 1, 2, 3, 4, 5, 6], p = [0.3, 1.7, 2.9, 0.1, 5.3, 0.4, 1.1];
        (double, double)? band = banded ? (0.25, 5.75) : null;
        var a = Spectral.SpectralFlatness(f, p, band);
        var b = Spectral.SpectralFlatness(Scaled(f, j), Scaled(p, k),
            banded ? (Math.ScaleB(0.25, j), Math.ScaleB(5.75, j)) : null);
        Assert.Equal(a with { GeometricMean = Math.ScaleB(a.GeometricMean, k), ArithmeticMean = Math.ScaleB(a.ArithmeticMean, k) }, b);
    }
}
