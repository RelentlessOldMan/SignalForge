using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Harmonic-to-noise ratio (conventions: Spectra, Harmonic-to-noise ratio; ADR 0143).</summary>
public class HarmonicToNoiseTests
{
    private static readonly double[] Freqs = [.. Enumerable.Range(0, 64).Select(k => 5.0 * k)];
    private static readonly double[] Psd = [.. Freqs.Select(f => 1 + Math.Pow(Math.Cos(f / 7), 2))];

    [Fact]
    public void ScalingPsdLeavesRatioUnchanged()
    {
        var a = Spectral.HarmonicToNoise(Freqs, Psd, 40, 5);
        var b = Spectral.HarmonicToNoise(Freqs, [.. Psd.Select(p => 9 * p)], 40, 5);
        Assert.Equal(a.Ratio, b.Ratio, 1e-12 * a.Ratio);
        Assert.Equal(9 * a.Harmonic, b.Harmonic, 1e-12 * b.Harmonic);
    }

    [Fact]
    public void SineInWhiteNoise()
    {
        // A unit sine on a bin has power 1/2; white noise of variance 0.01 spreads 0.01 over the
        // one-sided spectrum, so the ratio is about 50. The noise sum has a spread of about 2 %.
        const int n = 4096;
        const double fs = 4096, f0 = 1000, sigma = 0.1;
        var rng = new Random(143);
        var x = new Complex[n];
        for (int i = 0; i < n; i++)
        {
            double g = Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());
            x[i] = Math.Sin(2 * Math.PI * f0 * i / fs) + sigma * g;
        }
        double[] psd = [.. Spectral.Fft(x).Take(n / 2 + 1).Select(v => 2 * v.Magnitude * v.Magnitude / ((double)n * n))];
        double[] f = [.. Enumerable.Range(0, n / 2 + 1).Select(k => k * fs / n)];
        var got = Spectral.HarmonicToNoise(f, psd, f0, 0);
        Assert.InRange(got.Ratio, 45, 55);
    }

    [Theory]
    [InlineData(100)]
    [InlineData(500)]
    [InlineData(700)]
    [InlineData(1000)]
    public void RatiosPastTheDoublesKeepTheirDb(int k)
    {
        // the harmonics times 2^k and the rest times 2^-k add 2k 10 log10(2) dB, whether or not
        // the ratio is a double (ADR 0809)
        double base0 = Spectral.HarmonicToNoise(Freqs, Psd, 35, 0).RatioDb, step = 20 * k * Math.Log10(2);
        foreach (int s in new[] { 1, -1 })
        {
            double[] p = [.. Freqs.Select((f, i) => Math.ScaleB(Psd[i], f > 0 && f % 35 == 0 ? s * k : -s * k))];
            double want = base0 + s * step;
            Assert.Equal(want, Spectral.HarmonicToNoise(Freqs, p, 35, 0).RatioDb, Math.Abs(want) * 1e-14);
        }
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
        // ADR 0815: the bin powers psd·Δ are subnormal or 0
        var a = Spectral.HarmonicToNoise(Freqs, Psd, 40, 5);
        var b = Spectral.HarmonicToNoise(Scaled(Freqs, j), Scaled(Psd, k), Math.ScaleB(40.0, j), Math.ScaleB(5.0, j));
        Assert.Equal(a with { Harmonic = Math.ScaleB(a.Harmonic, j + k), Noise = Math.ScaleB(a.Noise, j + k) }, b);
    }

    [Fact]
    public void TheSmallestFundamentalTakesHalfWidthZero()
    {
        // ADR 0824: f0/2 rounded to 0, and f/f0 passed the doubles; 2^-1074 divides every bin
        var got = Spectral.HarmonicToNoise([0.0, 1, 2, 3], [1.0, 1, 1, 1], double.Epsilon, 0);
        Assert.Equal((3.0, 1.0), (got.Harmonic, got.Noise));
    }

    [Fact]
    public void AHarmonicPastTheLargestDoubleIsFound()
    {
        // ADR 0824: 2 f0 = 2^1024 passed the doubles, so the bin 2^1021 below it was noise
        double b = Math.ScaleB(1, 1021);
        var got = Spectral.HarmonicToNoise([0.0, b, 2 * b, 3 * b, 4 * b, 5 * b, 6 * b, 7 * b], [.. Enumerable.Repeat(Math.ScaleB(1, -30), 8)], 4 * b, 1.5 * b);
        Assert.Equal((Math.ScaleB(b, -28), Math.ScaleB(b, -28)), (got.Harmonic, got.Noise));
    }
}
