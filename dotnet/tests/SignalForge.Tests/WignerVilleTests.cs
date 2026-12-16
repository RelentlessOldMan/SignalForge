using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Wigner–Ville distribution (conventions: Wigner-Ville distribution; ADR 0919).</summary>
public class WignerVilleTests
{
    [Fact]
    public void ThreeSamplesByHand()
    {
        var w = Spectral.WignerVille([1.0, 2.0, -1.0]);
        Assert.Equal(3, w.Length);
        Assert.All(w[0], v => Assert.Equal(1, v, 1e-12));
        Assert.Equal(2, w[1][0], 1e-12);
        Assert.Equal(5, w[1][1], 1e-12);
        Assert.Equal(5, w[1][2], 1e-12);
    }

    [Fact]
    public void MatchesDirectSum()
    {
        var rng = new Random(5);
        var x = new Complex[11];
        for (int i = 0; i < x.Length; i++)
            x[i] = new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5);
        foreach (int m in new[] { 11, 6, 25, 1, 2 })
        {
            var w = Spectral.WignerVille(x, m);
            for (int n = 0; n < x.Length; n++)
            {
                Assert.Equal(m, w[n].Length);
                int lim = Math.Min(Math.Min(n, x.Length - 1 - n), (m - 1) / 2);
                for (int k = 0; k < m; k++)
                {
                    Complex sum = 0;
                    for (int t = -lim; t <= lim; t++)
                        sum += x[n + t] * Complex.Conjugate(x[n - t]) * Complex.FromPolarCoordinates(1, -2 * Math.PI * k * t / m);
                    Assert.Equal(sum.Real, w[n][k], 1e-12);
                }
            }
        }
    }

    [Fact]
    public void ChirpTracksInstantaneousFrequency()
    {
        const double f0 = 0.05, rate = 0.3 / 128;
        var x = new Complex[128];
        for (int n = 0; n < x.Length; n++)
            x[n] = Complex.FromPolarCoordinates(1, 2 * Math.PI * (f0 * n + rate * n * n / 2));
        var w = Spectral.WignerVille(x);
        foreach (int row in new[] { 32, 64, 96 })
        {
            int best = Array.IndexOf(w[row], w[row].Max());
            Assert.Equal((int)Math.Round((f0 + rate * row) * 2 * 128), best);
        }
    }

    [Fact]
    public void LargeAndSmallSamples()
    {
        var w = Spectral.WignerVille([Math.ScaleB(3, 500)]);
        Assert.Equal(Math.ScaleB(9, 1000), w[0][0]);
        w = Spectral.WignerVille([Math.ScaleB(3, -500)]);
        Assert.Equal(Math.ScaleB(9, -1000), w[0][0]);
    }

    [Fact]
    public void BadArguments()
    {
        Assert.Throws<ArgumentException>(() => Spectral.WignerVille(ReadOnlySpan<double>.Empty));
        Assert.Throws<ArgumentException>(() => Spectral.WignerVille([1.0, double.NaN]));
        Assert.Throws<ArgumentException>(() => Spectral.WignerVille([Complex.One, new Complex(0, double.NegativeInfinity)]));
        Assert.Throws<ArgumentException>(() => Spectral.WignerVille([new Complex(double.NaN, 0), Complex.One]));
        Assert.Throws<ArgumentOutOfRangeException>(() => Spectral.WignerVille([1.0, 2.0], 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => Spectral.WignerVille([1.0, 2.0], -1));
        var e = Assert.Throws<ArgumentException>(() => Spectral.WignerVille([1.0, double.NaN], 0));
        Assert.Equal("samples", e.ParamName);
    }
}
