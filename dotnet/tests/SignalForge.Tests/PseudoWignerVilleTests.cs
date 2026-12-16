using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Pseudo Wigner–Ville distribution (conventions: Pseudo Wigner-Ville distribution; ADR 0920).</summary>
public class PseudoWignerVilleTests
{
    [Fact]
    public void ThreeSamplesByHand()
    {
        var w = Spectral.PseudoWignerVille([1.0, 2.0, -1.0], [0.5, 1.0, 0.5]);
        Assert.All(w[0], v => Assert.Equal(1, v, 1e-12));
        Assert.Equal(3, w[1][0], 1e-12);
        Assert.Equal(4.5, w[1][1], 1e-12);
        Assert.Equal(4.5, w[1][2], 1e-12);
    }

    [Fact]
    public void WideWindowOfOnesIsTheWignerVille()
    {
        var rng = new Random(9);
        var x = new Complex[13];
        for (int i = 0; i < x.Length; i++)
            x[i] = new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5);
        var ones = Enumerable.Repeat(1.0, 27).ToArray();
        foreach (int? m in new int?[] { null, 6, 30 })
        {
            var a = Spectral.PseudoWignerVille(x, ones, m);
            var b = Spectral.WignerVille(x, m);
            for (int n = 0; n < x.Length; n++)
                Assert.Equal(b[n], a[n]);
        }
    }

    [Fact]
    public void MatchesDirectSumWithAnAsymmetricWindow()
    {
        var rng = new Random(10);
        var x = new Complex[12];
        for (int i = 0; i < x.Length; i++)
            x[i] = new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5);
        double[] h = [0.1, 0.4, 1.0, 0.7, -0.2];
        foreach (int m in new[] { 12, 3, 20 })
        {
            var w = Spectral.PseudoWignerVille(x, h, m);
            for (int n = 0; n < x.Length; n++)
            {
                int lim = Math.Min(Math.Min(n, x.Length - 1 - n), Math.Min(2, (m - 1) / 2));
                for (int k = 0; k < m; k++)
                {
                    Complex sum = 0;
                    for (int t = -lim; t <= lim; t++)
                        sum += h[2 + t] * x[n + t] * Complex.Conjugate(x[n - t]) * Complex.FromPolarCoordinates(1, -2 * Math.PI * k * t / m);
                    Assert.Equal(sum.Real, w[n][k], 1e-12);
                }
            }
        }
    }

    [Fact]
    public void BadArguments()
    {
        Assert.Throws<ArgumentException>(() => Spectral.PseudoWignerVille(ReadOnlySpan<double>.Empty, [1.0]));
        Assert.Throws<ArgumentException>(() => Spectral.PseudoWignerVille([new Complex(0, double.NaN)], [1.0]));
        Assert.Throws<ArgumentException>(() => Spectral.PseudoWignerVille([1.0, 2.0], ReadOnlySpan<double>.Empty));
        Assert.Throws<ArgumentException>(() => Spectral.PseudoWignerVille([1.0, 2.0], [1.0, 1.0]));
        Assert.Throws<ArgumentException>(() => Spectral.PseudoWignerVille([1.0, 2.0], [1.0, double.NaN, 1.0]));
        Assert.Throws<ArgumentException>(() => Spectral.PseudoWignerVille([1.0, 2.0], [double.PositiveInfinity]));
        Assert.Throws<ArgumentOutOfRangeException>(() => Spectral.PseudoWignerVille([1.0, 2.0], [1.0], 0));
        var e = Assert.Throws<ArgumentException>(() => Spectral.PseudoWignerVille([1.0, double.NaN], [1.0, 1.0]));
        Assert.Equal("samples", e.ParamName);
        e = Assert.Throws<ArgumentException>(() => Spectral.PseudoWignerVille([1.0, 2.0], [1.0, 1.0], 0));
        Assert.Equal("lagWindow", e.ParamName);
    }
}
