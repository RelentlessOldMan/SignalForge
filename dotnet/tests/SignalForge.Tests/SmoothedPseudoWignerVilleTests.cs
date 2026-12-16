using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Smoothed pseudo Wigner–Ville distribution (conventions: Smoothed pseudo Wigner-Ville distribution; ADR 0921).</summary>
public class SmoothedPseudoWignerVilleTests
{
    private static Complex[] Random(int n, int seed)
    {
        var rng = new Random(seed);
        var x = new Complex[n];
        for (int i = 0; i < n; i++)
            x[i] = new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5);
        return x;
    }

    [Fact]
    public void ThreeSamplesByHand()
    {
        var w = Spectral.SmoothedPseudoWignerVille([1.0, 2.0, -1.0], [0.5, 1.0, 0.5], [1.0, 1.0, 1.0]);
        double[][] want = [[4, 5.5, 5.5], [5, 6.5, 6.5], [4, 5.5, 5.5]];
        for (int n = 0; n < 3; n++)
        {
            for (int k = 0; k < 3; k++)
                Assert.Equal(want[n][k], w[n][k], 1e-12);
        }
    }

    [Fact]
    public void TimeWindowOfOneIsThePseudo()
    {
        var x = Random(13, 11);
        double[] h = [0.1, 0.4, 1.0, 0.7, -0.2];
        foreach (int? m in new int?[] { null, 5, 30 })
        {
            var a = Spectral.SmoothedPseudoWignerVille(x, h, [1.0], m);
            var b = Spectral.PseudoWignerVille(x, h, m);
            for (int n = 0; n < x.Length; n++)
                Assert.Equal(b[n], a[n]);
        }
    }

    [Fact]
    public void ImpulseSpreadsByTheTimeWindow()
    {
        var x = new double[9];
        x[4] = 3;
        var w = Spectral.SmoothedPseudoWignerVille(x, [1.0, 0.25, 1.0], [0.5, 2.0, 1.0]);
        for (int n = 0; n < 9; n++)
        {
            double want = n switch { 3 => 2.25, 4 => 4.5, 5 => 1.125, _ => 0 };
            Assert.All(w[n], v => Assert.Equal(want, v, 1e-12));
        }
    }

    [Fact]
    public void MatchesDirectSum()
    {
        var x = Random(11, 12);
        double[] h = [0.3, -0.5, 1.0, 0.2, 0.9, -0.1, 0.4];
        double[] g = [0.7, -0.3, 1.2, 0.5, 0.1];
        foreach (int m in new[] { 11, 4, 19, 1 })
        {
            var w = Spectral.SmoothedPseudoWignerVille(x, h, g, m);
            for (int n = 0; n < x.Length; n++)
            {
                for (int k = 0; k < m; k++)
                {
                    Complex sum = 0;
                    for (int p = -2; p <= 2; p++)
                    {
                        int c = n + p;
                        if (c < 0 || c >= x.Length)
                            continue;
                        int lim = Math.Min(Math.Min(c, x.Length - 1 - c), Math.Min(3, (m - 1) / 2));
                        for (int t = -lim; t <= lim; t++)
                            sum += g[2 + p] * h[3 + t] * x[c + t] * Complex.Conjugate(x[c - t]) * Complex.FromPolarCoordinates(1, -2 * Math.PI * k * t / m);
                    }
                    Assert.Equal(sum.Real, w[n][k], 1e-12);
                }
            }
        }
    }

    [Fact]
    public void TimeWindowLongerThanTheSignal()
    {
        var x = Random(4, 13);
        var w = Spectral.SmoothedPseudoWignerVille(x, [1.0], Enumerable.Repeat(1.0, 21).ToArray());
        double total = x.Sum(v => v.Magnitude * v.Magnitude);
        Assert.All(w, row => Assert.All(row, v => Assert.Equal(total, v, 1e-12)));
    }

    [Fact]
    public void BadArguments()
    {
        Assert.Throws<ArgumentException>(() => Spectral.SmoothedPseudoWignerVille(ReadOnlySpan<double>.Empty, [1.0], [1.0]));
        Assert.Throws<ArgumentException>(() => Spectral.SmoothedPseudoWignerVille([1.0, double.NaN], [1.0], [1.0]));
        Assert.Throws<ArgumentException>(() => Spectral.SmoothedPseudoWignerVille([1.0, 2.0], [1.0, 1.0], [1.0]));
        Assert.Throws<ArgumentException>(() => Spectral.SmoothedPseudoWignerVille([1.0, 2.0], [1.0], ReadOnlySpan<double>.Empty));
        Assert.Throws<ArgumentException>(() => Spectral.SmoothedPseudoWignerVille([1.0, 2.0], [1.0], [1.0, 1.0]));
        Assert.Throws<ArgumentException>(() => Spectral.SmoothedPseudoWignerVille([1.0, 2.0], [1.0], [double.NegativeInfinity]));
        Assert.Throws<ArgumentException>(() => Spectral.SmoothedPseudoWignerVille([1.0, 2.0], [1.0], [1.0, double.NaN, 1.0]));
        Assert.Throws<ArgumentOutOfRangeException>(() => Spectral.SmoothedPseudoWignerVille([1.0, 2.0], [1.0], [1.0], 0));
        var e = Assert.Throws<ArgumentException>(() => Spectral.SmoothedPseudoWignerVille([1.0, 2.0], [1.0, 1.0], [1.0, 1.0]));
        Assert.Equal("lagWindow", e.ParamName);
        e = Assert.Throws<ArgumentException>(() => Spectral.SmoothedPseudoWignerVille([1.0, 2.0], [1.0], [1.0, 1.0], 0));
        Assert.Equal("timeWindow", e.ParamName);
    }
}
