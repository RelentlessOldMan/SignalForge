using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Eigenvector-method pseudospectrum (ADR 0677).</summary>
public class EigenvectorTests
{
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void ResolvesTonesCloserThanABin(bool forwardBackward)
    {
        var rng = new Random(7);
        Complex[] x = [.. Enumerable.Range(0, 32).Select(k =>
            Complex.Exp(new Complex(0, 2 * Math.PI * 0.2 * k)) + 0.8 * Complex.Exp(new Complex(0, 2 * Math.PI * 0.23 * k + 1.0))
            + 0.01 * new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
        double[] grid = [.. Enumerable.Range(0, 2001).Select(i => -0.5 + i / 2000.0)];
        double[] p = Spectral.EigenvectorPseudospectrum(x, 1.0, grid, 2, 12, forwardBackward);
        double[] top = [.. Enumerable.Range(1, grid.Length - 2).Where(i => p[i - 1] < p[i] && p[i] >= p[i + 1])
            .OrderBy(i => p[i]).TakeLast(2).Select(i => grid[i]).Order()];
        Assert.True(Math.Abs(top[0] - 0.2) < 0.003, $"{top[0]}");
        Assert.True(Math.Abs(top[1] - 0.23) < 0.003, $"{top[1]}");
    }

    [Fact]
    public void RealSamplesGiveAnEvenPseudospectrum()
    {
        var rng = new Random(3);
        double[] x = [.. Enumerable.Range(0, 40).Select(k =>
            Math.Cos(2 * Math.PI * 0.11 * k) + 0.5 * Math.Cos(2 * Math.PI * 0.3 * k + 1) + 0.2 * (rng.NextDouble() - 0.5))];
        double[] f = [.. Enumerable.Range(0, 25).Select(i => 0.01 + 0.02 * i)];
        double[] a = Spectral.EigenvectorPseudospectrum(x, 1.0, f, 4, 10);
        double[] b = Spectral.EigenvectorPseudospectrum(x, 1.0, [.. f.Select(v => -v)], 4, 10);
        for (int i = 0; i < f.Length; i++)
            Assert.True(Math.Abs(a[i] - b[i]) <= 1e-9 * a[i], $"{a[i]} {b[i]}");
    }

    [Theory]
    [InlineData(-400)]
    [InlineData(-1)]
    [InlineData(1)]
    [InlineData(400)]
    public void ScalesWithTheSquareOfTheSamples(int k)
    {
        var rng = new Random(4);
        Complex[] x = [.. Enumerable.Range(0, 30).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
        double[] f = [.. Enumerable.Range(0, 11).Select(i => -0.5 + 0.1 * i)];
        double[] a = Spectral.EigenvectorPseudospectrum(x, 1.0, f, 3, 8);
        double[] b = Spectral.EigenvectorPseudospectrum([.. x.Select(z => new Complex(Math.ScaleB(z.Real, k), Math.ScaleB(z.Imaginary, k)))],
            1.0, f, 3, 8);
        Assert.Equal(a.Select(v => Math.ScaleB(v, 2 * k)), b);
    }

    // 1/Σ|eᴴv|²/λ lies between λ_min and the largest noise λ times MUSIC's 1/Σ|eᴴv|².
    [Fact]
    public void BetweenMusicTimesTheNoiseEigenvalues()
    {
        var rng = new Random(6);
        for (int t = 0; t < 200; t++)
        {
            int n = rng.Next(4, 30), m = rng.Next(2, (n + 1) / 2 + 1), p = rng.Next(1, m); // at least m snapshots
            Complex[] x = [.. Enumerable.Range(0, n).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
            double[] f = [.. Enumerable.Range(0, 9).Select(_ => rng.NextDouble() - 0.5)];
            double[] lam = Spectral.CorrelationEigenvalues(x, m);
            double[] ev = Spectral.EigenvectorPseudospectrum(x, 1.0, f, p, m);
            double[] music = Spectral.MusicPseudospectrum(x, 1.0, f, p, m);
            for (int i = 0; i < f.Length; i++)
            {
                Assert.True(ev[i] >= lam[^1] * music[i] * (1 - 1e-9), $"{ev[i]} {lam[^1] * music[i]}");
                Assert.True(ev[i] <= lam[p] * music[i] * (1 + 1e-9), $"{ev[i]} {lam[p] * music[i]}");
            }
        }
    }

    [Fact]
    public void NonnegativeOrArgumentException()
    {
        var rng = new Random(5);
        double[] f = [.. Enumerable.Range(0, 17).Select(i => -4.0 + 0.5 * i)];
        double Draw() => Math.ScaleB(rng.NextDouble() - 0.5, rng.Next(-500, 501));
        for (int t = 0; t < 2000; t++)
        {
            int n = rng.Next(3, 24), m = rng.Next(2, n + 1), p = rng.Next(1, m);
            bool complex = rng.NextDouble() < 0.5, fb = rng.NextDouble() < 0.5;
            Complex[] x = [.. Enumerable.Range(0, n).Select(_ => rng.NextDouble() < 0.3 ? Complex.Zero
                : new Complex(Draw(), complex ? Draw() : 0))];
            if (x.All(v => v == Complex.Zero))
                x[0] = 1;
            double[] v;
            try
            {
                v = complex ? Spectral.EigenvectorPseudospectrum(x, 8.0, f, p, m, fb)
                    : Spectral.EigenvectorPseudospectrum([.. x.Select(z => z.Real)], 8.0, f, p, m, fb);
            }
            catch (ArgumentException)
            {
                continue; // a noise eigenvalue that is not positive (ADR 0677)
            }
            Assert.All(v, y => Assert.True(y >= 0, $"{y}"));
        }
    }
}
