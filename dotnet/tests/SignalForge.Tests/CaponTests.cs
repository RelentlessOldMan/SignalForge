using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Capon spectrum (ADR 0678).</summary>
public class CaponTests
{
    private static double Gauss(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void PeaksAtAToneWithItsPower(bool forwardBackward)
    {
        var rng = new Random(1);
        const double A = 1.5;
        Complex[] x = [.. Enumerable.Range(0, 4000).Select(k =>
            A * Complex.Exp(new Complex(0, 2 * Math.PI * 0.2 * k)) + 0.1 * new Complex(Gauss(rng), Gauss(rng)))];
        double[] grid = [.. Enumerable.Range(0, 201).Select(i => -0.5 + i / 200.0)];
        double[] c = Spectral.CaponSpectrum(x, 1.0, grid, 8, forwardBackward);
        int peak = Array.IndexOf(c, c.Max());
        Assert.Equal(0.2, grid[peak], 1e-12);
        // |A|² + σ²/m, σ² = 0.02
        double want = A * A + 0.02 / 8;
        Assert.True(Math.Abs(c[peak] - want) < 0.01 * want, $"{c[peak]}");
    }

    [Fact]
    public void RealSamplesGiveAnEvenSpectrum()
    {
        var rng = new Random(2);
        double[] x = [.. Enumerable.Range(0, 30).Select(k => Math.Cos(0.7 * k) + 0.1 * Gauss(rng))];
        double[] f = [0.05, 0.11, 0.3, 0.42];
        double[] a = Spectral.CaponSpectrum(x, 1.0, f, 5);
        double[] b = Spectral.CaponSpectrum(x, 1.0, [.. f.Select(v => -v)], 5);
        for (int i = 0; i < f.Length; i++)
            Assert.True(Math.Abs(a[i] - b[i]) <= 1e-9 * a[i], $"{a[i]} {b[i]}");
    }

    [Theory]
    [InlineData(1)]
    [InlineData(-1)]
    [InlineData(400)]
    [InlineData(-400)]
    public void ScalesWithTheSquareOfTheSamples(int k)
    {
        var rng = new Random(3);
        Complex[] x = [.. Enumerable.Range(0, 20).Select(_ => new Complex(Gauss(rng), 0.5))];
        double[] f = [0.0, 0.2, -0.35];
        double[] a = Spectral.CaponSpectrum(x, 1.0, f, 6);
        Complex[] y = [.. x.Select(v => new Complex(Math.ScaleB(v.Real, k), Math.ScaleB(v.Imaginary, k)))];
        Assert.Equal(a.Select(v => Math.ScaleB(v, 2 * k)), Spectral.CaponSpectrum(y, 1.0, f, 6));
    }

    [Fact]
    public void LiesBetweenTheBounds()
    {
        // λ_min(R̂)/m ≤ 1/(eᴴ R̂⁻¹ e) ≤ eᴴ R̂ e/m² (Cauchy–Schwarz), at every frequency
        var rng = new Random(4);
        double[] grid = [.. Enumerable.Range(0, 37).Select(i => -0.5 + i / 36.0)];
        for (int draw = 0; draw < 200; draw++)
        {
            int m = rng.Next(2, 8), n = rng.Next(2 * m - 1, 40), im = rng.Next(2);
            Complex[] x = [.. Enumerable.Range(0, n).Select(_ => new Complex(Gauss(rng), im * Gauss(rng)))];
            double[] c = Spectral.CaponSpectrum(x, 1.0, grid, m);
            int snaps = n - m + 1;
            double low = Spectral.CorrelationEigenvalues(x, m)[^1] / snaps / m;
            for (int fi = 0; fi < grid.Length; fi++)
            {
                double quad = 0;
                for (int s = 0; s < snaps; s++)
                {
                    Complex d = Complex.Zero; // e(f)ᴴ x_s
                    for (int i = 0; i < m; i++)
                        d += Complex.Exp(new Complex(0, -2 * Math.PI * grid[fi] * i)) * x[s + i];
                    quad += d.Real * d.Real + d.Imaginary * d.Imaginary;
                }
                double top = quad / snaps / (m * m);
                Assert.True(c[fi] >= low * (1 - 1e-9), $"{draw} {fi}: {c[fi]} < {low}");
                Assert.True(c[fi] <= top * (1 + 1e-9), $"{draw} {fi}: {c[fi]} > {top}");
            }
        }
    }

    [Fact]
    public void FuzzNeverGivesNaN()
    {
        var rng = new Random(5);
        for (int draw = 0; draw < 2000; draw++)
        {
            int n = rng.Next(2, 12), m = rng.Next(2, n + 1);
            double[] x = [.. Enumerable.Range(0, n).Select(_ =>
                rng.NextDouble() < 0.3 ? 0 : Math.ScaleB(Gauss(rng), rng.Next(-500, 500)))];
            double[] c;
            try
            {
                c = Spectral.CaponSpectrum(x, 1.0, [0.0, 0.25, 0.5], m, rng.NextDouble() < 0.5);
            }
            catch (ArgumentException)
            {
                continue;
            }
            Assert.All(c, v => Assert.True(v >= 0, $"{v}"));
        }
    }
}
