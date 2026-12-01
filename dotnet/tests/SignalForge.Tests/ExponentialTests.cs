using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Exponential amplitudes (ADR 0679).</summary>
public class ExponentialTests
{
    private static Complex Column(double f, double fs, int i) => Complex.Exp(new Complex(0, 2 * Math.PI * f / fs * i));

    [Fact]
    public void RecoversNoiselessExponentials()
    {
        var rng = new Random(1);
        for (int draw = 0; draw < 300; draw++)
        {
            int n = rng.Next(8, 80), k = rng.Next(1, 5);
            double[] f = [.. Enumerable.Range(-n / 2, n).OrderBy(_ => rng.Next()).Take(k)
                .Select(b => (b + 0.4 * (rng.NextDouble() - 0.5)) / n)];
            Complex[] a = [.. Enumerable.Range(0, k).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
            Complex[] x = [.. Enumerable.Range(0, n).Select(i => Enumerable.Range(0, k).Aggregate(Complex.Zero, (s, j) => s + a[j] * Column(f[j], 1.0, i)))];
            Complex[] got = Spectral.ExponentialAmplitudes(x, 1.0, f);
            for (int j = 0; j < k; j++)
                Assert.True(Complex.Abs(got[j] - a[j]) < 1e-9, $"{draw} {j}: {got[j]} {a[j]}");
        }
    }

    [Fact]
    public void ResidualIsOrthogonalToTheColumns()
    {
        var rng = new Random(2);
        double[] f = [50.0, -115.0, 155.0];
        for (int draw = 0; draw < 100; draw++)
        {
            int n = rng.Next(10, 60);
            Complex[] x = [.. Enumerable.Range(0, n).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
            Complex[] a = Spectral.ExponentialAmplitudes(x, 500.0, f);
            double big = x.Max(v => Complex.Abs(v));
            for (int j = 0; j < f.Length; j++)
            {
                Complex dot = Complex.Zero;
                for (int i = 0; i < n; i++)
                {
                    Complex r = x[i];
                    for (int c = 0; c < f.Length; c++)
                        r -= a[c] * Column(f[c], 500.0, i);
                    dot += Complex.Conjugate(Column(f[j], 500.0, i)) * r;
                }
                Assert.True(Complex.Abs(dot) < 1e-12 * n * big, $"{draw} {j}: {dot}");
            }
        }
    }

    [Fact]
    public void RealSamplesGiveConjugatePairs()
    {
        var rng = new Random(3);
        double[] x = [.. Enumerable.Range(0, 25).Select(i => Math.Cos(0.9 * i + 0.4) + 0.1 * (rng.NextDouble() - 0.5))];
        Complex[] a = Spectral.ExponentialAmplitudes(x, 1.0, [0.17, -0.17, 0.0]);
        Assert.True(Complex.Abs(a[1] - Complex.Conjugate(a[0])) <= 1e-12 * Complex.Abs(a[0]), $"{a[0]} {a[1]}");
        Assert.True(Math.Abs(a[2].Imaginary) < 1e-15, $"{a[2]}");
    }

    [Theory]
    [InlineData(1)]
    [InlineData(-1)]
    [InlineData(600)]
    [InlineData(-600)]
    public void ScalesWithTheSamples(int k)
    {
        var rng = new Random(4);
        Complex[] x = [.. Enumerable.Range(0, 30).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
        double[] f = [0.05, 0.3, -0.4];
        Complex[] a = Spectral.ExponentialAmplitudes(x, 1.0, f);
        Complex[] y = [.. x.Select(v => new Complex(Math.ScaleB(v.Real, k), Math.ScaleB(v.Imaginary, k)))];
        Complex[] b = Spectral.ExponentialAmplitudes(y, 1.0, f);
        Assert.Equal(a.Select(v => new Complex(Math.ScaleB(v.Real, k), Math.ScaleB(v.Imaginary, k))), b);
    }

    [Fact]
    public void FuzzThrowsOnlyArgumentException()
    {
        var rng = new Random(5);
        double[] pool = [0.0, 0.25, -0.75, 1.0, 0.5, -0.5, 1e300, 3.0];
        double[] rates = [1.0, 2.0, 0.75];
        for (int draw = 0; draw < 2000; draw++)
        {
            int n = rng.Next(0, 10);
            double[] x = [.. Enumerable.Range(0, n).Select(_ => Math.ScaleB(rng.NextDouble() - 0.5, rng.Next(-1000, 1000)))];
            double[] f = [.. Enumerable.Range(0, rng.Next(0, 4)).Select(_ => pool[rng.Next(pool.Length)])];
            try
            {
                Assert.Equal(f.Length, Spectral.ExponentialAmplitudes(x, rates[rng.Next(3)], f).Length);
            }
            catch (ArgumentException)
            {
            }
        }
    }
}
