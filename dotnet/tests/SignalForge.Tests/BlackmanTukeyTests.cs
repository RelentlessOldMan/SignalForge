using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Blackman-Tukey PSD (ADR 0681).</summary>
public class BlackmanTukeyTests
{
    private static double Gauss(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());

    private static int Bin(int i, int m) => (i + m - (m / 2)) % m; // the shifted order

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void RectangularFullLagIsThePeriodogram(bool cx)
    {
        var rng = new Random(1);
        for (int draw = 0; draw < 50; draw++)
        {
            int n = rng.Next(1, 40), m = rng.Next((2 * n) - 1, 100);
            Complex[] x = [.. Enumerable.Range(0, n).Select(_ => new Complex(Gauss(rng), cx ? Gauss(rng) : 0))];
            SpectralDensity d = cx
                ? Spectral.BlackmanTukeyPsd(x, 3.0, n - 1, WindowType.Rectangular, nfft: m)
                : Spectral.BlackmanTukeyPsd([.. x.Select(v => v.Real)], 3.0, n - 1, WindowType.Rectangular, nfft: m,
                    oneSided: false);
            var want = new double[m];
            for (int k = 0; k < m; k++)
            {
                Complex s = Complex.Zero;
                for (int j = 0; j < n; j++)
                    s += x[j] * Complex.Exp(new Complex(0, -2 * Math.PI * j * k / m));
                want[k] = s.Magnitude * s.Magnitude / (n * 3.0);
            }
            double big = want.Max();
            for (int i = 0; i < m; i++)
                Assert.True(Math.Abs(d.Psd[i] - want[Bin(i, m)]) <= 1e-10 * big, $"{draw} {i}");
        }
    }

    [Fact]
    public void MatchesTheDirectSum()
    {
        var rng = new Random(2);
        WindowType[] names = [WindowType.Hann, WindowType.Hamming, WindowType.Blackman, WindowType.Flattop];
        for (int draw = 0; draw < 50; draw++)
        {
            int n = rng.Next(2, 30), lag = rng.Next(0, n), m = (2 * lag) + 1 + rng.Next(0, 5);
            Complex[] x = [.. Enumerable.Range(0, n).Select(_ => new Complex(Gauss(rng), Gauss(rng)))];
            WindowType name = names[rng.Next(names.Length)];
            double[] w = Spectral.Window(name, (2 * lag) + 1, symmetric: true);
            var r = new Complex[lag + 1];
            for (int l = 0; l <= lag; l++)
            {
                for (int i = 0; i + l < n; i++)
                    r[l] += x[i + l] * Complex.Conjugate(x[i]);
                r[l] /= n;
            }
            var want = new double[m];
            for (int k = 0; k < m; k++)
            {
                Complex s = Complex.Zero;
                for (int l = -lag; l <= lag; l++)
                    s += w[lag + l] * (l >= 0 ? r[l] : Complex.Conjugate(r[-l])) * Complex.Exp(new Complex(0, -2 * Math.PI * l * k / m));
                want[k] = s.Real;
            }
            SpectralDensity d = Spectral.BlackmanTukeyPsd(x, 1.0, lag, name, nfft: m);
            double big = want.Max(Math.Abs);
            for (int i = 0; i < m; i++)
                Assert.True(Math.Abs(d.Psd[i] - want[Bin(i, m)]) <= 1e-12 * big, $"{draw} {i}");
            Assert.Equal(w[lag] / w.Sum(), d.EnbwHz, 1e-14);
        }
    }

    [Fact]
    public void IsNegativeWhereTheHandSumIs()
    {
        // r = [1, 2/3]: P = 1 + (4/3) cos(2πk/4), shifted [−1/3, 1, 7/3, 1]
        double[] p = Spectral.BlackmanTukeyPsd([1.0, 1, 1], 1.0, 1, WindowType.Rectangular, nfft: 4, oneSided: false).Psd;
        double[] want = [-1.0 / 3, 1, 7.0 / 3, 1];
        for (int i = 0; i < 4; i++)
            Assert.Equal(want[i], p[i], 1e-15);
    }

    [Fact]
    public void IntegratesToTheWindowedMeanPower()
    {
        var rng = new Random(3);
        double[] x = [.. Enumerable.Range(0, 64).Select(_ => Gauss(rng))];
        SpectralDensity d = Spectral.BlackmanTukeyPsd(x, 8.0, 10, nfft: 64);
        double power = x.Sum(v => v * v) / 64;
        Assert.Equal(power, d.Psd.Sum() * d.BinWidth, 1e-12 * power);
    }

    [Theory]
    [InlineData(1)]
    [InlineData(-1)]
    [InlineData(500)]
    [InlineData(-540)]
    public void ScalesWithTheSquareOfTheSamples(int k)
    {
        var rng = new Random(4);
        Complex[] x = [.. Enumerable.Range(0, 20).Select(_ => new Complex(Gauss(rng), Gauss(rng)))];
        double[] a = Spectral.BlackmanTukeyPsd(x, 1.0, 6).Psd;
        Complex[] y = [.. x.Select(v => new Complex(Math.ScaleB(v.Real, k), Math.ScaleB(v.Imaginary, k)))];
        Assert.Equal(a.Select(v => Math.ScaleB(v, 2 * k)), Spectral.BlackmanTukeyPsd(y, 1.0, 6).Psd);
    }

    [Fact]
    public void AllZeroSamplesGiveZeros() =>
        Assert.Equal([0.0, 0, 0], Spectral.BlackmanTukeyPsd([0.0, 0, 0, 0, 0], 1.0, 2).Psd);

    [Fact]
    public void RejectsBadArguments()
    {
        var ex = Assert.ThrowsAny<ArgumentException>(() => Spectral.BlackmanTukeyPsd([1.0, 2], 1.0, 2));
        Assert.Contains("max_lag", ex.Message, StringComparison.Ordinal);
        Assert.ThrowsAny<ArgumentException>(() => Spectral.BlackmanTukeyPsd([1.0, 2], 1.0, -1));
        ex = Assert.ThrowsAny<ArgumentException>(() => Spectral.BlackmanTukeyPsd([1.0, 2, 3], 1.0, 2, nfft: 4));
        Assert.Contains("nfft", ex.Message, StringComparison.Ordinal);
        Assert.ThrowsAny<ArgumentException>(() => Spectral.BlackmanTukeyPsd([1.0, 2, 3], 1.0, 1, WindowType.Kaiser));
        Assert.ThrowsAny<ArgumentException>(() => Spectral.BlackmanTukeyPsd([1.0, 2, 3], 1.0, 1, beta: 2.0));
        Assert.ThrowsAny<ArgumentException>(() => Spectral.BlackmanTukeyPsd(ReadOnlySpan<double>.Empty, 1.0, 0));
        Assert.ThrowsAny<ArgumentException>(() => Spectral.BlackmanTukeyPsd([1.0, double.NaN], 1.0, 0));
        Assert.ThrowsAny<ArgumentException>(() => Spectral.BlackmanTukeyPsd([1.0, 2], 0.0, 0));
    }
}
