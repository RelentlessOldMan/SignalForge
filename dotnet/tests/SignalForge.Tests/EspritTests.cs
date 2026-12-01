using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>ESPRIT frequencies (ADR 0670).</summary>
public class EspritTests
{
    private static Complex[] TwoCloseTones(int n)
    {
        var rng = new Random(7);
        return [.. Enumerable.Range(0, n).Select(k =>
            Complex.Exp(new Complex(0, 2 * Math.PI * 0.2 * k)) + 0.8 * Complex.Exp(new Complex(0, 2 * Math.PI * 0.23 * k + 1.0))
            + 0.01 * new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
    }

    [Theory]
    [InlineData(false, false)]
    [InlineData(true, false)]
    [InlineData(false, true)]
    [InlineData(true, true)]
    public void ResolvesTonesCloserThanABin(bool forwardBackward, bool totalLeastSquares)
    {
        double[] f = Spectral.EspritFrequencies(TwoCloseTones(32), 1.0, 2, 12, forwardBackward, totalLeastSquares);
        Assert.True(Math.Abs(f[0] - 0.2) < 0.003, $"{f[0]}");
        Assert.True(Math.Abs(f[1] - 0.23) < 0.003, $"{f[1]}");
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void RealSamplesGiveConjugatePairs(bool forwardBackward)
    {
        var rng = new Random(3);
        double[] x = [.. Enumerable.Range(0, 40).Select(k =>
            Math.Cos(2 * Math.PI * 0.11 * k) + 0.5 * Math.Cos(2 * Math.PI * 0.3 * k + 1) + 0.2 * (rng.NextDouble() - 0.5))];
        double[] f = Spectral.EspritFrequencies(x, 1.0, 4, 10, forwardBackward);
        for (int i = 0; i < f.Length; i++)
            Assert.True(Math.Abs(f[i] + f[^(i + 1)]) <= 1e-12, $"{f[i]} {f[^(i + 1)]}");
    }

    [Fact]
    public void InHalfOpenBand()
    {
        var rng = new Random(5);
        for (int t = 0; t < 200; t++)
        {
            int n = rng.Next(4, 24), m = rng.Next(2, n + 1), p = rng.Next(1, m);
            bool complex = rng.NextDouble() < 0.5, fb = rng.NextDouble() < 0.5;
            double[] re = [.. Enumerable.Range(0, n).Select(_ => rng.NextDouble() - 0.5)];
            double[] f = complex
                ? Spectral.EspritFrequencies([.. re.Select(v => new Complex(v, rng.NextDouble() - 0.5))], 8.0, p, m, fb)
                : Spectral.EspritFrequencies(re, 8.0, p, m, fb);
            Assert.Equal(p, f.Length);
            for (int i = 0; i < p; i++)
            {
                Assert.True(f[i] > -4.0 && f[i] <= 4.0, $"{f[i]}");
                Assert.True(i == 0 || f[i - 1] <= f[i]);
            }
        }
    }

    // Up to 30% zero samples, magnitudes 2^-spread..2^spread: ESPRIT returns frequencies in (−fs/2, fs/2] or throws
    // ArgumentException, nothing else. The QR iteration used to stall on Φ near a defective cluster at 0, on a
    // non-finite Φ, after balancing shrank Φ, on subnormal Householder columns (ADR 0671), and on a subnormal
    // Wilkinson shift (ADR 0675).
    [Theory]
    [InlineData(20, false)]
    [InlineData(1000, false)]
    [InlineData(1022, false)]
    [InlineData(20, true)]
    [InlineData(1000, true)]
    [InlineData(1022, true)]
    public void RecordsWithZerosAndWideRangeGiveValuesOrArgumentException(int spread, bool totalLeastSquares)
    {
        var rng = new Random(1);
        double Draw() => Math.ScaleB(rng.NextDouble() - 0.5, rng.Next(-spread, spread + 1));
        for (int t = 0; t < 20000; t++)
        {
            int n = rng.Next(3, 30), m = rng.Next(2, n + 1), p = rng.Next(1, m);
            bool complex = rng.NextDouble() < 0.5, fb = rng.NextDouble() < 0.5;
            Complex[] x = [.. Enumerable.Range(0, n).Select(_ => rng.NextDouble() < 0.3 ? Complex.Zero
                : new Complex(Draw(), complex ? Draw() : 0))];
            if (x.All(v => v == Complex.Zero))
                x[0] = 1;
            double[] f;
            try
            {
                f = complex ? Spectral.EspritFrequencies(x, 8.0, p, m, fb, totalLeastSquares)
                    : Spectral.EspritFrequencies([.. x.Select(v => v.Real)], 8.0, p, m, fb, totalLeastSquares);
            }
            catch (ArgumentException)
            {
                continue;
            }
            Assert.All(f, v => Assert.True(v > -4.0 && v <= 4.0, $"{v}"));
        }
    }

    [Theory]
    [InlineData(0, 3)]
    [InlineData(3, 3)]
    [InlineData(1, 1)]
    [InlineData(1, 5)]
    public void RejectsCounts(int numSignals, int order) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => Spectral.EspritFrequencies([1.0, 0.5, -0.25, 2.0], 1.0, numSignals, order));
}
