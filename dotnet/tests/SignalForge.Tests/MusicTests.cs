using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>MUSIC pseudospectrum (ADR 0664).</summary>
public class MusicTests
{
    private static Complex[] TwoCloseTones(int n)
    {
        var rng = new Random(7);
        return [.. Enumerable.Range(0, n).Select(k =>
            Complex.Exp(new Complex(0, 2 * Math.PI * 0.2 * k)) + 0.8 * Complex.Exp(new Complex(0, 2 * Math.PI * 0.23 * k + 1.0))
            + 0.01 * new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void ResolvesTonesCloserThanABin(bool forwardBackward)
    {
        Complex[] x = TwoCloseTones(32);
        double[] f = [.. Enumerable.Range(0, 2301).Select(i => 0.1 + i * 0.0001)];
        double[] p = Spectral.MusicPseudospectrum(x, 1.0, f, 2, 12, forwardBackward);
        int lowPeak = 0, highPeak = 0;
        for (int i = 0; i < f.Length; i++)
        {
            if (f[i] < 0.215 && p[i] > p[lowPeak])
                lowPeak = i;
            if (f[i] >= 0.215 && (f[highPeak] < 0.215 || p[i] > p[highPeak]))
                highPeak = i;
        }
        Assert.True(Math.Abs(f[lowPeak] - 0.2) < 0.003, $"{f[lowPeak]}");
        Assert.True(Math.Abs(f[highPeak] - 0.23) < 0.003, $"{f[highPeak]}");
    }

    [Fact]
    public void AtLeastOneOverOrder()
    {
        double[] p = Spectral.MusicPseudospectrum(TwoCloseTones(40), 1.0, [.. Enumerable.Range(0, 501).Select(i => -0.5 + i * 0.002)], 3, 9);
        Assert.All(p, v => Assert.True(v >= 1.0 / 9 * (1 - 1e-12), $"{v}"));
    }

    [Fact]
    public void RealSamplesEqualComplexWithZeroImaginaryPart()
    {
        var rng = new Random(2);
        double[] x = [.. Enumerable.Range(0, 30).Select(k => Math.Cos(2 * Math.PI * 0.17 * k) + 0.05 * (rng.NextDouble() - 0.5))];
        double[] f = [-0.17, 0.0, 0.1, 0.17, 0.4];
        Assert.Equal(Spectral.MusicPseudospectrum(x, 1.0, f, 2, 7), Spectral.MusicPseudospectrum([.. x.Select(v => new Complex(v, 0))], 1.0, f, 2, 7));
    }

    [Theory]
    [InlineData(0, 3)]
    [InlineData(3, 3)]
    [InlineData(1, 1)]
    [InlineData(1, 5)]
    public void RejectsCounts(int numSignals, int order) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => Spectral.MusicPseudospectrum([1.0, 0.5, -0.25, 2.0], 1.0, [0.1], numSignals, order));
}
