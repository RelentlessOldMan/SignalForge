using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>256-QAM map and demap (conventions: Bits and symbols, Soft demapping; ADR 0776).</summary>
public class Qam256Tests
{
    private static readonly byte[] All =
        [.. Enumerable.Range(0, 256).SelectMany(m => Enumerable.Range(0, 8).Select(i => (byte)((m >> (7 - i)) & 1)))];

    private static double Normal(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());

    [Fact]
    public void UnitEnergyLevelsAndRoundTrip()
    {
        Complex[] z = Modulation.Qam256Map(All);
        Assert.Equal(256, z.Length);
        Assert.Equal(1.0, z.Average(v => v.Real * v.Real + v.Imaginary * v.Imaginary), 1e-15);
        int[] levels = [.. z.Select(v => (int)Math.Round(v.Real * Math.Sqrt(170))).Distinct().Order()];
        Assert.Equal(Enumerable.Range(0, 16).Select(k => 2 * k - 15), levels);
        Assert.Equal(All, Modulation.Qam256DemapHard(z));
    }

    [Fact]
    public void GrayNeighboursDifferInOneBit()
    {
        Complex[] z = Modulation.Qam256Map(All);
        double d = 2 / Math.Sqrt(170);
        int pairs = 0;
        for (int a = 0; a < 256; a++)
        {
            for (int b = 0; b < 256; b++)
            {
                if (Math.Abs((z[a] - z[b]).Magnitude - d) < 1e-12)
                {
                    pairs++;
                    Assert.Equal(1, Enumerable.Range(0, 8).Count(i => All[8 * a + i] != All[8 * b + i]));
                }
            }
        }
        Assert.Equal(2 * 2 * 16 * 15, pairs);
    }

    [Fact]
    public void HardDecisionIsTheNearestPoint()
    {
        var rng = new Random(8);
        Complex[] points = Modulation.Qam256Map(All);
        Complex[] y = [.. Enumerable.Range(0, 2000).Select(_ => 0.8 * new Complex(Normal(rng), Normal(rng)))];
        byte[] got = Modulation.Qam256DemapHard(y);
        int clear = 0;
        for (int n = 0; n < y.Length; n++)
        {
            double[] d = [.. points.Select(p => (y[n] - p).Magnitude)];
            double[] sorted = [.. d.Order()];
            if (sorted[1] - sorted[0] <= 1e-9)
                continue;
            clear++;
            int m = Array.IndexOf(d, sorted[0]);
            for (int i = 0; i < 8; i++)
                Assert.Equal(All[8 * m + i], got[8 * n + i]);
        }
        Assert.True(clear > 1990, $"{clear}");
    }

    [Fact]
    public void LlrSignIsTheHardDecisionAndScales()
    {
        var rng = new Random(4);
        Complex[] y = [.. Enumerable.Range(0, 500).Select(_ => 1.3 * new Complex(Normal(rng), Normal(rng)))];
        double[] llr = Modulation.Qam256DemapLlr(y, 0.1), half = Modulation.Qam256DemapLlr(y, 0.2);
        byte[] hard = Modulation.Qam256DemapHard(y);
        Assert.Equal(4000, llr.Length);
        for (int i = 0; i < llr.Length; i++)
        {
            if (Math.Abs(llr[i]) > 1e-9)
                Assert.Equal(llr[i] < 0 ? 1 : 0, hard[i]);
            Assert.Equal(llr[i] / 2, half[i], 1e-14);
        }
    }

    [Fact]
    public void ThresholdTiesAndSignedZeros()
    {
        double T(int k) => k / Math.Sqrt(170.0);
        byte[] got = Modulation.Qam256DemapHard([new(0.0, -0.0), new(T(8), -T(14)), new(-double.Epsilon, T(4))]);
        Assert.Equal(new byte[] { 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 1 }, got);
        Assert.Empty(Modulation.Qam256DemapHard([]));
    }

    [Fact]
    public void BerAndSerMatchMonteCarlo()
    {
        var rng = new Random(16);
        const double eb = 16;
        const int n = 100_000;
        byte[] bits = [.. Enumerable.Range(0, 8 * n).Select(_ => (byte)rng.Next(2))];
        Complex[] z = Modulation.Qam256Map(bits);
        double sigma = Math.Sqrt(Math.Pow(10, -(eb + 10 * Math.Log10(8)) / 10) / 2);
        Complex[] y = [.. z.Select(v => v + new Complex(sigma * Normal(rng), sigma * Normal(rng)))];
        byte[] got = Modulation.Qam256DemapHard(y);
        double ber = Enumerable.Range(0, 8 * n).Count(i => got[i] != bits[i]) / (8.0 * n);
        double ser = Enumerable.Range(0, n).Count(s => Enumerable.Range(0, 8).Any(i => got[8 * s + i] != bits[8 * s + i])) / (double)n;
        Assert.Equal(1.0, ber / Metrics.Qam256BerTheory(eb), 0.05);
        Assert.Equal(1.0, ser / Metrics.Qam256SerTheory(eb), 0.05);
    }

    [Fact]
    public void TheoryLimitsAndOrder()
    {
        Assert.Equal(0.5, Metrics.Qam256BerTheory(double.NegativeInfinity), 1e-15);
        Assert.Equal(255.0 / 256, Metrics.Qam256SerTheory(double.NegativeInfinity));
        Assert.Equal(0.0, Metrics.Qam256BerTheory(double.PositiveInfinity));
        Assert.Equal(0.0, Metrics.Qam256SerTheory(double.PositiveInfinity));
        foreach (double eb in new[] { 0.0, 8, 16, 24 })
            Assert.True(Metrics.Qam256BerTheory(eb) > Metrics.Qam64BerTheory(eb));
        double[] curve = [.. Enumerable.Range(0, 16).Select(k => Metrics.Qam256BerTheory(2 * k))];
        for (int k = 1; k < curve.Length; k++)
            Assert.True(curve[k] < curve[k - 1]);
        // high Eb/N0: only the nearest-neighbour terms count, (15/64) erfc(r) and Ps = (15/8) erfc(r)
        Assert.Equal(1.0, 8 * Metrics.Qam256BerTheory(26) / Metrics.Qam256SerTheory(26), 1e-6);
        Assert.ThrowsAny<ArgumentException>(() => Metrics.Qam256BerTheory(double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Metrics.Qam256SerTheory(double.NaN));
    }

    [Fact]
    public void BadArgumentsThrow()
    {
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Qam256Map([0, 1, 1]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Qam256Map([0, 1, 1, 0, 1, 0, 1, 2]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Qam256Map([2, 1, 1, 0, 1, 0, 1, 0]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Qam256DemapHard([new(1, 0), new(double.NaN, 0)]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Qam256DemapHard([new(0, double.NaN)]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Qam256DemapLlr([Complex.ImaginaryOne], 0.0));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Qam256DemapLlr([new(double.PositiveInfinity, 0)], 1.0));
    }
}
