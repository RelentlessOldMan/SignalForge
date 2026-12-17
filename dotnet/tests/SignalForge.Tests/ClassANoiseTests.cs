using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Middleton Class A noise (conventions: Channel, Impulsive noise; ADR 0934).</summary>
public sealed class ClassANoiseTests
{
    // every variance is P·(m/A + G)/(1 + G), within 1e-12 of P while the weights hold
    [Fact]
    public void LargeGaussianRatioIsGaussian()
    {
        Complex[] z = [0, 0.3, Complex.ImaginaryOne, new(1, -1), 2.5];
        double[] got = Channel.ClassAPdf(z, 2, 1e-3, 1e12);
        for (int i = 0; i < z.Length; i++)
        {
            double want = Math.Exp(-z[i].Magnitude * z[i].Magnitude / 2) / (2 * Math.PI);
            Assert.True(Math.Abs(got[i] / want - 1) < 1e-9, $"{i}: {got[i]} against {want}");
        }
    }

    // A = 1e-9: the m = 0 term, variance P·G/(1 + G), holds all but 1e-9 of the weight
    [Fact]
    public void SmallIndexIsTheBackground()
    {
        Complex[] z = [0, 0.01, new(0, 0.05)];
        double s0 = 0.01 / 1.01;
        double[] got = Channel.ClassAPdf(z, 1, 1e-9, 0.01);
        for (int i = 0; i < z.Length; i++)
        {
            double want = Math.Exp(-z[i].Magnitude * z[i].Magnitude / s0) / (Math.PI * s0);
            Assert.True(Math.Abs(got[i] / want - 1) < 2e-9, $"{i}: {got[i]} against {want}");
        }
    }

    // P(|n|² > t) = Σ w_m·e^(−t/s_m); 2·10⁵ draws leave a standard error under 0.002
    [Fact]
    public void NoisePowerAndTail()
    {
        const double power = 1.5, a = 0.1, g = 0.01;
        Complex[] n = Channel.ClassANoise(new Complex[200_000], power, a, g, 3);
        double[] p2 = [.. n.Select(v => v.Magnitude * v.Magnitude)];
        Assert.True(Math.Abs(p2.Average() / power - 1) < 0.05, $"{p2.Average()}");
        var w = new List<double>();
        var s = new List<double>();
        double wm = Math.Exp(-a);
        for (int m = 0; ; m++)
        {
            if (m > 0)
                wm *= a / m;
            w.Add(wm);
            s.Add(power * ((m / a) + g) / (1 + g));
            if (m > a && wm < 1e-20)
                break;
        }
        foreach (double t in new[] { 0.01, 0.1, 1.0, 5.0, 20.0 })
        {
            double want = w.Select((wi, i) => wi * Math.Exp(-t / s[i])).Sum();
            double got = p2.Count(v => v > t) / (double)p2.Length;
            Assert.True(Math.Abs(got - want) < 0.005, $"{t}: {got} against {want}");
        }
    }

    [Fact]
    public void NoiseIsAdded()
    {
        Complex[] x = [.. Enumerable.Range(0, 50).Select(k => Complex.FromPolarCoordinates(1, 0.2 * k))];
        Complex[] y = Channel.ClassANoise(x, 1, 0.3, 0.1, 8);
        Complex[] n = Channel.ClassANoise(new Complex[50], 1, 0.3, 0.1, 8);
        for (int k = 0; k < x.Length; k++)
            Assert.True((y[k] - x[k] - n[k]).Magnitude < 1e-12, $"{k}");
    }

    [Fact]
    public void SeededRunsRepeat() =>
        Assert.Equal(Channel.ClassANoise(new Complex[40], 1, 0.5, 0.1, 6), Channel.ClassANoise(new Complex[40], 1, 0.5, 0.1, 6));

    [Fact]
    public void Rejects()
    {
        Complex[] x = [1, Complex.ImaginaryOne];
        double inf = double.PositiveInfinity;
        foreach ((double p, double a, double g) in new[] { (0.0, 0.1, 0.01), (inf, 0.1, 0.01), (1, 0, 0.01), (1, 100.5, 0.01), (1, double.NaN, 0.01), (1, 0.1, 0), (1, 0.1, inf) })
        {
            Assert.ThrowsAny<ArgumentException>(() => Channel.ClassAPdf(x, p, a, g));
            Assert.ThrowsAny<ArgumentException>(() => Channel.ClassANoise(x, p, a, g, 1));
        }
        Assert.ThrowsAny<ArgumentException>(() => Channel.ClassAPdf([1, double.NaN], 1, 0.1, 0.01));
        Assert.ThrowsAny<ArgumentException>(() => Channel.ClassAPdf([1, new Complex(1, double.NaN)], 1, 0.1, 0.01));
        Assert.ThrowsAny<ArgumentException>(() => Channel.ClassANoise(x, 1, 0.1, 0.01, -1));
    }
}
