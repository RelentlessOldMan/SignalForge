using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Autocorrelation (conventions: Pulse shaping, Autocorrelation; ADR 0148).</summary>
public class AutocorrelationTests
{
    private static Complex[] Samples()
    {
        var rng = new Random(148);
        return [.. Enumerable.Range(0, 40).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
    }

    [Fact]
    public void MatchesADirectSum()
    {
        Complex[] x = Samples();
        Complex[] r = Dsp.Autocorrelation(x, scaling: CorrelationScaling.None);
        for (int k = 0; k < x.Length; k++)
        {
            Complex sum = 0;
            for (int i = 0; i + k < x.Length; i++)
                sum += x[i + k] * Complex.Conjugate(x[i]);
            Assert.True(Complex.Abs(sum - r[k]) < 1e-12);
        }
    }

    [Fact]
    public void ZeroLagIsTheEnergy()
    {
        Complex[] x = Samples();
        double energy = x.Sum(v => v.Real * v.Real + v.Imaginary * v.Imaginary);
        Assert.Equal(energy, Dsp.Autocorrelation(x, 0, CorrelationScaling.None)[0].Real, 1e-12);
    }

    [Fact]
    public void PeriodicSignalPeaksAtItsPeriod()
    {
        var rng = new Random(148);
        double[] cycle = [.. Enumerable.Range(0, 7).Select(_ => rng.NextDouble() - 0.5)];
        double[] x = [.. Enumerable.Range(0, 140).Select(n => cycle[n % 7])];
        double[] r = Dsp.Autocorrelation(x, 10, CorrelationScaling.Unbiased);
        int best = 1;
        for (int k = 2; k < r.Length; k++)
        {
            if (r[k] > r[best])
                best = k;
        }
        Assert.Equal(7, best);
    }

    [Fact]
    public void SamplesNearTheLargestDoubleGiveFiniteLags()
    {
        // ADR 0827: the products' sum passed the doubles before the 1/N
        double b = Math.ScaleB(1, 511);
        Assert.Equal([1.125 * Math.ScaleB(1, 1023), 1.125 * Math.ScaleB(1, 1022)], Dsp.Autocorrelation([1.5 * b, 1.5 * b]));
        Assert.Equal([new Complex(Math.ScaleB(1, 1023), 0), new Complex(0, -Math.ScaleB(1, 1022))], Dsp.Autocorrelation([new Complex(b, b), new Complex(b, -b)]));
    }

    [Fact]
    public void ProductsBelowTheDoublesKeepTheirDigits()
    {
        // ADR 0827: each product lost the digits below 2^-1074, though their sum is larger
        double v = Math.ScaleB(1 + Math.ScaleB(1, -20), -520);
        double[] got = Dsp.Autocorrelation([.. Enumerable.Repeat(v, 64)], 0, CorrelationScaling.None);
        Assert.Equal(Math.ScaleB(1 + Math.ScaleB(1, -19) + Math.ScaleB(1, -40), -1034), got[0]);
    }

    [Fact]
    public void BadSamplesAreNamedBeforeABadMaxLag()
    {
        // ADR 0834: Python checks the samples before maxLag
        var e = Assert.ThrowsAny<ArgumentException>(() => Dsp.Autocorrelation([1, double.NaN], 5));
        Assert.Equal("samples", e.ParamName);
        e = Assert.ThrowsAny<ArgumentException>(() => Dsp.Autocorrelation([System.Numerics.Complex.One, new System.Numerics.Complex(double.NaN, 0)], 5));
        Assert.Equal("samples", e.ParamName);
    }
}
