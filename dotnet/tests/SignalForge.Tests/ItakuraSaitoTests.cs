using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Itakura-Saito distance between AR models (ADR 0217).</summary>
public class ItakuraSaitoTests
{
    [Fact]
    public void MatchesTheSampledSpectra()
    {
        double[] reference = Dsp.ReflectionToLpc([0.6, -0.4, 0.3]);
        double[] test = Dsp.ReflectionToLpc([-0.5, 0.2]);
        const int n = 8192;
        double total = 0;
        for (int i = 0; i < n; i++)
        {
            double w = 2 * Math.PI * i / n;
            double ratio = (1.3 / Response(reference, w)) / (0.7 / Response(test, w));
            total += ratio - Math.Log(ratio) - 1;
        }
        Assert.Equal(total / n, Dsp.ItakuraSaito(reference, 1.3, test, 0.7), 1e-10);
    }

    private static double Response(double[] a, double w)
    {
        Complex h = Complex.Zero;
        for (int j = 0; j < a.Length; j++)
            h += a[j] * Complex.Exp(new Complex(0, -w * j));
        return (h.Real * h.Real) + (h.Imaginary * h.Imaginary);
    }

    [Fact]
    public void ErrorsNameTheModel()
    {
        // ADR 0855: LpcToReflection and LpcToAutocorrelation named coefficients and power
        Assert.Equal("test", Assert.ThrowsAny<ArgumentException>(() => Dsp.ItakuraSaito([1.0, 0.5], 1, [1.0, 2.0], 1)).ParamName);
        Assert.Equal("reference", Assert.ThrowsAny<ArgumentException>(() => Dsp.ItakuraSaito([1.0, 2.0], 1, [1.0, 0.5], 1)).ParamName);
        Assert.Equal("referenceError", Assert.ThrowsAny<ArgumentException>(() => Dsp.ItakuraSaito([1.0, 0.9], 1e308, [1.0, 0.5], 1)).ParamName);
    }
    [Fact]
    public void ErrorRatioPastTheDoubles()
    {
        // ADR 0892: the ratio of the error powers underflowed to 0 (an infinite distance) or
        // overflowed to infinity (infinity minus infinity, NaN)
        Assert.Equal((1100 * Math.Log(2)) - 1, Dsp.ItakuraSaito([1.0, -0.5], Math.ScaleB(1.0, -1000), [1.0], Math.ScaleB(1.0, 100)), 12);
        Assert.Equal((1075 * Math.Log(2)) - 1, Dsp.ItakuraSaito([1.0], double.Epsilon, [1.0], 2.0), 12);
        Assert.Equal(double.PositiveInfinity, Dsp.ItakuraSaito([1.0], 1e308, [1.0], double.Epsilon));
    }
}
