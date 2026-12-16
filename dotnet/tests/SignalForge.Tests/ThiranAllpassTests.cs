using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Thiran allpass (ADR 0227).</summary>
public class ThiranAllpassTests
{
    private static Complex Response(double[] a, double w)
    {
        Complex num = Complex.Zero, den = Complex.Zero;
        for (int k = 0; k < a.Length; k++)
        {
            Complex e = Complex.FromPolarCoordinates(1, -w * k);
            num += a[a.Length - 1 - k] * e;
            den += a[k] * e;
        }
        return num / den;
    }

    [Fact]
    public void UnitMagnitudeAndDcGroupDelay()
    {
        double d = 2.4;
        double[] a = Dsp.ThiranAllpass(d, 3);
        for (double w = 0.05; w < 3.1; w += 0.25)
            Assert.Equal(1.0, Complex.Abs(Response(a, w)), 1e-12);
        double h = 1e-4;
        double delay = -(Response(a, 2 * h).Phase - Response(a, h).Phase) / h;
        Assert.Equal(d, delay, 1e-6);
    }
    [Theory]
    [InlineData(5e-324)]
    [InlineData(1e-310)]
    [InlineData(5e-309)]
    public void RejectsACoefficientPastTheDoubles(double delay)
    {
        // ADR 0875: (D - 1)/D overflowed and a_1 came back infinite
        Assert.Equal("delay", Assert.ThrowsAny<ArgumentException>(() => Dsp.ThiranAllpass(delay, 1)).ParamName);
    }
    [Theory]
    [InlineData(1e-17, 1)]
    [InlineData(2e-17, 1)]
    [InlineData(1e20, 1)]
    [InlineData(1e20, 3)]
    [InlineData(1e6, 8)]
    [InlineData(1e4, 20)]
    public void RejectsAPoleOnOrOutsideTheCircle(double delay, int order)
    {
        // ADR 0876: the rounded design was unstable
        Assert.Equal("delay", Assert.ThrowsAny<ArgumentException>(() => Dsp.ThiranAllpass(delay, order)).ParamName);
    }

    [Theory]
    [InlineData(1e-15, 1)]
    [InlineData(107.0, 8)]
    [InlineData(39.0, 20)]
    public void AcceptsPolesNearTheCircle(double delay, int order) =>
        Assert.All(Dsp.LpcToReflection(Dsp.ThiranAllpass(delay, order)), k => Assert.True(Math.Abs(k) < 1));
}
