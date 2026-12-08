using Xunit;

namespace SignalForge.Tests;

/// <summary>The LOWESS span from a fraction of the samples (ADR 0748).</summary>
public class LowessSpanTests
{
    [Theory]
    [InlineData(0.3, 10, 3)] // the double 0.3 is below 0.3: 2.99999999999999988898 + 2^-23 floors to 3
    [InlineData(0.7, 10, 7)] // 6.99999999999999955591
    [InlineData(2.0 / 3, 9, 6)] // 5.99999999999999966693
    [InlineData(0.25, 10, 2)] // exactly 2.5: floor 2
    [InlineData(0.5, 7, 3)]
    [InlineData(1.0, 10, 10)]
    [InlineData(0.01, 10, 2)] // 0.1 floors to 0, raised to 2
    [InlineData(5e-324, 2, 2)]
    [InlineData(1e-30, int.MaxValue, 2)]
    [InlineData(1.0, 2, 2)]
    [InlineData(1.0, int.MaxValue, int.MaxValue)]
    [InlineData(0.999, 1000, 999)] // 998.99999999999999911
    [InlineData(0.1, int.MaxValue, 214748364)] // 214748364.7: floor
    public void HandCases(double fraction, int length, int want) =>
        Assert.Equal(want, Dsp.LowessSpan(fraction, length));

    [Fact]
    public void TheAllowanceIsTwoToTheMinus23()
    {
        const int n = 1 << 20;
        Assert.Equal(3 * n / 4 - 1, Dsp.LowessSpan((3.0 * n - 1) / (4.0 * n), n)); // 3n/4 - 1/4
        Assert.Equal(3 * n / 4, Dsp.LowessSpan(0.75 - Math.Pow(2, -45), n)); // 3n/4 - 2^-25
        Assert.Equal(3 * n / 4 - 1, Dsp.LowessSpan(0.75 - Math.Pow(2, -42), n)); // 3n/4 - 2^-22
        Assert.Equal(3 * n / 4, Dsp.LowessSpan(0.75 - Math.Pow(2, -43), n)); // 3n/4 - 2^-23 exactly
    }

    [Fact]
    public void ASubnormalFractionTimesTheLargestLengthIsBelowOne() =>
        Assert.Equal(2, Dsp.LowessSpan(Math.Pow(2, -1000), int.MaxValue));

    [Fact]
    public void TinyAndPowerOfTwoFractionsOfTheLargestLength()
    {
        // 2^-60 times 2^31 - 1 is below 1: the shifted sum must still floor to 0, then 2
        Assert.Equal(2, Dsp.LowessSpan(Math.Pow(2, -60), int.MaxValue));
        // 2^-8 of 2^31 - 1 is 8388607.996...: floor
        Assert.Equal(8388607, Dsp.LowessSpan(Math.Pow(2, -8), int.MaxValue));
    }

    [Fact]
    public void FeedsLowess()
    {
        double[] x = new double[20];
        for (int i = 0; i < x.Length; i++)
            x[i] = Math.Sin(i / 3.0);
        Assert.Equal(Dsp.Lowess(x, 6), Dsp.Lowess(x, Dsp.LowessSpan(0.3, 20)));
    }

    [Theory]
    [InlineData(0.0)]
    [InlineData(-0.1)]
    [InlineData(1.0000000000000002)]
    [InlineData(2.0)]
    [InlineData(double.NaN)]
    [InlineData(double.PositiveInfinity)]
    public void RejectsABadFraction(double fraction)
    {
        var e = Assert.Throws<ArgumentException>(() => Dsp.LowessSpan(fraction, 10));
        Assert.Equal("fraction", e.ParamName);
    }

    [Theory]
    [InlineData(1)]
    [InlineData(0)]
    [InlineData(-3)]
    public void RejectsABadLength(int length)
    {
        var e = Assert.Throws<ArgumentException>(() => Dsp.LowessSpan(0.5, length));
        Assert.Equal("length", e.ParamName);
    }
}
