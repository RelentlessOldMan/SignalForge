using Xunit;

namespace SignalForge.Tests;

/// <summary>Katz and Petrosian fractal dimensions (ADRs 0334, 0335).</summary>
public class FractalDimensionTests
{
    [Fact]
    public void KatzOfALineIsOne()
    {
        double[] x = new double[30];
        for (int i = 0; i < x.Length; i++)
            x[i] = 2 - (0.5 * i);
        Assert.Equal(1.0, Measurements.KatzDimension(x), 1e-14);
    }

    [Fact]
    public void KatzRejectsAZeroDenominator() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.KatzDimension([0.0, 3.0, 0.0]));

    [Fact]
    public void PetrosianByHand()
    {
        // 0, 2, 1, 3: steps +, −, +: two changes.
        double expected = Math.Log10(4) / (Math.Log10(4) + Math.Log10(4 / 4.8));
        Assert.Equal(expected, Measurements.PetrosianDimension([0.0, 2.0, 1.0, 3.0]), 1e-15);
    }

    [Fact]
    public void PetrosianOfAMonotonicSeriesIsOne() =>
        Assert.Equal(1.0, Measurements.PetrosianDimension([0.0, 1.0, 1.0, 4.0]));

    [Theory]
    [InlineData(600, 0.0, 2.0, 1.0)]
    [InlineData(1023, 0.0, 1.5, 0.75)]
    public void KatzPastTheSquaresAndTheDoubles(int scale, double a, double b, double c)
    {
        // steps 2a and -a: L = 3a and d = 2a to far below the rounding, so
        // D = log10 2 / (log10 2 + log10(2/3)) = log10 2 / log10(4/3), though 3a may be past the
        // doubles (ADR 0687)
        double d = Measurements.KatzDimension([Math.ScaleB(a, scale), Math.ScaleB(b, scale), Math.ScaleB(c, scale)]);
        double expected = Math.Log10(2) / Math.Log10(4.0 / 3);
        Assert.True(Math.Abs(d - expected) <= 1e-14 * expected, $"{d} vs {expected}");
    }
}
