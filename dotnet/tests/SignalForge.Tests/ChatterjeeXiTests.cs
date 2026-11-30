using Xunit;

namespace SignalForge.Tests;

/// <summary>Chatterjee's xi (ADR 0376).</summary>
public class ChatterjeeXiTests
{
    [Fact]
    public void MonotoneFive() =>
        Assert.Equal(0.5, Measurements.ChatterjeeXi([1.0, 2.0, 3.0, 4.0, 5.0], [1.0, 2.0, 3.0, 4.0, 5.0]));

    [Fact]
    public void TiesInXKeepRecordOrder() =>
        Assert.Equal(-0.2, Measurements.ChatterjeeXi([1.0, 0.0, 1.0, 0.0], [0.0, 1.0, 3.0, 2.0]), 1e-15);

    [Theory]
    [InlineData(2_500_000, 0.99999880000048)]
    [InlineData(4_000_000, 0.9999992500001875)]
    public void SameOrderPastTwoToTheSixtyThree(int n, double expected)
    {
        // y in x's order without ties: sum |r_{i+1} - r_i| = n - 1 and sum l(n - l) = (n^3 - n)/6,
        // past 2^63 here; N(n - 1) and 2(n^3 - n)/6 each rounded to a double, then divided, give
        // these values, worked out in exact integers outside SignalForge (ADRs 0643 and 0644)
        double[] x = new double[n];
        for (int i = 0; i < n; i++)
            x[i] = i;
        Assert.Equal(expected, Measurements.ChatterjeeXi(x, x));
    }

    [Theory]
    [InlineData(300_007, -0.49999500013333)] // the exact ratio rounds to the double below
    [InlineData(2_800_000, -0.4999994642859056)]
    public void ZigzagPastTwoToTheSixtyThree(int n, double expected)
    {
        // y ranks 1, n, 2, n - 1, ... in x's order: sum |r_{i+1} - r_i| = n(n - 1)/2, so N times it
        // passes 2^63 at 2 800 000; each side rounded to a double once, then divided, gives these
        // values, worked out in exact integers outside SignalForge (ADR 0644)
        double[] x = new double[n], y = new double[n];
        for (int i = 0; i < n; i++)
        {
            x[i] = i;
            y[i] = i % 2 == 0 ? i / 2 : n - 1 - (i / 2);
        }
        Assert.Equal(expected, Measurements.ChatterjeeXi(x, y));
    }

    [Fact]
    public void RejectsAConstantY() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.ChatterjeeXi([1.0, 2.0, 3.0], [1.0, 1.0, 1.0]));
}
