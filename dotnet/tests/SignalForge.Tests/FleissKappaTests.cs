using Xunit;

namespace SignalForge.Tests;

/// <summary>Fleiss' kappa (ADR 0382).</summary>
public class FleissKappaTests
{
    [Fact]
    public void Split() =>
        Assert.Equal(-1.0, Measurements.FleissKappa([[1.0, 1.0], [1.0, 1.0]]), 1e-15);

    [Theory]
    [InlineData(600)]
    [InlineData(1022)]
    public void CountsWhoseSquaresPassTheDoubles(int k)
    {
        // [[x, x], [2x, 0]]: shares 3/4 and 1/4, so P_e = 5/8; P = (1/2 - 1/(2(2x - 1)) + 1)/2, so
        // kappa = 1/3 - O(1/x) (ADR 0702)
        double x = Math.ScaleB(1.0, k);
        Assert.Equal(1.0 / 3, Measurements.FleissKappa([[x, x], [2 * x, 0.0]]), 1e-15);
    }

    [Fact]
    public void RejectsRaggedRows() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.FleissKappa([[1.0, 2.0, 0.0], [1.0, 2.0]]));
}
