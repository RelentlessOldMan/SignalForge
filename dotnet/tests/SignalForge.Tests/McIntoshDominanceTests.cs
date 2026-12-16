using Xunit;

namespace SignalForge.Tests;

/// <summary>The McIntosh dominance (ADR 0539).</summary>
public class McIntoshDominanceTests
{
    [Fact]
    public void Two() =>
        Assert.Equal((4.0 - Math.Sqrt(10.0)) / 2.0, Measurements.McIntoshDominance([3.0, 1.0]), 14);

    [Fact]
    public void Ones() =>
        Assert.Equal(1.0, Measurements.McIntoshDominance([1.0, 1.0, 1.0, 1.0]), 14);

    [Fact]
    public void RejectsTotalOfOne() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.McIntoshDominance([0.5, 0.5]));
    [Theory]
    [InlineData(1e200)]
    [InlineData(1e150)]
    [InlineData(1e300)]
    public void ScalePastTheSquares(double scale)
    {
        // ADR 0879: the squares overflowed to infinity
        double want = (5 - Math.Sqrt(11)) / (5 - Math.Sqrt(5 / scale));
        Assert.Equal(want, Measurements.McIntoshDominance([scale, scale, 3 * scale]), 14);
    }

    [Fact]
    public void ATotalPastTheDoubles() =>
        Assert.Equal(0.75, Measurements.McIntoshDominance(Enumerable.Repeat(double.MaxValue, 16).ToArray()), 14);
}
