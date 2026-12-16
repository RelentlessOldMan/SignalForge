using Xunit;

namespace SignalForge.Tests;

/// <summary>The McIntosh evenness (ADR 0540).</summary>
public class McIntoshEvennessTests
{
    [Fact]
    public void OneZero() =>
        Assert.Equal((6.0 - (2.0 * Math.Sqrt(3.0))) / 3.0,
            Measurements.McIntoshEvenness([0.0, 2.0, 2.0, 2.0]), 14);

    [Fact]
    public void Equal() =>
        Assert.Equal(1.0, Measurements.McIntoshEvenness([0.5, 0.5, 0.5]), 13);

    [Fact]
    public void RejectsOneValue() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.McIntoshEvenness([5.0]));
    [Theory]
    [InlineData(1e-300)]
    [InlineData(1e-200)]
    [InlineData(1e-160)]
    [InlineData(1e160)]
    [InlineData(1e300)]
    public void IsScaleFree(double scale)
    {
        // ADR 0879: the squares overflowed to infinity or underflowed to 0
        double want = (5 - Math.Sqrt(11)) / (5 - (5 / Math.Sqrt(3)));
        Assert.Equal(want, Measurements.McIntoshEvenness([scale, scale, 3 * scale]), 14);
    }

    [Fact]
    public void ATotalPastTheDoubles() =>
        Assert.Equal(1.0, Measurements.McIntoshEvenness(Enumerable.Repeat(double.MaxValue, 16).ToArray()), 14);
}
