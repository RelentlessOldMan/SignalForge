using Xunit;

namespace SignalForge.Tests;

/// <summary>The Hill number (ADR 0563).</summary>
public class HillNumberTests
{
    [Fact]
    public void InverseSimpson() =>
        Assert.Equal(8.0 / 3.0, Measurements.HillNumber([1.0, 1.0, 2.0], 2.0), 13);

    [Fact]
    public void Shannon() =>
        Assert.Equal(Math.Pow(2.0, 1.5), Measurements.HillNumber([1.0, 1.0, 2.0], 1.0), 13);

    [Fact]
    public void ContinuousAtOne() =>
        Assert.Equal(
            Measurements.HillNumber([2.0, 0.5, 3.25, 1.0], 1.0),
            Measurements.HillNumber([2.0, 0.5, 3.25, 1.0], 1.0 + 1e-9),
            7);

    [Fact]
    public void RejectsNegativeOrder() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.HillNumber([1.0], -1.0));
    private static readonly double[] OneToSixteen = [.. Enumerable.Range(1, 16).Select(i => (double)i)];

    [Theory]
    [InlineData(1e308)]
    [InlineData(double.MaxValue)]
    public void AHugeOrderIsOneOverTheLargestShare(double q)
    {
        // ADR 0877: q ln(max p) overflowed and the result came back infinite
        Assert.Equal(16.0, Measurements.HillNumber([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0], q), 1e-13);
        Assert.Equal(8.5, Measurements.HillNumber(OneToSixteen, q), 1e-14);
        Assert.Equal(Math.Log(8.5), Measurements.RenyiDiversity(OneToSixteen, q), 1e-14);
    }
}
