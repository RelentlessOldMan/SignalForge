using Xunit;

namespace SignalForge.Tests;

/// <summary>Time deviation (ADR 0331).</summary>
public class TimeDeviationTests
{
    [Fact]
    public void AlternatingSamplesByHand()
    {
        AllanDeviation t = Measurements.TimeDeviation([1.0, -1.0, 1.0, -1.0, 1.0, -1.0], 2, [1]);
        Assert.Equal(2.0 * Math.Sqrt(2.0 / 3), t.Deviations[0], 1e-15);
    }

    [Fact]
    public void RejectsTooLargeAFactor() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.TimeDeviation([0.0, 1.0, 2.0, 3.0], 1, [2]));

    [Theory]
    [InlineData(1020)]
    [InlineData(-1000)]
    public void ScaledSamplesScaleTheDeviations(int shift)
    {
        // the deviations scale with the samples: near 2^1023 the squares overflowed to ∞, and near
        // 2^-1000 they underflowed to 0; past 2^±200 the samples are now taken at a power-of-2
        // scale and the deviations scaled back (ADR 0696)
        double[] y = [0.25, -1.5, 3.0, 2.75, -0.5, 0.125, 1.0, -2.25, 0.375, 2.5, -1.25, 0.75, 0.0, 1.5, -0.75, 2.0];
        AllanDeviation plain = Measurements.TimeDeviation(y, 0.5, [1, 2, 4]);
        AllanDeviation scaled = Measurements.TimeDeviation([.. y.Select(v => Math.ScaleB(v, shift))], 0.5, [1, 2, 4]);
        Assert.Equal(plain.Taus, scaled.Taus);
        Assert.Equal([.. plain.Deviations.Select(v => Math.ScaleB(v, shift))], scaled.Deviations);
    }
}
