using Xunit;

namespace SignalForge.Tests;

/// <summary>Hadamard deviation (ADR 0329).</summary>
public class HadamardDeviationTests
{
    [Fact]
    public void AlternatingSamplesByHand()
    {
        AllanDeviation h = Measurements.HadamardDeviation([1.0, -1.0, 1.0, -1.0, 1.0, -1.0], 0.5, [1, 2]);
        Assert.Equal([0.5, 1.0], h.Taus);
        Assert.Equal(Math.Sqrt(16.0 / 6), h.Deviations[0], 1e-15);
        Assert.Equal(0.0, h.Deviations[1]);
    }

    [Fact]
    public void DriftCancels()
    {
        double[] y = new double[90];
        for (int i = 0; i < y.Length; i++)
            y[i] = 0.25 + (i / 1024.0);
        Assert.All(Measurements.HadamardDeviation(y, 1, [1, 7, 30]).Deviations, d => Assert.Equal(0.0, d, 1e-15));
    }

    [Fact]
    public void RejectsTooLargeAFactor() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.HadamardDeviation([0.0, 1.0, 2.0, 3.0, 4.0], 1, [2]));

    [Theory]
    [InlineData(1020)]
    [InlineData(-1000)]
    [InlineData(-1060)]
    public void ScaledSamplesScaleTheDeviations(int shift)
    {
        // the deviations scale with the samples: near 2^1023 the squares overflowed to ∞, and near
        // 2^-1000 they underflowed to 0; past 2^±200 the samples are now taken at a power-of-2
        // scale and the deviations scaled back (ADR 0696)
        double[] y = [0.25, -1.5, 3.0, 2.75, -0.5, 0.125, 1.0, -2.25, 0.375, 2.5, -1.25, 0.75, 0.0, 1.5, -0.75, 2.0];
        AllanDeviation plain = Measurements.HadamardDeviation(y, 0.5, [1, 2, 4]);
        AllanDeviation scaled = Measurements.HadamardDeviation([.. y.Select(v => Math.ScaleB(v, shift))], 0.5, [1, 2, 4]);
        Assert.Equal(plain.Taus, scaled.Taus);
        Assert.Equal([.. plain.Deviations.Select(v => Math.ScaleB(v, shift))], scaled.Deviations);
    }
}
