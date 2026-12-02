using Xunit;

namespace SignalForge.Tests;

/// <summary>Modified Allan deviation (ADR 0328).</summary>
public class ModifiedAllanDeviationTests
{
    [Fact]
    public void OneIsTheAllanDeviation()
    {
        double[] y = [0.3, -1.2, 2.0, 0.7, -0.4, 1.1, 0.0];
        Assert.Equal(Measurements.AllanDeviation(y, 1, [1]).Deviations[0],
            Measurements.ModifiedAllanDeviation(y, 1, [1]).Deviations[0], 1e-15);
    }

    [Fact]
    public void DriftGivesDTauOverRootTwo()
    {
        double[] y = new double[300];
        for (int i = 0; i < y.Length; i++)
            y[i] = 2e-8 * 0.5 * i;
        AllanDeviation a = Measurements.ModifiedAllanDeviation(y, 0.5, [3, 100]);
        for (int k = 0; k < 2; k++)
            Assert.Equal(2e-8 * a.Taus[k] / Math.Sqrt(2), a.Deviations[k], 1e-15);
    }

    [Fact]
    public void RejectsTooLargeAFactor() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.ModifiedAllanDeviation([0.0, 1.0, 2.0, 3.0], 1, [2]));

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
        AllanDeviation plain = Measurements.ModifiedAllanDeviation(y, 0.5, [1, 2, 4]);
        AllanDeviation scaled = Measurements.ModifiedAllanDeviation([.. y.Select(v => Math.ScaleB(v, shift))], 0.5, [1, 2, 4]);
        Assert.Equal(plain.Taus, scaled.Taus);
        Assert.Equal([.. plain.Deviations.Select(v => Math.ScaleB(v, shift))], scaled.Deviations);
    }
}
