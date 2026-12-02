using Xunit;

namespace SignalForge.Tests;

/// <summary>Fisher information (ADR 0351).</summary>
public class FisherInformationTests
{
    [Fact]
    public void AFlatSpectrumIsZero() =>
        Assert.Equal(0.0, Measurements.FisherInformation([1.0, 0.0, -1.0, 0.0, 1.0], 2), 1e-15);

    [Fact]
    public void ARankOneEmbeddingIsOne()
    {
        double[] x = [3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0];
        Assert.Equal(1.0, Measurements.FisherInformation(x, 4), 1e-12);
    }

    [Fact]
    public void RejectsAllZero() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.FisherInformation([0.0, 0.0, 0.0, 0.0], 2));

    [Theory]
    [InlineData(1020)]
    [InlineData(-1000)]
    [InlineData(-1060)]
    public void ScaledSamplesGiveTheSameValue(int shift)
    {
        // the singular values scale with the samples and the shares do not: near 2^1023 the SVD
        // overflowed, and near 2^-1000 its squares underflowed; past 2^±200 the samples are now
        // taken at a power-of-2 scale (ADR 0695)
        double[] x = [0.25, -1.5, 3.0, 2.75, -0.5, 0.125, 1.0, -2.25, 0.375, 2.5, -1.25, 0.75];
        Assert.Equal(Measurements.FisherInformation(x, 3), Measurements.FisherInformation([.. x.Select(v => Math.ScaleB(v, shift))], 3));
    }
}
