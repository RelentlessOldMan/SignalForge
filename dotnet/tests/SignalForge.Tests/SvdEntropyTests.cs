using Xunit;

namespace SignalForge.Tests;

/// <summary>SVD entropy (ADR 0342).</summary>
public class SvdEntropyTests
{
    [Fact]
    public void OrthogonalRowsGiveOne() =>
        Assert.Equal(1.0, Measurements.SvdEntropy([1.0, 0.0, -1.0, 0.0, 1.0], 2), 1e-15);

    [Fact]
    public void AConstantHasRankOne() =>
        Assert.Equal(0.0, Measurements.SvdEntropy([2.0, 2.0, 2.0, 2.0, 2.0, 2.0], 3), 1e-12);

    [Fact]
    public void ARampByHand()
    {
        // A^T A = [[14, 20], [20, 29]]: λ = (43 ± √1825)/2.
        double big = Math.Sqrt((43 + Math.Sqrt(1825)) / 2), small = Math.Sqrt((43 - Math.Sqrt(1825)) / 2);
        double p = big / (big + small), q = small / (big + small);
        double expected = -(p * Math.Log(p) + q * Math.Log(q)) / Math.Log(2);
        Assert.Equal(expected, Measurements.SvdEntropy([1.0, 2.0, 3.0, 4.0], 2), 1e-12);
    }

    [Fact]
    public void RejectsTooShort() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.SvdEntropy([1.0, 2.0, 3.0, 4.0], 3));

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
        Assert.Equal(Measurements.SvdEntropy(x, 3), Measurements.SvdEntropy([.. x.Select(v => Math.ScaleB(v, shift))], 3));
    }
}
