using Xunit;

namespace SignalForge.Tests;

/// <summary>Tsallis and Patil–Taillie diversity with a share near 2^−1074 (ADR 0701).</summary>
public class DiversitySubnormalShareTests
{
    private static readonly double Tiny = Math.ScaleB(1.0, -1074);

    [Theory]
    [InlineData(0.0)]
    [InlineData(0.03)]
    [InlineData(0.05)]
    public void TsallisDiversityWithASubnormalShare(double order)
    {
        // -(Σ p expm1((q - 1) ln p))/(q - 1) = Σ (p^q - p)/(1 - q); the share 1 adds 0
        double want = order == 0 ? 1.0 : Math.Pow(2, -1074 * order) / (1 - order);
        Assert.Equal(want, Measurements.TsallisDiversity([Tiny, 1.0], order), want * 1e-12);
    }

    [Fact]
    public void TsallisDiversityCountsEverySubnormalShare()
    {
        // q = 0: K - 1, each tiny share giving 1 - p = 1
        Assert.Equal(3.0, Measurements.TsallisDiversity([Tiny, 1.0, Tiny, Tiny], 0.0), 1e-15);
    }

    [Theory]
    [InlineData(-1.0)]
    [InlineData(-0.97)]
    [InlineData(-0.95)]
    public void PatilTaillieDiversityWithASubnormalShare(double beta)
    {
        double want = beta == -1 ? 1.0 : Math.Pow(2, -1074 * (1 + beta)) / -beta;
        Assert.Equal(want, Measurements.PatilTaillieDiversity([Tiny, 1.0], beta), want * 1e-12);
    }

    [Fact]
    public void TsallisEvennessWithASubnormalShare()
    {
        // q = 0: the diversity K - 1 = 1 over its maximum K - 1 = 1
        Assert.Equal(1.0, Measurements.TsallisEvenness([Tiny, 1.0], 0.0), 1e-15);
    }
}
