using Xunit;

namespace SignalForge.Tests;

/// <summary>expm1 of arguments from 703 to 709.78, where <c>exp(x) − 1</c> is finite but
/// <c>(exp(x) − 1)·x</c> is not, through the public callers.</summary>
public class ExpM1RangeTests
{
    [Fact]
    public void CaCfarWithOneTrainingCellAndPfaNearTheTop()
    {
        // one cell at the ends: 1/pfa - 1 = 1e306; two in the middle: 2 (1e153 - 1)
        CfarDetection r = Dsp.CaCfar([1.0, 1.0, 1.0], 0, 1, 1e-306);
        Assert.Equal(1e306, r.Thresholds[0], 1e306 * 1e-12);
        Assert.Equal(2e153, r.Thresholds[1], 2e153 * 1e-12);
        Assert.Equal(1e306, r.Thresholds[2], 1e306 * 1e-12);
    }

    [Fact]
    public void MuLawExpandWithMuNearTheTop()
    {
        // ((1 + mu)^|y| - 1)/mu: 1 at y = 1, and (sqrt(1 + mu) - 1)/mu = 1e-153 at y = 1/2
        double[] x = Dsp.MuLawExpand([1.0, 0.5, -1.0], 1e306);
        Assert.Equal(1.0, x[0], 1e-12);
        Assert.Equal(1e-153, x[1], 1e-153 * 1e-12);
        Assert.Equal(-1.0, x[2], 1e-12);
    }

    [Fact]
    public void SharmaMittalWithADegreeNearTheTop()
    {
        // two equal shares: R = ln 2, so expm1((1 - r) ln 2)/(1 - r) = (2^1016 - 1)/1016 at r = -1015
        double want = Math.ScaleB(1.0, 1016) / 1016;
        Assert.Equal(want, Measurements.SharmaMittalDiversity([1.0, 1.0], 2.0, -1015.0), want * 1e-12);
    }

    [Fact]
    public void SharmaMittalPastTheRangeOfExp()
    {
        // (2^(1 - r) - 1)/(1 - r) at r = -1030: 2^1031/1031, finite though exp((1 - r) ln 2) is not
        double want = Math.ScaleB(1.0 / 1031, 1031);
        Assert.Equal(want, Measurements.SharmaMittalDiversity([1.0, 1.0], 2.0, -1030.0), want * 1e-12);
    }

    [Fact]
    public void SharmaMittalPastTheDoubles()
    {
        // 2^1101/1101 is past the doubles
        Assert.Equal(double.PositiveInfinity, Measurements.SharmaMittalDiversity([1.0, 1.0], 2.0, -1100.0));
    }
}
