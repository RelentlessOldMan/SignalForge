using Xunit;

namespace SignalForge.Tests;

/// <summary>Short Leq series and sound exposure (conventions: Short Leq series and sound
/// exposure; ADR 0170).</summary>
public class BlockLeqTests
{
    [Fact]
    public void BlockMeansAverageToTheExposureRate()
    {
        var rng = new Random(5);
        var x = new double[48000];
        for (int n = 0; n < x.Length; n++)
            x[n] = rng.NextDouble() - 0.5;
        double[] blocks = Measurements.BlockLeq(x, 48000, 0.1);
        Assert.Equal(10, blocks.Length);
        Assert.Equal(Measurements.SoundExposure(x, 48000), blocks.Average(), 1e-12);
    }

    [Fact]
    public void SquaresPastTheDoubles()
    {
        // ADR 0844: the squares overflowed to infinity or underflowed to 0 before the mean or the division
        double[] got = Measurements.BlockLeq([1e154, 1e154, 1e154, 1e-154], 1, 2);
        Assert.Equal(1, got[0] / 1e308, 14);
        Assert.Equal(1, got[1] / 5e307, 14);
        Assert.Equal(1, Measurements.SoundExposure([1e155], 1e10) / 1e300, 14);
        Assert.Equal(1, Measurements.SoundExposure([new System.Numerics.Complex(0, 1e154), new System.Numerics.Complex(1e154, 0)], 2) / 1e308, 14);
        Assert.Equal(1, Measurements.SoundExposure([3e-170, 4e-170], 1e-300) / 2.5e-39, 14);
        Assert.Equal(double.PositiveInfinity, Measurements.BlockLeq([1e155, 0.0], 1, 1)[0]);
        Assert.Equal(1, Measurements.SoundExposure([new System.Numerics.Complex(0, 1e155)], 1e10) / 1e300, 14);
        Assert.Equal(double.PositiveInfinity, Measurements.BlockLeq([new System.Numerics.Complex(0, 1e155)], 1, 1)[0]);
    }
}
