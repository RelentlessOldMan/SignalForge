using Xunit;

namespace SignalForge.Tests;

/// <summary>Bass and treble ratio (conventions: Bass and treble ratio; ADR 0180).</summary>
public class BassTrebleRatioTests
{
    private static readonly double[] Times = [2.1, 1.9, 1.7, 1.6, 1.4, 1.1];

    [Fact]
    public void TheRatiosIgnoreACommonScale()
    {
        double[] scaled = [.. Times.Select(t => 3 * t)];
        Assert.Equal(Measurements.BassRatio(Times), Measurements.BassRatio(scaled), 1e-15);
        Assert.Equal(Measurements.TrebleRatio(Times), Measurements.TrebleRatio(scaled), 1e-15);
    }

    [Fact]
    public void SumsPastTheDoubles()
    {
        // ADR 0840: T125 + T250 or T500 + T1000 past the doubles gave NaN, infinity or 0
        Assert.Equal(1.0, Measurements.BassRatio([1e308, 1e308, 1e308, 1e308, 1e308, 1e308]));
        Assert.Equal(1.0, Measurements.TrebleRatio([1e308, 1e308, 1e308, 1e308, 1e308, 1e308]));
        Assert.Equal(1e308, Measurements.BassRatio([1e308, 1e308, 1.0, 1.0, 1.0, 1.0]));
        Assert.Equal(1 / 1e308, Measurements.TrebleRatio([1.0, 1.0, 1e308, 1e308, 1.0, 1.0]));
    }
}
