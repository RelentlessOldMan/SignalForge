using Xunit;

namespace SignalForge.Tests;

/// <summary>The Hannah-Kay index (ADR 0527).</summary>
public class HannahKayIndexTests
{
    [Fact]
    public void RampAtTwo() =>
        Assert.Equal(10.0 / 3.0, Measurements.HannahKayIndex([4.0, 1.0, 3.0, 2.0], 2.0), 13);

    [Fact]
    public void EqualAtOne() =>
        Assert.Equal(4.0, Measurements.HannahKayIndex([2.0, 2.0, 2.0, 2.0], 1.0), 13);

    [Fact]
    public void RejectsAZeroAlpha() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.HannahKayIndex([1.0, 2.0], 0.0));
    [Fact]
    public void LargeAlpha()
    {
        // ADR 0891: the sum of the shares' powers underflowed to 0 and the index came back infinite
        double[] x = [4.0, 1.0, 3.0, 2.0];
        Assert.Equal(2.5, Measurements.HannahKayIndex(x, 1e308), 14);
        Assert.Equal(Math.Pow(0.4, -2000.0 / 1999.0), Measurements.HannahKayIndex(x, 2000.0), 13);
    }
}
