using Xunit;

namespace SignalForge.Tests;

/// <summary>Gleason's index (ADR 0543).</summary>
public class GleasonIndexTests
{
    [Fact]
    public void OneZero() =>
        Assert.Equal(3.0 / Math.Log(6.0), Measurements.GleasonIndex([0.0, 2.0, 2.0, 2.0]), 14);

    [Fact]
    public void Two() =>
        Assert.Equal(1.0 / Math.Log(2.0), Measurements.GleasonIndex([3.0, 1.0]), 14);

    [Fact]
    public void RejectsTotalOfOne() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.GleasonIndex([0.5, 0.5]));
    [Fact]
    public void TotalPastTheDoubles()
    {
        // ADR 0885: the total overflowed to infinity and the index came back 0
        double[] x = [3, 1, 4, 1, 5, 9, 2, 6, 5, 3];
        double[] big = [.. x.Select(v => Math.ScaleB(v, 1020))];
        double want = 10 / (Math.Log(39) + 1020 * Math.Log(2));
        Assert.Equal(want, Measurements.GleasonIndex(big), 1e-15);
    }
}
