using Xunit;

namespace SignalForge.Tests;

/// <summary>Margalef's index (ADR 0542).</summary>
public class MargalefIndexTests
{
    [Fact]
    public void OneZero() =>
        Assert.Equal(2.0 / Math.Log(6.0), Measurements.MargalefIndex([0.0, 2.0, 2.0, 2.0]), 14);

    [Fact]
    public void OneHoldsAll() =>
        Assert.Equal(0.0, Measurements.MargalefIndex([0.0, 4.0]), 15);

    [Fact]
    public void RejectsTotalOfOne() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.MargalefIndex([0.5, 0.5]));
    [Fact]
    public void TotalPastTheDoubles()
    {
        // ADR 0885: the total overflowed to infinity and the index came back 0
        double[] x = [3, 1, 4, 1, 5, 9, 2, 6, 5, 3];
        double[] big = [.. x.Select(v => Math.ScaleB(v, 1020))];
        double want = 9 / (Math.Log(39) + 1020 * Math.Log(2));
        Assert.Equal(want, Measurements.MargalefIndex(big), 1e-15);
    }
}
