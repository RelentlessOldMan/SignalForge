using Xunit;

namespace SignalForge.Tests;

/// <summary>Menhinick's index (ADR 0541).</summary>
public class MenhinickIndexTests
{
    [Fact]
    public void OneZero() =>
        Assert.Equal(3.0 / Math.Sqrt(6.0), Measurements.MenhinickIndex([0.0, 2.0, 2.0, 2.0]), 14);

    [Fact]
    public void Ones() =>
        Assert.Equal(3.0, Measurements.MenhinickIndex([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]), 14);

    [Fact]
    public void RejectsAllZero() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.MenhinickIndex([0.0, 0.0]));
    [Fact]
    public void TotalPastTheDoubles()
    {
        // ADR 0885: the total overflowed to infinity and the index came back 0
        double[] x = [3, 1, 4, 1, 5, 9, 2, 6, 5, 3];
        double[] big = [.. x.Select(v => Math.ScaleB(v, 1020))];
        Assert.Equal(Math.ScaleB(Measurements.MenhinickIndex(x), -510), Measurements.MenhinickIndex(big));
    }
}
