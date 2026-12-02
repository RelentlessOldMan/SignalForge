using Xunit;

namespace SignalForge.Tests;

/// <summary>Cronbach's alpha (ADR 0380).</summary>
public class CronbachAlphaTests
{
    [Fact]
    public void ThreeItems() =>
        Assert.Equal(21.0 / 29, Measurements.CronbachAlpha([[1.0, 2.0, 3.0, 4.0], [2.0, 1.0, 4.0, 3.0], [1.0, 3.0, 2.0, 4.0]]), 1e-14);

    [Theory]
    [InlineData(1020)]
    [InlineData(-1000)]
    [InlineData(-1060)]
    public void ScaledRowsGiveTheSameValue(int shift)
    {
        // a ratio of variances: rows times a power of 2 give the same value, here past the
        // doubles once squared or summed, and below the normals once squared (ADR 0693)
        double[][] rows = [[1.0, 2.0, 3.0, 4.0], [2.0, 1.0, 4.0, 3.0], [1.0, 3.0, 2.0, 5.0]];
        double[][] scaled = [.. rows.Select(r => r.Select(v => Math.ScaleB(v, shift)).ToArray())];
        Assert.Equal(Measurements.CronbachAlpha(rows), Measurements.CronbachAlpha(scaled));
    }

    [Fact]
    public void RejectsRaggedRows() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.CronbachAlpha([[1.0, 2.0, 3.0], [1.0, 2.0]]));
}
