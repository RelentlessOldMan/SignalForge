using Xunit;

namespace SignalForge.Tests;

/// <summary>Fractional-octave bands (conventions: Fractional-octave bands; ADR 0167).</summary>
public class OctaveBandTests
{
    [Fact]
    public void BandsTileWithoutGapsAndContain1KhzExactly()
    {
        double[][] rows = Units.OctaveBands(3, 20, 20000);
        Assert.Equal(30, rows.Length);
        for (int i = 1; i < rows.Length; i++)
            Assert.Equal(rows[i - 1][2], rows[i][0], 1e-13 * rows[i][0]);
        Assert.Contains(rows, r => r[1] == 1000.0);
    }

    [Fact]
    public void AnEmptyRangeGivesNoRows() => Assert.Empty(Units.OctaveBands(1, 1100, 1900));
    [Fact]
    public void BandsBelowTheNormalDoubles()
    {
        // ADR 0894: minFrequency / 1000 underflowed to 0 and no band came back
        double[][] rows = Units.OctaveBands(1, 1e-320, 2e-300);
        Assert.Equal(68, rows.Length);
        Assert.Equal(1.0, rows[26][1] / 1e-312, 12);
        Assert.Equal(1.0, rows[0][1] / Math.Pow(10, -319.8), 3);
        // minFrequency / 1000 rounds to 0
        rows = Units.OctaveBands(1, 2.2e-321, 1e-320);
        Assert.Equal(2, rows.Length);
        Assert.Equal(1.0, rows[0][1] / Math.Pow(10, -320.4), 2);
        Assert.Equal(1.0, rows[1][1] / Math.Pow(10, -320.1), 2);
    }
}
