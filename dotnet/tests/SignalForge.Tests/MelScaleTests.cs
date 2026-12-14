using Xunit;

namespace SignalForge.Tests;

/// <summary>Mel scale (conventions: Mel scale; ADR 0154).</summary>
public class MelScaleTests
{
    [Theory]
    [InlineData(MelScale.Htk)]
    [InlineData(MelScale.Slaney)]
    public void InverseOnAGridAndIncreasing(MelScale scale)
    {
        double previous = -1;
        for (int i = 0; i <= 400; i++)
        {
            double hz = 50.0 * i;
            double mel = Units.HzToMel(hz, scale);
            Assert.True(mel > previous);
            previous = mel;
            Assert.Equal(hz, Units.MelToHz(mel, scale), 1e-12 * hz + 1e-9);
        }
    }

    [Fact]
    public void ValuesNear0KeepTheirDigits()
    {
        // ADR 0831: log10(1 + x) and 10^x - 1 kept 3 of a tiny x's digits; the series' next
        // term is x/2 of the first, 7e-14 here
        double f = 1e-10, m = 1e-10;
        double want = 2595 * f / (700 * Math.Log(10));
        Assert.Equal(want, Units.HzToMel(f), 1e-12 * want);
        want = 700 * m * Math.Log(10) / 2595;
        Assert.Equal(want, Units.MelToHz(m), 1e-12 * want);
    }
}
