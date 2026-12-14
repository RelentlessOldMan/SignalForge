using Xunit;

namespace SignalForge.Tests;

/// <summary>ERB scale (conventions: ERB scale; ADR 0160).</summary>
public class ErbScaleTests
{
    [Theory]
    [InlineData(0.0)]
    [InlineData(250.0)]
    [InlineData(4000.0)]
    [InlineData(20000.0)]
    public void RoundTrip(double hz) => Assert.Equal(hz, Units.ErbRateToHz(Units.HzToErbRate(hz)), 1e-9);

    [Theory]
    [InlineData(100.0)]
    [InlineData(1000.0)]
    [InlineData(5000.0)]
    public void RateSlopeTimesBandwidthIsTheConstantRatio(double hz)
    {
        const double H = 1e-3;
        double slope = (Units.HzToErbRate(hz + H) - Units.HzToErbRate(hz - H)) / (2 * H);
        double ratio = 21.4 * 24.7 * 4.37 / (1000 * Math.Log(10)); // about 1.0032 (ADR 0160)
        Assert.Equal(ratio, slope * Units.ErbBandwidth(hz), 1e-7);
    }

    [Fact]
    public void ValuesNear0KeepTheirDigits()
    {
        // ADR 0831: log10(1 + x) and 10^x - 1 kept 3 of a tiny x's digits; for the inverse the
        // series takes its second term, x^2/2, the third being 2e-23 of the first
        double f = 1e-10, e = 1e-10;
        double want = 21.4 * 4.37e-3 * f / Math.Log(10);
        Assert.Equal(want, Units.HzToErbRate(f), 1e-12 * want);
        double x = e * Math.Log(10) / 21.4;
        want = (x + x * x / 2) * 1000 / 4.37;
        Assert.Equal(want, Units.ErbRateToHz(e), 1e-12 * want);
    }

    [Fact]
    public void ValuesNearTheLargestDoubleStayFinite()
    {
        // ADR 0831: 4.37 f, and the inverse's value times 1000, passed the doubles
        double f = 1e308;
        double want = 21.4 * (Math.Log10(4.37e-3) + 308);
        Assert.Equal(want, Units.HzToErbRate(f), 1e-14 * want);
        want = 24.7 * 4.37e-3 * f;
        Assert.Equal(want, Units.ErbBandwidth(f), 1e-14 * want);
        want = Math.Pow(10, 6540 / 21.4 - 305) * 1e305 / 4.37 * 1000;
        Assert.Equal(want, Units.ErbRateToHz(6540), 1e-12 * want);
    }
}
