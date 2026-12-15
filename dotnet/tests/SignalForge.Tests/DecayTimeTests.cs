using Xunit;

namespace SignalForge.Tests;

/// <summary>Decay time from a curve (conventions: Decay time from a curve; ADR 0184).</summary>
public class DecayTimeTests
{
    [Fact]
    public void ReverberationTimeIsTheDecayTimeOfTheSchroederDecay()
    {
        var rng = new Random(34);
        var h = new double[6000];
        for (int n = 0; n < h.Length; n++)
            h[n] = (rng.NextDouble() - 0.5) * Math.Pow(0.998, n);
        Assert.Equal(Measurements.ReverberationTime(h, 8000), Measurements.DecayTime(Measurements.SchroederDecay(h), 8000));
    }

    [Fact]
    public void SlopeTimesRatePastTheDoubles()
    {
        // ADR 0843: m fs overflowed to -infinity and gave 0, or underflowed to 0 and threw
        Assert.Equal(1, Measurements.DecayTime([0.0, -10, -20, -30], 1e308) / 6e-308, 12);
        Assert.Equal(double.PositiveInfinity, Measurements.DecayTime([0.0, -1e-20, -2e-20, -3e-20, -4e-20], 1e-305, -0.5e-20, -2.5e-20));
    }
}
