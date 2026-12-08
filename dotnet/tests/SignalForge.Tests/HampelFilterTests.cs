using Xunit;

namespace SignalForge.Tests;

/// <summary>Hampel filter (ADR 0235).</summary>
public class HampelFilterTests
{
    [Fact]
    public void ZeroThresholdIsTheMedianFilter()
    {
        double[] x = [3.0, -1.0, 4.0, 1.0, -5.0, 9.0, 2.0];
        Assert.Equal(Dsp.MedianFilter(x, 3), Dsp.HampelFilter(x, 3, 0.0));
    }

    [Fact]
    public void KappaIsTheNearestDoubleToOneOverTheQuartile()
    {
        // 1/Φ⁻¹(3/4) = 1.48260221850560186…; 1.482602218505602 lies above it, so a deviation of
        // exactly that much, with MAD 1 and threshold 1, is past the limit, and 1.4826022185056018,
        // below it, is not
        const double Above = 1.482602218505602, Below = 1.4826022185056018;
        Assert.Equal(0.0, Dsp.HampelFilter([-1.0, Above, 0.0], 3, 1.0)[1]);
        Assert.Equal(Below, Dsp.HampelFilter([-1.0, Below, 0.0], 3, 1.0)[1]);
    }
}
