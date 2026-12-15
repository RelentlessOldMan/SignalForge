using Xunit;

namespace SignalForge.Tests;

/// <summary>Schroeder reverberator (ADR 0295).</summary>
public class SchroederReverbTests
{
    [Fact]
    public void OneCombIsTheFeedbackComb()
    {
        double[] x = [0.3, -0.7, 1.1, 0.4, -0.9, 0.2, 0.8, -0.6];
        Assert.Equal(Dsp.CombFilter(x, 3, 0.5, feedback: true), Dsp.SchroederReverb(x, [3], [0.5], [], 0.5, 1.0));
    }

    [Fact]
    public void RejectsMismatchedGains() =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.SchroederReverb([1.0], [3, 5], [0.5], [], 0.5, 0.5));

    [Fact]
    public void ErrorsNameTheReverbsParameters()
    {
        // ADR 0851: CombFilter and AllpassComb named their own parameters, delay and gain
        double[] x = [1.0, 0.5, -0.5, 0.25];
        Assert.Equal("combs", Assert.ThrowsAny<ArgumentException>(() => Dsp.SchroederReverb(x, [3, 0], [0.5, 0.5], [2], 0.5, 0.5)).ParamName);
        Assert.Equal("combGains", Assert.ThrowsAny<ArgumentException>(() => Dsp.SchroederReverb(x, [3, 2], [0.5, 1.0], [2], 0.5, 0.5)).ParamName);
        Assert.Equal("combGains", Assert.ThrowsAny<ArgumentException>(() => Dsp.SchroederReverb(x, [3, 2], [0.5, double.NaN], [2], 0.5, 0.5)).ParamName);
        Assert.Equal("allpasses", Assert.ThrowsAny<ArgumentException>(() => Dsp.SchroederReverb(x, [3], [0.5], [2, 0], 0.5, 0.5)).ParamName);
        Assert.Equal("allpassGain", Assert.ThrowsAny<ArgumentException>(() => Dsp.SchroederReverb(x, [3], [0.5], [2], 1.0, 0.5)).ParamName);
        Assert.Equal("allpassGain", Assert.ThrowsAny<ArgumentException>(() => Dsp.SchroederReverb(x, [3], [0.5], [2], double.NaN, 0.5)).ParamName);
        // with no all-passes the gain is unused, and still accepted, as in Python
        Assert.Equal(4, Dsp.SchroederReverb(x, [3], [0.5], [], 1.0, 0.5).Length);
        Assert.Equal(4, Dsp.SchroederReverb(x, [3], [-0.99], [2], -0.99, 0.5).Length);
    }
}
