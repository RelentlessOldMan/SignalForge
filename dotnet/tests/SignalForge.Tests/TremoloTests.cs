using Xunit;

namespace SignalForge.Tests;

/// <summary>Tremolo (ADR 0261).</summary>
public class TremoloTests
{
    [Fact]
    public void QuarterRateGains()
    {
        double[] y = Dsp.Tremolo([1.0, 1.0, 1.0, 1.0], 250.0, 0.5, 1000.0);
        double[] want = [1.0, 0.75, 0.5, 0.75];
        for (int n = 0; n < want.Length; n++)
            Assert.Equal(want[n], y[n], 1e-15);
    }

    [Fact]
    public void RejectsDepthAboveOne() =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Tremolo([1.0], 5.0, 1.5, 1000.0));

    [Fact]
    public void ErrorsNameThePublicParameter()
    {
        // ADR 0841: the error named a helper's parameter, not the public method's
        Assert.Equal("rate", Assert.ThrowsAny<ArgumentException>(() => Dsp.Tremolo([1.0], double.NaN, 0.5, 48000)).ParamName);
        Assert.Equal("rate", Assert.ThrowsAny<ArgumentException>(() => Dsp.Tremolo([System.Numerics.Complex.One], double.NaN, 0.5, 48000)).ParamName);
        Assert.Equal("rate", Assert.ThrowsAny<ArgumentException>(() => Dsp.Tremolo(new double[1000], 1.7e308, 0.5, 1000)).ParamName);
    }
}
