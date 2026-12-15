using Xunit;

namespace SignalForge.Tests;

/// <summary>Sidechain compressor (ADR 0278).</summary>
public class DuckTests
{
    [Fact]
    public void SelfKeyedIsTheCompressor()
    {
        double[] x = [0.3, -0.7, 1.1, 0.4, -0.9, 0.2, 0.8, -0.6];
        Assert.Equal(Dsp.Compress(x, -6.0, 4.0, 0.25, 0.75, 6.0, 2.0), Dsp.Duck(x, x, -6.0, 4.0, 0.25, 0.75, 6.0, 2.0));
    }

    [Fact]
    public void RejectsMismatchedKey() =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Duck([1.0, 2.0], [1.0], 0.0, 2.0, 0.5, 0.5));

    [Fact]
    public void ErrorsNameThePublicParameter()
    {
        // ADR 0841: the error named a helper's parameter, not the public method's
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Dsp.Duck([1.0, 2.0], [1.0], -20, 4, 0.5, 0.5)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Dsp.Duck([System.Numerics.Complex.One, System.Numerics.Complex.One], [1.0], -20, 4, 0.5, 0.5)).ParamName);
    }

    [Fact]
    public void KeyErrorsNameKey()
    {
        // ADR 0847: the envelope follower's checks named its own parameter, samples
        Assert.Equal("key", Assert.ThrowsAny<ArgumentException>(() => Dsp.Duck([1.0], [], -20, 4, 0.5, 0.5)).ParamName);
        Assert.Equal("key", Assert.ThrowsAny<ArgumentException>(() => Dsp.Duck([1.0], [double.NaN], -20, 4, 0.5, 0.5)).ParamName);
        Assert.Equal("key", Assert.ThrowsAny<ArgumentException>(() => Dsp.Duck([System.Numerics.Complex.One], [double.NaN], -20, 4, 0.5, 0.5)).ParamName);
    }
}
