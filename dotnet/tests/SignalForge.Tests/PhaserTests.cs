using Xunit;

namespace SignalForge.Tests;

/// <summary>Phaser (ADR 0274).</summary>
public class PhaserTests
{
    [Fact]
    public void DryAtZeroMix()
    {
        double[] x = [0.3, -0.7, 1.1, 0.4];
        Assert.Equal(x, Dsp.Phaser(x, 3, 1.0, 3.0, 1.0, 8.0, 0.0));
    }

    [Fact]
    public void RejectsHighAtNyquist() =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Phaser([1.0], 2, 1.0, 4.0, 1.0, 8.0, 0.5));

    [Fact]
    public void ErrorsNameThePublicParameter()
    {
        // ADR 0841: the error named a helper's parameter, not the public method's
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Dsp.Phaser(System.Array.Empty<double>(), 1, 100, 200, 1, 1000, 0.5)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Dsp.Phaser(System.Array.Empty<System.Numerics.Complex>(), 1, 100, 200, 1, 1000, 0.5)).ParamName);
        Assert.Equal("rate", Assert.ThrowsAny<ArgumentException>(() => Dsp.Phaser(new double[1000], 1, 100, 200, 1.7e308, 1000, 0.5)).ParamName);
        Assert.Equal("rate", Assert.ThrowsAny<ArgumentException>(() => Dsp.Phaser(new System.Numerics.Complex[1000], 1, 100, 200, 1.7e308, 1000, 0.5)).ParamName);
    }
}
