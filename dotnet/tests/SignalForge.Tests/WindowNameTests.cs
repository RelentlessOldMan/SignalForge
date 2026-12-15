using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>An undefined window names the caller's parameter, window (ADR 0848).</summary>
public class WindowNameTests
{
    private const WindowType Bad = (WindowType)99;

    [Fact]
    public void UndefinedWindowNamesWindow()
    {
        double[] x = new double[64];
        x[3] = 1;
        Assert.Equal("type", Assert.ThrowsAny<ArgumentException>(() => Spectral.Window(Bad, 8)).ParamName);
        Assert.Equal("window", Assert.ThrowsAny<ArgumentException>(() => Spectral.WelchDof(16, 8, 4, Bad)).ParamName);
        Assert.Equal("window", Assert.ThrowsAny<ArgumentException>(() => Spectral.WelchPsd(x, 1000, 16, window: Bad)).ParamName);
        Assert.Equal("window", Assert.ThrowsAny<ArgumentException>(() => Spectral.BlackmanTukeyPsd(x, 1000, 8, Bad)).ParamName);
        Assert.Equal("window", Assert.ThrowsAny<ArgumentException>(() => Spectral.Istft([[Complex.One, Complex.One, Complex.One, Complex.One]], 4, 2, Bad)).ParamName);
        Assert.Equal("window", Assert.ThrowsAny<ArgumentException>(() => Dsp.FirLowpass(15, 100, 1000, Bad)).ParamName);
        Assert.Equal("window", Assert.ThrowsAny<ArgumentException>(() => Dsp.FirFrequencySampling(15, [0.0, 500.0], [1.0, 1.0], 1000, Bad)).ParamName);
        Assert.Equal("window", Assert.ThrowsAny<ArgumentException>(() => Measurements.Sfdr(x, 1000, Bad)).ParamName);
    }
}
