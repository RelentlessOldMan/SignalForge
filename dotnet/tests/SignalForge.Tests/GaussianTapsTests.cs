using Xunit;

namespace SignalForge.Tests;

/// <summary>Gaussian pulse-shaping taps (conventions: Pulse shaping, Gaussian taps; ADR 0863).</summary>
public class GaussianTapsTests
{
    [Theory]
    [InlineData(0.3, 4, 4)]
    [InlineData(0.5, 1, 2)]
    [InlineData(0.25, 8, 6)]
    [InlineData(2.0, 3, 2)]
    public void UnitSumSymmetricPeakInTheMiddle(double bt, int sps, int span)
    {
        double[] h = Dsp.GaussianTaps(bt, sps, span);
        Assert.Equal(span * sps + 1, h.Length);
        Assert.Equal(1, h.Sum(), 1e-15);
        Assert.Equal(h, h.Reverse());
        Assert.Equal(span * sps / 2, Array.IndexOf(h, h.Max()));
    }

    [Theory]
    [InlineData(0.2)]
    [InlineData(0.3)]
    [InlineData(0.5)]
    [InlineData(1.0)]
    public void BtIsThe3dBBandwidth(double bt)
    {
        const int sps = 32;
        double[] h = Dsp.GaussianTaps(bt, sps, 16);
        // the transform at f = BT symbol rates is 1/sqrt(2) of its value at 0
        double at = h.Select((v, i) => v * Math.Cos(2 * Math.PI * bt * (i - (h.Length - 1) / 2.0) / sps)).Sum();
        Assert.Equal(Math.Sqrt(0.5), at, 1e-9);
    }

    [Fact]
    public void ByHand()
    {
        double e = Math.Exp(-2 * Math.PI * Math.PI * 0.25 / Math.Log(2));
        double[] h = Dsp.GaussianTaps(0.5, 1, 2);
        Assert.Equal(e / (1 + 2 * e), h[0], 1e-15);
        Assert.Equal(1 / (1 + 2 * e), h[1], 1e-15);
        Assert.Equal(e / (1 + 2 * e), h[2], 1e-15);
        // a filter far wider than a symbol leaves one tap
        Assert.Equal([0, 0, 1, 0, 0], Dsp.GaussianTaps(1e200, 2, 2));
    }

    [Theory]
    [InlineData(0.0, 4, 4, "bt")]
    [InlineData(-0.3, 4, 4, "bt")]
    [InlineData(double.PositiveInfinity, 4, 4, "bt")]
    [InlineData(double.NaN, 4, 4, "bt")]
    [InlineData(1e308, 4, 4, "bt")]
    [InlineData(0.3, 0, 4, "samplesPerSymbol")]
    [InlineData(0.3, 4, 3, "spanSymbols")]
    [InlineData(0.3, 4, 0, "spanSymbols")]
    public void BadArguments(double bt, int sps, int span, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Dsp.GaussianTaps(bt, sps, span)).ParamName);
}
