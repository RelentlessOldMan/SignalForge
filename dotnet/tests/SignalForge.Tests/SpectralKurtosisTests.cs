using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Spectral kurtosis (conventions: Spectral kurtosis; ADR 0918).</summary>
public class SpectralKurtosisTests
{
    [Fact]
    public void ImpulsesWorkedByHand()
    {
        double[] x = [1, 0, 0, 0, 0, 0, 2, 0, 0, -3, 0, 0];
        var sk = Spectral.SpectralKurtosis(x, 4, nperseg: 4, noverlap: 0, window: WindowType.Rectangular);
        Assert.Equal(3, sk.NumSegments);
        Assert.Equal([0.0, 1.0, 2.0], sk.Frequencies);
        Assert.All(sk.Values, v => Assert.Equal(-0.5, v, 1e-12));
    }

    [Fact]
    public void OneSegmentIsMinusOne()
    {
        var sk = Spectral.SpectralKurtosis([1.0, -2.0, 0.5, 3.0], 1, window: WindowType.Rectangular);
        Assert.Equal(1, sk.NumSegments);
        Assert.All(sk.Values, v => Assert.Equal(-1, v, 1e-12));
    }

    [Fact]
    public void ImpulsiveNoiseIsLargeAndUniformNoiseSmall()
    {
        var rng = new Random(7);
        var x = new double[64 * 500];
        for (int i = 0; i < x.Length; i++)
            x[i] = rng.NextDouble() - 0.5;
        var calm = Spectral.SpectralKurtosis(x, 1, nperseg: 64, noverlap: 0, window: WindowType.Rectangular).Values;
        Assert.All(calm[1..^1], v => Assert.True(Math.Abs(v) < 0.3, $"{v}"));
        for (int i = 0; i < 20; i++)
            x[rng.Next(x.Length)] += 30;
        var spiky = Spectral.SpectralKurtosis(x, 1, nperseg: 64, noverlap: 0).Values;
        Assert.All(spiky[1..^1], v => Assert.True(v > 5, $"{v}"));
    }

    [Fact]
    public void ComplexInputUsesEveryBinShifted()
    {
        var z = new Complex[24];
        for (int i = 0; i < z.Length; i++)
            z[i] = Complex.FromPolarCoordinates(1, 2 * Math.PI * i / 4);
        var sk = Spectral.SpectralKurtosis(z, 8, nperseg: 8, noverlap: 0, window: WindowType.Rectangular);
        Assert.Equal([-4.0, -3, -2, -1, 0, 1, 2, 3], sk.Frequencies);
        Assert.Equal(-1, sk.Values[6], 1e-12);
    }

    [Theory]
    [InlineData(700)]
    [InlineData(-700)]
    public void PowerOfTwoScaleChangesNothing(int e)
    {
        var rng = new Random(3);
        var x = new double[40];
        for (int i = 0; i < x.Length; i++)
            x[i] = rng.NextDouble() - 0.5;
        var scaled = x.Select(v => Math.ScaleB(v, e)).ToArray();
        var a = Spectral.SpectralKurtosis(x, 1, nperseg: 8).Values;
        var b = Spectral.SpectralKurtosis(scaled, 1, nperseg: 8).Values;
        for (int k = 0; k < a.Length; k++)
            Assert.Equal(a[k], b[k], 1e-12);
    }

    [Fact]
    public void ZeroPowerIsNaN() =>
        Assert.All(Spectral.SpectralKurtosis([2.0, 2, 2, 2], 1, nperseg: 2, detrend: Detrend.Constant).Values,
            v => Assert.True(double.IsNaN(v)));

    [Fact]
    public void BadArguments()
    {
        Assert.Throws<ArgumentException>(() => Spectral.SpectralKurtosis([1.0, double.NaN], 1));
        Assert.Throws<ArgumentException>(() =>
            Spectral.SpectralKurtosis([Complex.One, new Complex(0, double.PositiveInfinity)], 1));
        Assert.Throws<ArgumentException>(() =>
            Spectral.SpectralKurtosis([new Complex(double.NaN, 0), Complex.One], 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => Spectral.SpectralKurtosis([1.0, 2.0], 0));
        Assert.ThrowsAny<ArgumentException>(() => Spectral.SpectralKurtosis([1.0, 2.0], 1, nperseg: 3));
        var e = Assert.Throws<ArgumentException>(() => Spectral.SpectralKurtosis([1.0, double.NaN], 0));
        Assert.Equal("samples", e.ParamName);
    }
}
