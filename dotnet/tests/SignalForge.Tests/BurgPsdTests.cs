using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Burg AR PSD (conventions: Burg AR PSD; ADR 0204).</summary>
public class BurgPsdTests
{
    [Fact]
    public void ToneInNoisePeaksAtItsFrequency()
    {
        var rng = new Random(52);
        var x = new double[128];
        for (int i = 0; i < x.Length; i++)
            x[i] = Math.Cos(2 * Math.PI * 0.12 * i) + (0.05 * (rng.NextDouble() - 0.5));
        var d = Spectral.BurgPsd(x, 1.0, 6, nfft: 1000);
        int best = Array.IndexOf(d.Psd, d.Psd.Max());
        Assert.Equal(0.12, d.Frequencies[best], 0.005);
    }

    [Theory]
    [InlineData(-540)]
    [InlineData(-700)]
    [InlineData(520)]
    [InlineData(600)]
    public void TinyAndHugeSamplesScaleExactly(int k)
    {
        // the fit is done on the samples divided by 2^e (ADR 0682); fs keeps the density normal
        var rng = new Random(11);
        Complex[] x = [.. Enumerable.Range(0, 16).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
        double[] a = Spectral.BurgPsd(x, 1.0, 3).Psd;
        Complex[] y = [.. x.Select(v => new Complex(Math.ScaleB(v.Real, k), Math.ScaleB(v.Imaginary, k)))];
        int shift = (2 * k) + (k < 0 ? 1000 : -1000);
        Assert.Equal(a.Select(v => Math.ScaleB(v, shift)), Spectral.BurgPsd(y, Math.ScaleB(1.0, k < 0 ? -1000 : 1000), 3).Psd);
    }

    [Fact]
    public void ErrorsNameThePublicParameter()
    {
        // ADR 0841: the error named a helper's parameter, not the public method's
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Spectral.BurgPsd([1.0, double.NaN, 2, 3], 1000, 1)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Spectral.BurgPsd([Complex.One, new Complex(double.NaN, 0), Complex.One, Complex.One], 1000, 1)).ParamName);
    }
}
