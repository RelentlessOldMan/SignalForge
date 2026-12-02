using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Yule-Walker AR PSD (conventions: Yule-Walker AR PSD; ADR 0203).</summary>
public class YuleWalkerPsdTests
{
    [Fact]
    public void DensityIntegratesToTheMeanPower()
    {
        var rng = new Random(50);
        var x = new double[200];
        var z = new Complex[200];
        double power = 0, complexPower = 0;
        for (int i = 0; i < x.Length; i++)
        {
            x[i] = rng.NextDouble() - 0.5;
            z[i] = new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5);
            power += x[i] * x[i];
            complexPower += z[i].Real * z[i].Real + z[i].Imaginary * z[i].Imaginary;
        }
        var d = Spectral.YuleWalkerPsd(x, 3.0, 4, nfft: 8192);
        Assert.Equal(power / x.Length, d.Psd.Sum() * d.BinWidth, 1e-9);
        var c = Spectral.YuleWalkerPsd(z, 3.0, 4, nfft: 8192);
        Assert.Equal(complexPower / z.Length, c.Psd.Sum() * c.BinWidth, 1e-9);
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
        double[] a = Spectral.YuleWalkerPsd(x, 1.0, 3).Psd;
        Complex[] y = [.. x.Select(v => new Complex(Math.ScaleB(v.Real, k), Math.ScaleB(v.Imaginary, k)))];
        int shift = (2 * k) + (k < 0 ? 1000 : -1000);
        Assert.Equal(a.Select(v => Math.ScaleB(v, shift)), Spectral.YuleWalkerPsd(y, Math.ScaleB(1.0, k < 0 ? -1000 : 1000), 3).Psd);
    }
}
