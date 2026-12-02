using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Welch, spectrogram and multitaper PSDs of samples past 2^±200 (ADR 0683).</summary>
public class PsdExtremeScaleTests
{
    private static readonly Dictionary<string, Func<Complex[], double, double[]>> Psds = new()
    {
        ["welch_mean"] = (x, fs) => Spectral.WelchPsd(x, fs, nperseg: 16).Psd,
        ["welch_median"] = (x, fs) => Spectral.WelchPsd(x, fs, nperseg: 16, average: WelchAverage.Median).Psd,
        ["welch_linear"] = (x, fs) => Spectral.WelchPsd(x, fs, nperseg: 16, detrend: Detrend.Linear).Psd,
        ["multitaper"] = (x, fs) => Spectral.MultitaperPsd(x, fs, 2.5).Psd,
        ["multitaper_adaptive"] = (x, fs) => Spectral.MultitaperPsd(x, fs, 2.5, adaptive: true).Psd,
        ["spectrogram"] = (x, fs) => [.. Spectral.Spectrogram(x, fs, 16).Psd.SelectMany(r => r)],
    };

    public static TheoryData<string, int, int> Cases()
    {
        var data = new TheoryData<string, int, int>();
        foreach (string name in Psds.Keys)
        {
            foreach ((int k, int j) in new[] { (-600, -1000), (-560, -1000), (560, 1000), (600, 1000) })
                data.Add(name, k, j);
        }
        return data;
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void ScaledSamplesAndRateScaleTheDensityExactly(string name, int k, int j)
    {
        // the samples times 2^k and the rate times 2^j: the density times 2^(2k - j), all normal
        var rng = new Random(12);
        Complex[] x = [.. Enumerable.Range(0, 48).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
        double[] a = Psds[name](x, 1.0);
        Complex[] y = [.. x.Select(v => new Complex(Math.ScaleB(v.Real, k), Math.ScaleB(v.Imaginary, k)))];
        Assert.Equal(a.Select(v => Math.ScaleB(v, (2 * k) - j)), Psds[name](y, Math.ScaleB(1.0, j)));
    }

    [Theory]
    [MemberData(nameof(Names))]
    public void ADensityPastTheDoublesIsInfinite(string name)
    {
        // samples at 2^150 are below the 2^200 threshold, so only fs = 2^-1000 leaves the doubles
        var rng = new Random(15);
        Complex[] x = [.. Enumerable.Range(0, 48).Select(_ => new Complex(
            Math.ScaleB(rng.NextDouble() - 0.5, 150), Math.ScaleB(rng.NextDouble() - 0.5, 150)))];
        Assert.All(Psds[name](x, Math.ScaleB(1.0, -1000)), v => Assert.Equal(double.PositiveInfinity, v));
    }

    public static TheoryData<string> Names() => [.. Psds.Keys];

    [Fact]
    public void RealSamplesToo()
    {
        var rng = new Random(13);
        double[] x = [.. Enumerable.Range(0, 40).Select(_ => rng.NextDouble() - 0.5)];
        double[] a = Spectral.WelchPsd(x, 1.0, nperseg: 16).Psd;
        double[] y = [.. x.Select(v => Math.ScaleB(v, 700))];
        Assert.Equal(a.Select(v => Math.ScaleB(v, 400)), Spectral.WelchPsd(y, Math.ScaleB(1.0, 1000), nperseg: 16).Psd);
    }
}
