using Xunit;

namespace SignalForge.Tests;

/// <summary>MFCC (conventions: MFCC; ADR 0157).</summary>
public class MfccTests
{
    [Fact]
    public void ScalingThePowerChangesOnlyC0()
    {
        double[][] w = Spectral.MelFilterbank(24, 512, 16000, 100, 7000);
        var rng = new Random(3);
        double[] p = Enumerable.Range(0, 257).Select(_ => 0.5 + 1.5 * rng.NextDouble()).ToArray();
        double[] a = Spectral.Mfcc(p, w, 13);
        double[] b = Spectral.Mfcc(p.Select(v => 9 * v).ToArray(), w, 13);
        Assert.Equal(Math.Sqrt(24) * Math.Log(9), b[0] - a[0], 1e-12);
        for (int i = 1; i < 13; i++)
            Assert.Equal(a[i], b[i], 1e-12);
    }

    [Fact]
    public void RejectsJaggedFilterbank()
    {
        double[][] w = [[1, 0], [1]];
        Assert.Throws<ArgumentException>(() => Spectral.Mfcc([1.0, 2.0], w, 1));
    }

    [Fact]
    public void BandsPastTheLargestDoubleHaveFiniteLogs()
    {
        // ADR 0830: band 2^1024 passed the doubles, so its log was inf and the DCT threw
        double b = Math.ScaleB(1, 1023), ln2 = Math.Log(2);
        double[] want = [2047 * ln2 / Math.Sqrt(2), ln2 / Math.Sqrt(2)];
        double[] got = Spectral.Mfcc([b, b], [[1, 1], [1, 0]], 2);
        double[] swapped = Spectral.Mfcc([1.0, 1], [[b, b], [b, 0]], 2);
        for (int i = 0; i < 2; i++)
        {
            Assert.Equal(want[i], got[i], 1e-12);
            Assert.Equal(want[i], swapped[i], 1e-12);
        }
    }

    [Fact]
    public void BadWeightsAreNamedBeforeBadCountsOrFloors()
    {
        // ADR 0834: Python checks the filterbank before nCoefficients and floor
        var e = Assert.ThrowsAny<ArgumentException>(() => Spectral.Mfcc([1.0], [[double.NaN]], 0));
        Assert.Equal("filterbank", e.ParamName);
        e = Assert.ThrowsAny<ArgumentException>(() => Spectral.Mfcc([1.0], [[double.NaN]], 1, 0));
        Assert.Equal("filterbank", e.ParamName);
    }
}
