using Xunit;

namespace SignalForge.Tests;

/// <summary>Wavelet denoising by the universal threshold (ADR 0744).</summary>
public class WaveletDenoiseTests
{
    private const double Kappa = 1.4826022185056018;
    private static readonly double Big = double.MaxValue;

    // a step at sample 24 plus a fixed, alternating ripple
    private static double[] Noisy()
    {
        double[] x = new double[64];
        for (int i = 0; i < 64; i++)
            x[i] = (i < 24 ? 0.0 : 2.0) + (0.1 * Math.Sin(1.7 * i * i));
        return x;
    }

    private static double Median(double[] v)
    {
        double[] m = v.Select(Math.Abs).Order().ToArray();
        int k = m.Length;
        return k % 2 == 1 ? m[k / 2] : (m[(k / 2) - 1] / 2) + (m[k / 2] / 2);
    }

    private static double[] Shrink(double[] c, double lam, ThresholdMode mode) =>
        c.Select(v => Math.Abs(v) <= lam ? 0 : mode == ThresholdMode.Soft ? v - (lam * Math.Sign(v)) : v).ToArray();

    [Theory]
    [InlineData(Wavelet.Haar, ThresholdMode.Soft)]
    [InlineData(Wavelet.Haar, ThresholdMode.Hard)]
    [InlineData(Wavelet.Db2, ThresholdMode.Soft)]
    [InlineData(Wavelet.Db2, ThresholdMode.Hard)]
    public void IsTheTransformShrunkAndInverted(Wavelet wavelet, ThresholdMode mode)
    {
        double[] x = Noisy();
        WaveletDenoise r = Dsp.WaveletDenoise(x, wavelet, 3, mode: mode);
        double[][] c = Dsp.DwtMultilevel(x, wavelet, 3);
        Assert.Equal(Kappa * Median(c[^1]), r.Noise);
        Assert.Equal(r.Noise * Math.Sqrt(2 * Math.Log(64)), r.Threshold);
        double[][] s = [c[0], .. c.Skip(1).Select(d => Shrink(d, r.Threshold, mode))];
        double[] want = Dsp.IdwtMultilevel(s, wavelet);
        for (int i = 0; i < 64; i++)
            Assert.Equal(want[i], r.Samples[i], 1e-15);
    }

    [Fact]
    public void AGivenThresholdIsUsedAndTheNoiseStillReported()
    {
        WaveletDenoise r = Dsp.WaveletDenoise(Noisy(), Wavelet.Db2, 2, 0.25, ThresholdMode.Hard);
        Assert.Equal(0.25, r.Threshold);
        Assert.Equal(Dsp.WaveletDenoise(Noisy(), Wavelet.Db2, 2).Noise, r.Noise);
    }

    [Fact]
    public void ZeroThresholdGivesTheSamplesBack()
    {
        double[] x = Noisy();
        double[] y = Dsp.WaveletDenoise(x, Wavelet.Db2, 3, 0).Samples;
        for (int i = 0; i < 64; i++)
            Assert.Equal(x[i], y[i], 1e-14);
    }

    [Fact]
    public void AHugeThresholdKeepsOnlyTheApproximation()
    {
        double[] x = Noisy();
        double[] y = Dsp.WaveletDenoise(x, Wavelet.Haar, 2, 1e9).Samples;
        for (int i = 0; i < 64; i++)
            Assert.Equal(x.Skip(i / 4 * 4).Take(4).Average(), y[i], 1e-14);
    }

    [Fact]
    public void SoftShrinksSurvivorsAndHardKeepsThem()
    {
        double[] x = [0, 0, 0, 4]; // haar d_1 = (0, −4/√2)
        double[] hard = Dsp.WaveletDenoise(x, Wavelet.Haar, 1, 1.0, ThresholdMode.Hard).Samples;
        double[] soft = Dsp.WaveletDenoise(x, Wavelet.Haar, 1, 1.0).Samples;
        double s = 1 / Math.Sqrt(2);
        double[] want = [0, 0, s, 4 - s];
        for (int i = 0; i < 4; i++)
        {
            Assert.Equal(x[i], hard[i], 1e-15);
            Assert.Equal(want[i], soft[i], 1e-15);
        }
    }

    [Fact]
    public void ADetailAtTheThresholdIsZeroed()
    {
        // |c| ≤ λ is shrunk to 0: hard keeps nothing here, soft would give 0 anyway
        double[] x = [0, 0, 0, 4];
        double lam = Math.Abs(Dsp.Dwt(x, Wavelet.Haar).Detail[1]);
        double[] y = Dsp.WaveletDenoise(x, Wavelet.Haar, 1, lam, ThresholdMode.Hard).Samples;
        double[] want = [0, 0, 2, 2];
        for (int i = 0; i < 4; i++)
            Assert.Equal(want[i], y[i], 1e-15);
    }

    [Fact]
    public void TheMedianOfAnEvenCountDoesNotOverflow()
    {
        // two finest details of 0.6 BIG: their sum is past the doubles, their mean is not
        double u = 0.6 * Big / Math.Sqrt(2);
        WaveletDenoise r = Dsp.WaveletDenoise([u, -u, -u, u], Wavelet.Haar, 1, 0);
        Assert.Equal(Kappa * 0.6 * Big, r.Noise, Kappa * 0.6 * Big * 1e-15);
    }

    [Fact]
    public void TheMedianOfAnOddCountIsTheMiddleOne()
    {
        double[] x = [0, 1, 0, 3, 0, 9]; // haar |d_1| = (1, 3, 9)/√2
        Assert.Equal(Kappa * (3 / Math.Sqrt(2)), Dsp.WaveletDenoise(x, Wavelet.Haar, 1).Noise);
    }

    [Fact]
    public void NoisePastTheDoublesShrinksEveryDetail()
    {
        double b = 0.6 * Big;
        WaveletDenoise r = Dsp.WaveletDenoise([b, -b, b, -b, b, -b, b, -b], Wavelet.Haar, 1);
        Assert.Equal(double.PositiveInfinity, r.Noise);
        Assert.Equal(double.PositiveInfinity, r.Threshold);
        Assert.Equal(new double[8], r.Samples);
    }

    [Theory]
    [InlineData(-1)]
    [InlineData(2)]
    public void RejectsAnUnknownMode(int mode)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Dsp.WaveletDenoise(Noisy(), Wavelet.Haar, 2, mode: (ThresholdMode)mode));
        Assert.Equal("mode", e.ParamName);
    }

    [Theory]
    [InlineData(-0.1)]
    [InlineData(double.PositiveInfinity)]
    [InlineData(double.NaN)]
    public void RejectsABadThreshold(double threshold)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Dsp.WaveletDenoise(Noisy(), Wavelet.Haar, 2, threshold));
        Assert.Equal("threshold", e.ParamName);
    }

    [Fact]
    public void RejectsWhatDwtMultilevelRejects()
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WaveletDenoise(Noisy(), Wavelet.Haar, 0));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WaveletDenoise(Noisy().AsSpan(0, 12), Wavelet.Haar, 3));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WaveletDenoise([], Wavelet.Haar, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WaveletDenoise([1.0, double.NaN], Wavelet.Haar, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WaveletDenoise([1.0, 2.0], (Wavelet)7, 1));
    }
}
