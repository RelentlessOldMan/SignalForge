using Xunit;

namespace SignalForge.Tests;

/// <summary>Wavelet denoising by the universal threshold (ADR 0744), decimated or stationary (ADR 0758), in one
/// and two dimensions (ADR 0763).</summary>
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

    public static TheoryData<int, Wavelet, int> Scales()
    {
        var data = new TheoryData<int, Wavelet, int>();
        foreach (int k in new[] { -1054, -1050, -1040, -1000, 1000, 1020 })
        {
            data.Add(k, Wavelet.Haar, 1);
            data.Add(k, Wavelet.Haar, 3);
            data.Add(k, Wavelet.Db2, 2);
        }
        return data;
    }

    [Theory]
    [MemberData(nameof(Scales))]
    public void APowerOfTwoScalesExactly(int k, Wavelet wavelet, int levels)
    {
        // computed on the samples scaled by a power of 2 (ADRs 0745, 0747), so 2^k times the samples gives
        // 2^k times the result, rounded once; multiples of 2^-20 below 2, exact down to k = -1054
        double[] n = Noisy();
        double top = n.Max(Math.Abs);
        double[] x = n.Select(v => Math.Round(v / top * 1.5 * (1 << 20)) / (1 << 20)).ToArray();
        WaveletDenoise r = Dsp.WaveletDenoise(x, wavelet, levels);
        WaveletDenoise s = Dsp.WaveletDenoise(x.Select(v => Math.ScaleB(v, k)).ToArray(), wavelet, levels);
        Assert.Equal(r.Samples.Select(v => Math.ScaleB(v, k)), s.Samples);
        Assert.Equal(Math.ScaleB(r.Noise, k), s.Noise);
        Assert.Equal(Math.ScaleB(r.Threshold, k), s.Threshold);
    }

    [Fact]
    public void SubnormalDetailsAreNotRoundedBeforeTheMedian()
    {
        // haar of (3, 1, 7, 5, 13, 1, 1, 3) ulps: d_1 = (2, 2, 12, −2)/√2; rounded to the subnormals
        // each 1.41 is 1 and the halved median 1/2 + 1/2 is 0, so nothing was shrunk; exactly, the
        // noise is 2.10 ulps and λ 4.28
        double tiny = double.Epsilon;
        double[] x = [3, 1, 7, 5, 13, 1, 1, 3];
        WaveletDenoise r = Dsp.WaveletDenoise(x.Select(v => v * tiny).ToArray(), Wavelet.Haar, 1);
        Assert.Equal(2 * tiny, r.Noise);
        Assert.Equal(4 * tiny, r.Threshold);
        Assert.Equal(Dsp.WaveletDenoise(x, Wavelet.Haar, 1).Samples.Select(v => Math.ScaleB(v, -1074)), r.Samples);
        Assert.Equal(new double[] { 2, 2, 6, 6 }, r.Samples.Take(4).Select(v => v / tiny));
    }

    [Fact]
    public void TheEvenMedianRoundsOnce()
    {
        // |d_1| = (0, 1, 1, 1) ulps of the smallest subnormal beside a top of 1: (1 + 1)/2 is 1 ulp,
        // 1/2 + 1/2 would round each half to 0; the noise is κ ulps, 1 ulp
        double t = double.Epsilon;
        Assert.Equal(t, Dsp.WaveletDenoise([1, 1, 0, t, 0, t, 0, t], Wavelet.Haar, 1).Noise);
    }

    [Fact]
    public void ADetailPastTheDoublesWithAGivenThreshold()
    {
        // d_1 = √2 BIG is past the doubles but shrunk by BIG it is not: ±(√2 − 1) BIG/√2
        WaveletDenoise r = Dsp.WaveletDenoise([Big, -Big], Wavelet.Haar, 1, Big);
        double w = (1 - (1 / Math.Sqrt(2))) * Big;
        Assert.Equal(w, r.Samples[0], w * 1e-15);
        Assert.Equal(-w, r.Samples[1], w * 1e-15);
        Assert.Equal(double.PositiveInfinity, r.Noise);
        Assert.Equal(Big, r.Threshold);
    }

    [Fact]
    public void AnIntermediateApproximationPastTheDoublesIsNotRefused()
    {
        // DwtMultilevel refuses a_1 = 1.27 BIG; the denoiser works on the scaled samples
        double b = 0.9 * Big;
        WaveletDenoise r = Dsp.WaveletDenoise([b, b, b, b], Wavelet.Haar, 2);
        foreach (double v in r.Samples)
            Assert.Equal(b, v, b * 1e-15);
        Assert.Equal(0, r.Noise);
        Assert.Equal(0, r.Threshold);
    }

    [Fact]
    public void ANegativeZeroThresholdIsReportedAsZero() =>
        Assert.False(double.IsNegative(Dsp.WaveletDenoise(Noisy(), Wavelet.Haar, 2, -0.0).Threshold));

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
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WaveletDenoise([1.0, 2.0], (Wavelet)10, 1));
    }

    private static readonly double Small = 1.3 * Math.ScaleB(1.0, -60); // 2^-1060 times a top near 2^1000: subnormal if scaled into [1, 2)

    private static void Near(double[] want, double[] got)
    {
        Assert.Equal(want.Length, got.Length);
        for (int i = 0; i < want.Length; i++)
            Assert.Equal(want[i], got[i], Math.Abs(want[i]) * 1e-15);
    }

    [Fact]
    public void ASmallSampleBesideAHugeTopKeepsItsDigits()
    {
        // haar, one level, threshold 0 gives the samples back; scaled into [1, 2) the small one was subnormal and
        // came back 3.8e-5 off (review of ADR 0745)
        double[] x = [Math.ScaleB(1.0, 1000), Math.ScaleB(1.0, 1000), 0.0, Small];
        Near(x, Dsp.WaveletDenoise(x, Wavelet.Haar, 1, 0.0).Samples);
    }

    [Theory]
    [InlineData(0.97, true)]
    [InlineData(1.03, false)]
    public void ASmallDetailBesideAHugeTopIsJudgedOnItsDigits(double factor, bool kept)
    {
        // the pair (0, y) has detail −y/√2; just above the threshold it stays, just below it goes
        double big = Math.ScaleB(1.0, 1000);
        double[] x = [big, big, 0.0, Small];
        var r = Dsp.WaveletDenoise(x, Wavelet.Haar, 1, factor * Small / Math.Sqrt(2), ThresholdMode.Hard);
        Near(kept ? x : [big, big, Small / 2, Small / 2], r.Samples);
    }

    [Fact]
    public void NegativeSamplesNearTheLargestDouble()
    {
        // the scale is taken from the largest magnitude, not the largest value: 0.9 BIG at two levels of haar is
        // 1.8 BIG unscaled. All details 0: the samples come back
        double[] x = [-0.9 * Big, -0.9 * Big, -0.9 * Big, -0.9 * Big];
        var r = Dsp.WaveletDenoise(x, Wavelet.Haar, 2);
        Near(x, r.Samples);
        Assert.Equal(0.0, r.Noise);
    }

    [Fact]
    public void TheScaleIsNotTakenFromTheFirstSample()
    {
        double[] x = [1.0, 0.9 * Big, 0.9 * Big, 0.9 * Big];
        double[] got = Dsp.WaveletDenoise(x, Wavelet.Haar, 2, 0.0).Samples;
        for (int i = 0; i < 4; i++)
            Assert.Equal(x[i], got[i], 1e-15 * Big);
    }

    [Fact]
    public void ATinyGivenThresholdIsReportedAsGiven()
    {
        // 3 times the smallest subnormal, beside a top near the largest double: scaled down and back it would round
        // to 0
        double tiny = 3 * double.Epsilon;
        Assert.Equal(tiny, Dsp.WaveletDenoise([0.9 * Big, 0.0, 0.5, 0.25], Wavelet.Haar, 1, tiny).Threshold);
    }

    [Fact]
    public void SixLevelsOfAConstantNearTheLargestDouble()
    {
        // a_6 = 8 times the samples: the scaled top needs room below the largest double (ADR 0747)
        // twelve rounded haar steps, six each way
        double[] x = Enumerable.Repeat(-0.9 * Big, 64).ToArray();
        double[] got = Dsp.WaveletDenoise(x, Wavelet.Haar, 6).Samples;
        for (int i = 0; i < 64; i++)
            Assert.Equal(x[i], got[i], 0.9 * Big * 3e-15);
    }

    [Fact]
    public void TwentyLevelsOfAConstantNearTheLargestDouble()
    {
        // a_20 = 2^10 times the samples: fits below the largest double only with the top at 2^960 (a top at
        // 2^1014 or above overflows); forty rounded haar steps (ADR 0749)
        double[] x = Enumerable.Repeat(-0.9 * Big, 1 << 20).ToArray();
        double[] got = Dsp.WaveletDenoise(x, Wavelet.Haar, 20).Samples;
        for (int i = 0; i < x.Length; i++)
            Assert.Equal(x[i], got[i], 0.9 * Big * 1e-14);
    }

    [Fact]
    public void ASample2ToThe1981BelowTheTopKeepsItsDigits()
    {
        // scaled to a top in [2^960, 2^961), 1.3 2^-959 lands at 1.3 2^-1021, still normal; a top scaled to
        // 2^900 would make it subnormal (ADRs 0747, 0749)
        double[] x = [Math.ScaleB(1.0, 1022), Math.ScaleB(1.0, 1022), 0.0, 1.3 * Math.ScaleB(1.0, -959)];
        double[] got = Dsp.WaveletDenoise(x, Wavelet.Haar, 1, 0).Samples;
        for (int i = 0; i < 4; i++)
            Assert.Equal(x[i], got[i], Math.Abs(x[i]) * 1e-15);
    }

    [Fact]
    public void AGivenThresholdPastTheDoublesWhenScaled()
    {
        // subnormal samples scale up by about 2^2000: a threshold of 1 scales past the doubles, is taken as
        // infinite and removes every detail, and is reported as given (ADR 0749)
        var r = Dsp.WaveletDenoise([3e-320, 1e-320, 0.0, 2e-320], Wavelet.Haar, 1, 1.0);
        Assert.Equal([2e-320, 2e-320, 1e-320, 1e-320], r.Samples);
        Assert.Equal(1.0, r.Threshold);
    }

    [Fact]
    public void TheScaleIsNotTakenWithoutTheLastSample()
    {
        double[] x = [1.0, 2.0, 0.0, 0.9 * Big];
        double[] got = Dsp.WaveletDenoise(x, Wavelet.Haar, 1, 0).Samples;
        for (int i = 0; i < 4; i++)
            Assert.Equal(x[i], got[i], Math.Abs(x[i]) * 1e-15);
    }
    private static double[] Roll(double[] x, int k)
    {
        double[] y = new double[x.Length];
        for (int i = 0; i < x.Length; i++)
            y[(i + k) % x.Length] = x[i];
        return y;
    }

    [Theory]
    [InlineData(Wavelet.Haar, 3, ThresholdMode.Soft)]
    [InlineData(Wavelet.Db2, 2, ThresholdMode.Hard)]
    [InlineData(Wavelet.Db6, 3, ThresholdMode.Soft)]
    public void StationaryIsCycleSpinning(Wavelet wavelet, int levels, ThresholdMode mode)
    {
        // Coifman and Donoho: the average over all 2^levels rotations of the decimated denoiser,
        // each rotated back, at one given threshold
        double[] x = Noisy();
        int shifts = 1 << levels;
        double[] want = new double[x.Length];
        for (int k = 0; k < shifts; k++)
        {
            double[] r = Roll(Dsp.WaveletDenoise(Roll(x, k), wavelet, levels, 0.15, mode).Samples, x.Length - k);
            for (int i = 0; i < want.Length; i++)
                want[i] += r[i] / shifts;
        }
        double[] got = Dsp.WaveletDenoise(x, wavelet, levels, 0.15, mode, stationary: true).Samples;
        for (int i = 0; i < want.Length; i++)
            Assert.True(Math.Abs(got[i] - want[i]) <= 1e-14, $"[{i}] {got[i]} != {want[i]}");
    }

    [Theory]
    [InlineData(Wavelet.Haar)]
    [InlineData(Wavelet.Db10)]
    public void StationaryIsShiftInvariant(Wavelet wavelet)
    {
        // the decimated denoiser's result moves with an odd shift; the stationary one's exactly
        double[] x = Noisy();
        WaveletDenoise r = Dsp.WaveletDenoise(x, wavelet, 2, stationary: true);
        WaveletDenoise s = Dsp.WaveletDenoise(Roll(x, 3), wavelet, 2, stationary: true);
        Assert.Equal(Roll(r.Samples, 3), s.Samples);
        Assert.Equal(r.Noise, s.Noise);
        Assert.Equal(r.Threshold, s.Threshold);
        double[] d = Roll(Dsp.WaveletDenoise(x, wavelet, 2).Samples, 3);
        double[] e = Dsp.WaveletDenoise(Roll(x, 3), wavelet, 2).Samples;
        Assert.True(d.Zip(e, (u, v) => Math.Abs(u - v)).Max() > 1e-3);
    }

    [Fact]
    public void StationaryNoiseAndThresholdFromEveryFinestDetail()
    {
        double[] x = Noisy();
        double[][] c = Dsp.Swt(x, Wavelet.Db2, 1);
        double noise = Kappa * Median(c[1]);
        WaveletDenoise r = Dsp.WaveletDenoise(x, Wavelet.Db2, 1, stationary: true);
        Assert.Equal(noise, r.Noise, 1e-15);
        Assert.Equal(noise * Math.Sqrt(2 * Math.Log(64)), r.Threshold, 1e-15);
    }

    [Fact]
    public void StationaryFollowsTheSwtRules()
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WaveletDenoise([1.0, 2.0, 3.0, 4.0, 5.0, 6.0], Wavelet.Haar, 2, stationary: true));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WaveletDenoise(Noisy(), Wavelet.Haar, 2, mode: (ThresholdMode)7, stationary: true));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WaveletDenoise(Noisy(), (Wavelet)10, 2, stationary: true));
    }

    // two-dimensional denoising (ADR 0763): a disk plus a fixed ripple
    private static double[][] Noisy2(int n = 32) =>
        [.. Enumerable.Range(0, n).Select(r => Enumerable.Range(0, n).Select(c =>
            (((r - 13) * (r - 13)) + ((c - 18) * (c - 18)) < 60 ? 2.0 : 0.0) + (0.1 * Math.Sin((1.7 * r * r) + (2.3 * c)))).ToArray())];

    private static double[][] Roll2(double[][] m, int dr, int dc)
    {
        int rows = m.Length, cols = m[0].Length;
        return [.. Enumerable.Range(0, rows).Select(r => Enumerable.Range(0, cols).Select(c =>
            m[(((r - dr) % rows) + rows) % rows][(((c - dc) % cols) + cols) % cols]).ToArray())];
    }

    private static double[][][] Shrink2(double[][][] ms, double lam, ThresholdMode mode) =>
        [.. ms.Select(m => m.Select(row => Shrink(row, lam, mode)).ToArray())];

    [Theory]
    [InlineData(Wavelet.Haar, ThresholdMode.Soft, false)]
    [InlineData(Wavelet.Db2, ThresholdMode.Hard, false)]
    [InlineData(Wavelet.Db5, ThresholdMode.Soft, false)]
    [InlineData(Wavelet.Haar, ThresholdMode.Soft, true)]
    [InlineData(Wavelet.Db2, ThresholdMode.Hard, true)]
    [InlineData(Wavelet.Db5, ThresholdMode.Soft, true)]
    public void TwoDimensionalIsTheTransformShrunkAndInverted(Wavelet wavelet, ThresholdMode mode, bool stationary)
    {
        double[][] x = Noisy2();
        WaveletDenoise2 r = Dsp.WaveletDenoise2(x, wavelet, 3, mode: mode, stationary: stationary);
        double[][] a;
        double[][][] h, v, d;
        if (stationary)
        {
            Swt2 w = Dsp.Swt2(x, wavelet, 3);
            (a, h, v, d) = (w.Approximation, w.Horizontal, w.Vertical, w.Diagonal);
        }
        else
        {
            Dwt2Multilevel w = Dsp.Dwt2Multilevel(x, wavelet, 3);
            (a, h, v, d) = (w.Approximation, w.Horizontal, w.Vertical, w.Diagonal);
        }
        Assert.Equal(Kappa * Median([.. d[^1].SelectMany(row => row)]), r.Noise);
        Assert.Equal(r.Noise * Math.Sqrt(2 * Math.Log(32 * 32)), r.Threshold);
        (h, v, d) = (Shrink2(h, r.Threshold, mode), Shrink2(v, r.Threshold, mode), Shrink2(d, r.Threshold, mode));
        double[][] want = stationary ? Dsp.Iswt2(a, h, v, d, wavelet) : Dsp.Idwt2Multilevel(a, h, v, d, wavelet);
        for (int i = 0; i < 32; i++)
        {
            for (int j = 0; j < 32; j++)
                Assert.True(Math.Abs(r.Samples[i][j] - want[i][j]) <= 1e-15, $"{i},{j}");
        }
    }

    [Fact]
    public void TwoDimensionalNoiseIsTakenFromTheDiagonalOnly()
    {
        // stripes along the rows put large values in one detail orientation and none in the diagonal
        double[][] x = [.. Enumerable.Range(0, 16).Select(r => Enumerable.Range(0, 16).Select(c =>
            (c % 2 == 1 ? 1.0 : -1.0) + (r == c ? 0.01 : 0.0)).ToArray())];
        Dwt2Multilevel w = Dsp.Dwt2Multilevel(x, Wavelet.Haar, 1);
        WaveletDenoise2 r = Dsp.WaveletDenoise2(x, Wavelet.Haar, 1);
        Assert.Equal(Kappa * Median([.. w.Diagonal[0].SelectMany(row => row)]), r.Noise);
        Assert.True(r.Noise < 0.1);
        Assert.True(Median([.. w.Vertical[0].SelectMany(row => row)]) > 0.1);
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void TwoDimensionalZeroAndHugeThresholds(bool stationary)
    {
        double[][] x = Noisy2();
        WaveletDenoise2 r = Dsp.WaveletDenoise2(x, Wavelet.Db3, 2, threshold: 0, stationary: stationary);
        Assert.Equal(0.0, r.Threshold);
        for (int i = 0; i < 32; i++)
        {
            for (int j = 0; j < 32; j++)
                Assert.True(Math.Abs(r.Samples[i][j] - x[i][j]) <= 1e-14);
        }
        r = Dsp.WaveletDenoise2(x, Wavelet.Haar, 2, threshold: 1e6, stationary: stationary);
        Assert.Equal(1e6, r.Threshold);
        if (!stationary)
        {
            // each 4 by 4 block its mean
            for (int i = 0; i < 32; i++)
            {
                for (int j = 0; j < 32; j++)
                {
                    double mean = 0;
                    for (int p = 0; p < 4; p++)
                    {
                        for (int q = 0; q < 4; q++)
                            mean += x[(i / 4 * 4) + p][(j / 4 * 4) + q] / 16;
                    }
                    Assert.True(Math.Abs(r.Samples[i][j] - mean) <= 1e-14);
                }
            }
        }
    }

    [Theory]
    [InlineData(Wavelet.Haar, 2)]
    [InlineData(Wavelet.Db2, 2)]
    [InlineData(Wavelet.Db4, 3)]
    public void TwoDimensionalStationaryIsCycleSpinning(Wavelet wavelet, int levels)
    {
        // the average over all 4^levels shifts of rows and columns of the decimated denoiser
        int k = 1 << levels;
        double[][] x = Noisy2(16);
        double[,] want = new double[16, 16];
        for (int i = 0; i < k; i++)
        {
            for (int j = 0; j < k; j++)
            {
                double[][] y = Roll2(Dsp.WaveletDenoise2(Roll2(x, i, j), wavelet, levels, threshold: 0.2).Samples, -i, -j);
                for (int p = 0; p < 16; p++)
                {
                    for (int q = 0; q < 16; q++)
                        want[p, q] += y[p][q] / (k * k);
                }
            }
        }
        double[][] got = Dsp.WaveletDenoise2(x, wavelet, levels, threshold: 0.2, stationary: true).Samples;
        for (int p = 0; p < 16; p++)
        {
            for (int q = 0; q < 16; q++)
                Assert.True(Math.Abs(got[p][q] - want[p, q]) <= 1e-14, $"{p},{q}");
        }
    }

    [Theory]
    [InlineData(Wavelet.Haar)]
    [InlineData(Wavelet.Db2)]
    [InlineData(Wavelet.Db7)]
    public void TwoDimensionalStationaryIsShiftInvariant(Wavelet wavelet)
    {
        double[][] x = Noisy2();
        WaveletDenoise2 r = Dsp.WaveletDenoise2(x, wavelet, 2, stationary: true);
        WaveletDenoise2 s = Dsp.WaveletDenoise2(Roll2(x, 3, 5), wavelet, 2, stationary: true);
        Assert.Equal(Roll2(r.Samples, 3, 5), s.Samples);
        Assert.Equal(r.Noise, s.Noise);
        Assert.Equal(r.Threshold, s.Threshold);
        double[][] d = Roll2(Dsp.WaveletDenoise2(x, wavelet, 2).Samples, 3, 5);
        double[][] e = Dsp.WaveletDenoise2(Roll2(x, 3, 5), wavelet, 2).Samples;
        Assert.True(d.Zip(e).Max(t => t.First.Zip(t.Second).Max(u => Math.Abs(u.First - u.Second))) > 1e-3);
    }

    [Theory]
    [InlineData(-600, false)]
    [InlineData(0, true)]
    [InlineData(600, false)]
    [InlineData(1000, true)]
    public void TwoDimensionalAPowerOfTwoScalesExactly(int k, bool stationary)
    {
        double[][] x = Noisy2(8);
        WaveletDenoise2 r = Dsp.WaveletDenoise2(x, Wavelet.Db2, 2, stationary: stationary);
        WaveletDenoise2 s = Dsp.WaveletDenoise2([.. x.Select(row => row.Select(v => Math.ScaleB(v, k)).ToArray())],
            Wavelet.Db2, 2, stationary: stationary);
        Assert.Equal(r.Samples.Select(row => row.Select(v => Math.ScaleB(v, k)).ToArray()).ToArray(), s.Samples);
        Assert.Equal(Math.ScaleB(r.Noise, k), s.Noise);
        Assert.Equal(Math.ScaleB(r.Threshold, k), s.Threshold);
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void TwoDimensionalNearTheLargestDouble(bool stationary)
    {
        foreach (double v in new[] { 0.9 * Big, -0.9 * Big })
        {
            double[][] x = [.. Enumerable.Range(0, 16).Select(_ => Enumerable.Repeat(v, 16).ToArray())];
            WaveletDenoise2 r = Dsp.WaveletDenoise2(x, Wavelet.Haar, 4, stationary: stationary);
            Assert.All(r.Samples.SelectMany(row => row), y => Assert.True(Math.Abs(y - v) <= 3e-15 * Math.Abs(v)));
            Assert.Equal(0.0, r.Noise);
            Assert.Equal(0.0, r.Threshold);
        }
        double[][] checker = [.. Enumerable.Range(0, 4).Select(i => Enumerable.Range(0, 4).Select(j =>
            ((i + j) % 2 == 0 ? 0.6 : -0.6) * Big).ToArray())];
        WaveletDenoise2 c = Dsp.WaveletDenoise2(checker, Wavelet.Haar, 1, stationary: stationary);
        Assert.Equal(double.PositiveInfinity, c.Noise);
        Assert.Equal(double.PositiveInfinity, c.Threshold);
        Assert.All(c.Samples.SelectMany(row => row), y => Assert.Equal(0.0, y));
    }

    [Fact]
    public void TwoDimensionalANegativeZeroThresholdIsReportedAsZero()
    {
        WaveletDenoise2 r = Dsp.WaveletDenoise2(Noisy2(), Wavelet.Haar, 1, threshold: -0.0);
        Assert.False(double.IsNegative(r.Threshold));
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void TwoDimensionalRejectsBadArguments(bool stationary)
    {
        double[][] x = Noisy2();
        WaveletDenoise2 Call(IReadOnlyList<double[]> m, int levels = 2, double? threshold = null,
            ThresholdMode mode = ThresholdMode.Soft, Wavelet wavelet = Wavelet.Haar) =>
            Dsp.WaveletDenoise2(m, wavelet, levels, threshold, mode, stationary);
        Assert.ThrowsAny<ArgumentException>(() => Call(x, mode: (ThresholdMode)7));
        foreach (double bad in new[] { -0.1, double.PositiveInfinity, double.NaN, double.NegativeInfinity })
            Assert.ThrowsAny<ArgumentException>(() => Call(x, threshold: bad));
        Assert.Contains("divisible", Assert.ThrowsAny<ArgumentException>(
            () => Call([.. x.Take(4).Select(row => row[..6])])).Message, StringComparison.Ordinal);
        Assert.Contains("divisible", Assert.ThrowsAny<ArgumentException>(
            () => Call([.. x.Take(6).Select(row => row[..8])])).Message, StringComparison.Ordinal);
        Assert.ThrowsAny<ArgumentException>(() => Call(x, levels: 0));
        Assert.ThrowsAny<ArgumentException>(() => Call(x, levels: -1));
        Assert.ThrowsAny<ArgumentException>(() => Call([], levels: 1));
        Assert.ThrowsAny<ArgumentException>(() => Call([[1.0, 2.0], [3.0]], levels: 1));
        Assert.ThrowsAny<ArgumentException>(() => Call([[1.0, double.NaN], [3.0, 4.0]], levels: 1));
        Assert.ThrowsAny<ArgumentException>(() => Call(null!, levels: 1));
        Assert.ThrowsAny<ArgumentException>(() => Call(x, wavelet: (Wavelet)10));
    }
}
