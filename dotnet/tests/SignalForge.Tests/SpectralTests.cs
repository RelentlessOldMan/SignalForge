using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

public class SpectralTests
{
    private static Complex[] DirectDft(Complex[] x)
    {
        int n = x.Length;
        var y = new Complex[n];
        for (int k = 0; k < n; k++)
            for (int t = 0; t < n; t++)
                y[k] += x[t] * Complex.FromPolarCoordinates(1, -2 * Math.PI * ((long)k * t % n) / n);
        return y;
    }

    private static Complex[] RandomComplex(int n, int seed)
    {
        var rng = new Random(seed);
        return Enumerable.Range(0, n).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5)).ToArray();
    }

    private static double MaxError(Complex[] a, Complex[] b) => a.Zip(b, (x, y) => Complex.Abs(x - y)).Max();

    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(9)]
    [InlineData(12)]
    [InlineData(15)]
    [InlineData(30)]
    public void ConstantsCancelAtLengthsThatAreNotAPowerOf2(int n)
    {
        // as in NumPy, every bin but DC is exactly 0 (ADR 1013)
        foreach (Complex c in new Complex[] { 1, Complex.ImaginaryOne, -2 })
        {
            var want = new Complex[n];
            want[0] = c * n;
            Assert.Equal(want, Spectral.Fft(Enumerable.Repeat(c, n).ToArray()));
        }
    }

    [Fact]
    public void CoherenceAtAZeroBinOfThreePoints()
    {
        // X = [3, 0, 0] makes Sxx = 0 at bin 1, so the coherence there is 0/0 (ADR 1013)
        Coherence c = Spectral.Coherence([1.0, 1, 1, 1], [1.0, 0, 0, 1], 2, nperseg: 3, noverlap: 0, window: WindowType.Rectangular);
        Assert.Equal(1, c.Values[0], 1e-15);
        Assert.True(double.IsNaN(c.Values[1]));
    }

    [Fact]
    public void TwiddlesAtQuarterTurnsAreExact()
    {
        // j^n over 4 points is 4 at bin 1 and exactly 0 elsewhere, as in NumPy: the twiddle at −π/2
        // is −j exactly (ADR 1011)
        Complex j = Complex.ImaginaryOne;
        Assert.Equal([0, 4, 0, 0], Spectral.Fft([1, j, -1, -j]));
        // an exact 0 stays 0 under a scale that makes the other bins infinite
        Complex[] x = [1e300, 1e300 * j, -1e300, -1e300 * j];
        Assert.Equal([0, 0, 0, double.PositiveInfinity], Spectral.WelchPsd(x, 4, nperseg: 4, window: WindowType.Rectangular).Psd);
        // at the odd eighth turns both parts are √(1/2), correctly rounded, as in NumPy
        double h = Math.Sqrt(0.5);
        Complex[] y = Spectral.Fft([0, 1, 0, 0, 0, 0, 0, 0]);
        Assert.Equal([new(h, -h), new(-h, -h), new(-h, h), new(h, h)], [y[1], y[3], y[5], y[7]]);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(8)]
    [InlineData(1009)]
    public void FftNearTheTopOfTheDoubles(int n)
    {
        // by hand: an impulse transforms to itself in every bin, a constant inverts to an impulse;
        // no sum on the way may overflow where the result does not (ADR 1010)
        var x = new Complex[n];
        x[0] = 1.5e308;
        foreach (Complex v in Spectral.Fft(x))
            Assert.True(Complex.Abs(v - 1.5e308) <= 1e296, $"{v}");
        var c = Enumerable.Repeat(new Complex(1e308, 0), n).ToArray();
        var y = Spectral.Ifft(c);
        for (int i = 0; i < n; i++)
            Assert.True(Complex.Abs(y[i] - (i == 0 ? 1e308 : 0)) <= 1e296, $"{i}: {y[i]}");
        // and at the bottom: the smallest impulse is the smallest double in every bin
        x[0] = double.Epsilon;
        Assert.All(Spectral.Fft(x), v => Assert.Equal(new Complex(double.Epsilon, 0), v));
    }

    [Fact]
    public void WignerVilleNearTheTopOfTheDoubles()
    {
        // by hand for x = 1e154 (1, 0.2, 0.3): row 0 is x0², row 1 x1² + 2 x0 x2 cos(2πk/3),
        // row 2 x2², every product and sum a double (ADR 1010)
        double[][] w = Spectral.WignerVille([1e154, 2e153, 3e153]);
        double[][] expected = [[1e308, 1e308, 1e308], [6.4e307, -2.6e307, -2.6e307], [9e306, 9e306, 9e306]];
        for (int n = 0; n < 3; n++)
        {
            for (int k = 0; k < 3; k++)
                Assert.True(Math.Abs(w[n][k] - expected[n][k]) <= 1e-12 * Math.Abs(expected[n][k]), $"{n},{k}: {w[n][k]}");
        }
        // 1e154 (1, 1/√2, 1): row 1 is 5e307 + 2e308 cos(2πk/3), past the doubles at bin 0
        // alone; its two lag terms summed first make the other bins infinite too
        w = Spectral.WignerVille([1e154, 1e154 / Math.Sqrt(2), 1e154]);
        expected = [[1e308, 1e308, 1e308], [double.PositiveInfinity, -5e307, -5e307], [1e308, 1e308, 1e308]];
        for (int n = 0; n < 3; n++)
        {
            for (int k = 0; k < 3; k++)
            {
                if (double.IsInfinity(expected[n][k]))
                    Assert.Equal(expected[n][k], w[n][k]);
                else
                    Assert.True(Math.Abs(w[n][k] - expected[n][k]) <= 1e-12 * Math.Abs(expected[n][k]), $"{n},{k}: {w[n][k]}");
            }
        }
    }

    [Fact]
    public void FftMatchesDirectDftForEveryLengthUpTo40()
    {
        for (int n = 1; n <= 40; n++)
        {
            var x = RandomComplex(n, n);
            Assert.True(MaxError(Spectral.Fft(x), DirectDft(x)) < 1e-12, $"n = {n}");
            Assert.True(MaxError(Spectral.Ifft(Spectral.Fft(x)), x) < 1e-13, $"n = {n}");
        }
    }

    [Theory]
    [InlineData(1009)] // prime: Bluestein
    [InlineData(4096)] // power of two: radix-2
    [InlineData(1000)]
    public void FftStaysAccurateAtLargerLengths(int n)
    {
        var x = RandomComplex(n, 7);
        Assert.True(MaxError(Spectral.Fft(x), DirectDft(x)) < 1e-10);
    }

    [Fact]
    public void FftOfRealSamplesMatchesDirectDft()
    {
        double[] r = [0.5, -1, 2, 3.25, 0];
        Assert.True(MaxError(Spectral.Fft(r), DirectDft(r.Select(v => new Complex(v, 0)).ToArray())) < 1e-13);
    }

    [Fact]
    public void PeriodicWindowIsTruncatedSymmetricWindowOneLonger()
    {
        foreach (var t in new[] { WindowType.Hann, WindowType.BlackmanHarris, WindowType.Flattop })
        {
            var p = Spectral.Window(t, 8);
            var s = Spectral.Window(t, 9, symmetric: true);
            for (int i = 0; i < 8; i++)
                Assert.Equal(s[i], p[i], 1e-15);
        }
        var kp = Spectral.Window(WindowType.Kaiser, 8, beta: 5);
        var ks = Spectral.Window(WindowType.Kaiser, 9, symmetric: true, beta: 5);
        for (int i = 0; i < 8; i++)
            Assert.Equal(ks[i], kp[i], 1e-15);
    }

    [Fact]
    public void KaiserIsSymmetricWithUnitPeak()
    {
        var w = Spectral.Window(WindowType.Kaiser, 11, symmetric: true, beta: 8.6);
        Assert.Equal(1.0, w[5], 1e-15);
        for (int i = 0; i < 11; i++)
            Assert.Equal(w[i], w[10 - i], 1e-15);
        // The end values are 1/I0(beta); I0(8.6) = 750.4611595631661 (power series, 80 terms;
        // NumPy's np.i0, a Chebyshev fit, gives 750.4611595631659).
        Assert.Equal(1 / 750.4611595631661, w[0], 1e-15);
    }

    [Fact]
    public void FlattopReadsToneAmplitudeBetweenBins()
    {
        const int n = 256;
        var x = Waveforms.Tone(n, n, 40.5);
        var w = Spectral.Window(WindowType.Flattop, n);
        var y = Spectral.Fft(x.Select((v, i) => v * w[i]).ToArray());
        double peak = y.Max(Complex.Abs) / (n * Spectral.WindowStats(w).CoherentGain);
        Assert.Equal(1.0, peak, 0.002);
    }

    [Fact]
    public void PsdOfNoiseIntegratesToMeanPower()
    {
        var rng = new Random(1);
        double Gauss() => Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());
        var x = Enumerable.Range(0, 1 << 16).Select(_ => new Complex(Gauss(), Gauss())).ToArray();
        var p = Spectral.WelchPsd(x, 1e6, nperseg: 1024);
        double mean = x.Average(v => v.Real * v.Real + v.Imaginary * v.Imaginary);
        Assert.Equal(1.0, p.Psd.Sum() * p.BinWidth / mean, 0.02);
        Assert.Equal((x.Length - 1024) / 512 + 1, p.NumSegments);
        Assert.Equal(1.5 * 1e6 / 1024, p.EnbwHz, 1e-9);
    }

    [Fact]
    public void OneSidedAndTwoSidedAgreeForRealInput()
    {
        var rng = new Random(2);
        var x = Enumerable.Range(0, 4096).Select(_ => rng.NextDouble() - 0.5).ToArray();
        var one = Spectral.WelchPsd(x, 100, nperseg: 256);
        var two = Spectral.WelchPsd(x, 100, nperseg: 256, oneSided: false);
        Assert.Equal(two.Psd.Sum(), one.Psd.Sum(), 1e-12 * two.Psd.Sum());
        Assert.Equal(129, one.Psd.Length);
        Assert.Equal(256, two.Psd.Length);
    }

    [Fact]
    public void ObwAndChannelPowerOfAFlatBand()
    {
        var f = Spectral.FftFrequencies(1000, 100, shifted: true);
        var psd = f.Select(v => Math.Abs(Math.Abs(v) - 10) < 1e-9 ? 0.5 : Math.Abs(v) < 10 ? 1.0 : 0.0).ToArray();
        var obw = Spectral.OccupiedBandwidth(f, psd);
        Assert.Equal(19.8, obw.Bandwidth, 1e-9);
        Assert.Equal(-9.9, obw.Lower, 1e-9);
        Assert.Equal(20.0, Spectral.ChannelPower(f, psd, -10.05, 10.05), 1e-9);
    }

    [Fact]
    public void RejectsBadArguments()
    {
        Assert.Throws<ArgumentException>(() => Spectral.Fft(ReadOnlySpan<Complex>.Empty));
        Assert.Throws<ArgumentOutOfRangeException>(() => Spectral.FftFrequencies(0, 1));
        Assert.Throws<ArgumentException>(() => Spectral.Window(WindowType.Kaiser, 4));
        Assert.Throws<ArgumentException>(() => Spectral.Window((WindowType)99, 4));
        Assert.Throws<ArgumentException>(() => Spectral.WelchPsd(new double[3], 1, nperseg: 4));
        Assert.Throws<ArgumentException>(() => Spectral.OccupiedBandwidth([0.0, 1.0], [1.0, 1.0], 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => Spectral.FftFrequencies(4, double.PositiveInfinity));
        Assert.Throws<ArgumentOutOfRangeException>(() => Spectral.FftFrequencies(4, double.NaN));
        Assert.Throws<ArgumentException>(() => Spectral.ChannelPower([0.0, double.NaN], [1.0, 1.0], 0, 1));
        Assert.Throws<ArgumentException>(() =>
            Spectral.OccupiedBandwidth([0.0, 1.0, 2.0], [1.0, 1.0, 1.0], span: (0.5, 2.0)));
    }

    [Fact]
    public void OneSidedSpanCountsDcAndNyquistInFull()
    {
        var x = Enumerable.Range(0, 64)
            .Select(n => 1 + Math.Cos(2 * Math.PI * n * 8 / 64) + 0.5 * Math.Cos(Math.PI * n)).ToArray();
        var p = Spectral.WelchPsd(x, 64, window: WindowType.Rectangular);
        Assert.Equal((0.0, 32.0), p.Span);
        double meanPower = x.Average(v => v * v);
        Assert.Equal(meanPower, Spectral.ChannelPower(p.Frequencies, p.Psd, 0, 32, p.Span), 1e-12 * meanPower);
        Assert.True(Spectral.ChannelPower(p.Frequencies, p.Psd, 0, 32) < meanPower);
        var obw = Spectral.OccupiedBandwidth(p.Frequencies, p.Psd, 1.0, p.Span);
        Assert.Equal((0.0, 32.0), (obw.Lower, obw.Upper));
    }

    [Fact]
    public void TwoSidedPsdHasNoSpan() =>
        Assert.Null(Spectral.WelchPsd(new Complex[8], 8).Span);

    [Fact]
    public void KaiserBetaLimit()
    {
        var w = Spectral.Window(WindowType.Kaiser, 9, symmetric: true, beta: Spectral.KaiserMaxBeta);
        Assert.All(w, v => Assert.True(double.IsFinite(v)));
        Assert.Equal(1.0, w[4]);
        foreach (double beta in new[] { Math.BitIncrement(Spectral.KaiserMaxBeta), double.PositiveInfinity, double.NaN, -1 })
            Assert.Throws<ArgumentException>(() => Spectral.Window(WindowType.Kaiser, 9, beta: beta));
    }

    [Fact]
    public void WelchPassesBetaToKaiser()
    {
        var x = Enumerable.Range(0, 16).Select(i => (double)i).ToArray();
        var p = Spectral.WelchPsd(x, 1, window: WindowType.Kaiser, beta: 6);
        var w = Spectral.Window(WindowType.Kaiser, 16, beta: 6);
        Assert.Equal(Spectral.WindowStats(w).EnbwBins / 16, p.EnbwHz, 1e-14);
    }

    [Theory]
    [InlineData(false, 16, null, WindowType.Hann)]
    [InlineData(false, 15, 3, WindowType.Blackman)]
    [InlineData(true, 16, 0, WindowType.Kaiser)]
    [InlineData(true, 9, 8, WindowType.Hann)]
    public void SpectrogramRowsAverageToWelch(bool complexInput, int nperseg, int? noverlap, WindowType window)
    {
        var rng = new Random(nperseg);
        double[] re = [.. Enumerable.Range(0, 200).Select(_ => rng.NextDouble() - 0.5)];
        double? beta = window == WindowType.Kaiser ? 6.0 : null;
        Spectrogram s;
        SpectralDensity w;
        if (complexInput)
        {
            Complex[] z = [.. re.Select(v => new Complex(v, rng.NextDouble() - 0.5))];
            (s, w) = (Spectral.Spectrogram(z, 1e3, nperseg, noverlap, window, beta), Spectral.WelchPsd(z, 1e3, nperseg, noverlap, window, beta));
        }
        else
            (s, w) = (Spectral.Spectrogram(re, 1e3, nperseg, noverlap, window, beta: beta), Spectral.WelchPsd(re, 1e3, nperseg, noverlap, window, beta: beta));
        Assert.Equal(w.NumSegments, s.Psd.Length);
        Assert.All(s.Psd, row => Assert.Equal(w.Frequencies.Length, row.Length));
        for (int k = 0; k < w.Psd.Length; k++)
        {
            double mean = s.Psd.Average(row => row[k]);
            Assert.True(Math.Abs(mean - w.Psd[k]) <= 1e-12 * w.Psd[k], $"bin {k}: {mean} vs {w.Psd[k]}");
        }
        Assert.Equal(w.Frequencies, s.Frequencies);
        Assert.Equal((w.OneSided, w.BinWidth, w.EnbwHz, w.Span), (s.OneSided, s.BinWidth, s.EnbwHz, s.Span));
        int step = nperseg - (noverlap ?? nperseg / 2);
        Assert.Equal([.. Enumerable.Range(0, s.NumSegments).Select(i => (i * step + nperseg / 2.0) / 1e3)], s.Times);
    }

    [Fact]
    public void SpectrogramTracksAFrequencyStep()
    {
        double[] x = [.. Enumerable.Range(0, 1024).Select(n => Math.Cos(2 * Math.PI * (n < 512 ? 125 : 250) * n / 1000.0))];
        var s = Spectral.Spectrogram(x, 1000, 64, noverlap: 0);
        double[] peaks = [.. s.Psd.Select(row => s.Frequencies[Array.IndexOf(row, row.Max())])];
        Assert.All(peaks[..8], f => Assert.Equal(125, f));
        Assert.All(peaks[8..], f => Assert.Equal(250, f));
    }

    [Fact]
    public void AcprOfOnBinTones()
    {
        // Unit tone at 8 Hz, 0.1 at -2 Hz and 0.01 at 18 Hz: -20 and -40 dBc at offset 10.
        var x = Enumerable.Range(0, 64).Select(n =>
            Complex.FromPolarCoordinates(1, 2 * Math.PI * 8 * n / 64)
            + Complex.FromPolarCoordinates(0.1, 2 * Math.PI * -2 * n / 64)
            + Complex.FromPolarCoordinates(0.01, 2 * Math.PI * 18 * n / 64)).ToArray();
        var p = Spectral.WelchPsd(x, 64, window: WindowType.Rectangular);
        var r = Spectral.Acpr(p.Frequencies, p.Psd, 8, 4, [10.0, 20.0]);
        Assert.Equal(1.0, r.MainPower, 1e-12);
        Assert.Equal(-20.0, r.LowerDbc[0], 1e-9);
        Assert.Equal(-40.0, r.UpperDbc[0], 1e-9);
        Assert.Equal(0.0, r.LowerPower[1], 1e-20);
        Assert.Equal(0.0, r.UpperPower[1], 1e-20);
        Assert.Equal(Spectral.ChannelPower(p.Frequencies, p.Psd, -4, 0), r.LowerPower[0], 1e-15);
    }

    [Fact]
    public void AcprOfFlatNoiseIsTheBandwidthRatio()
    {
        double[] f = [.. Enumerable.Range(-50, 100).Select(k => (double)k)];
        var r = Spectral.Acpr(f, [.. Enumerable.Repeat(2.0, 100)], 0, 10, [20.0], adjacentBandwidth: 5);
        Assert.Equal(20.0, r.MainPower, 1e-12);
        Assert.Equal(10 * Math.Log10(0.5), r.LowerDbc[0], 1e-12);
        Assert.Equal(10 * Math.Log10(0.5), r.UpperDbc[0], 1e-12);
    }

    [Theory]
    [InlineData(0.0, 10.0, 60.0, null)]
    [InlineData(0.0, 10.0, -10.0, null)]
    [InlineData(0.0, double.PositiveInfinity, 10.0, null)]
    [InlineData(0.0, 10.0, 10.0, 0.0)]
    [InlineData(double.NaN, 10.0, 10.0, null)]
    [InlineData(45.0, 1.0, 1.0, null)]
    public void AcprRejectsBadArguments(double center, double bandwidth, double offset, double? adjacent)
    {
        double[] f = [.. Enumerable.Range(-50, 100).Select(k => (double)k)];
        double[] psd = [.. f.Select(v => v < 40 ? 1.0 : 0.0)];
        Assert.ThrowsAny<ArgumentException>(() => Spectral.Acpr(f, psd, center, bandwidth, [offset], adjacent));
        Assert.Throws<ArgumentException>(() => Spectral.Acpr(f, psd, 0, 10, ReadOnlySpan<double>.Empty));
    }

    [Fact]
    public void SpectralMeasurementsRejectOverflowAndDegenerateBins()
    {
        Assert.Throws<ArgumentException>(() => Spectral.OccupiedBandwidth([0.0, 1], [1e308, 1e308]));
        Assert.Throws<ArgumentException>(() => Spectral.ChannelPower([0.0, 1, 2], [1e308, 1e308, 1e308], 0, 1));
        Assert.Throws<ArgumentException>(() => Spectral.OccupiedBandwidth([-1e308, 1e308], [1.0, 1]));
        Assert.Throws<ArgumentException>(() => Spectral.OccupiedBandwidth([1e16, 1e16 + 2, 1e16 + 4], [1.0, 1, 1]));
    }

    [Fact]
    public void AcprChannelOnTheEdgeAfterRounding()
    {
        double[] f = [0, 1, 2, 3, 4, 5, 6, 7, 8], p = [1, 1, 1, 1, 1, 1, 1, 1, 1];
        Assert.Equal(0.8, Spectral.Acpr(f, p, 0.3, 0.4, [0.1], span: (0, 8)).LowerPower[0], 1e-12);
    }

    [Fact]
    public void AcprTinyRatioDoesNotUnderflow()
    {
        double[] f = [0, 1, 2, 3, 4, 5, 6, 7, 8], p = [1e-200, 1e-200, 1e-200, 1e-200, 1e200, 1e-200, 1e-200, 1e-200, 1e-200];
        Assert.Equal(-4000, Spectral.Acpr(f, p, 4, 1, [2]).LowerDbc[0], 1e-9);
    }

    [Theory]
    [InlineData(-60, -1000)]
    [InlineData(-20, -1015)]
    [InlineData(-200, -900)]
    public void OccupiedBandwidthOnTinyBinsAndATinyPsdScalesExactly(int j, int k)
    {
        // ADR 0813: the bin powers psd·Δ are subnormal or 0; the edges come from scaled ones
        double[] f = [0, 1, 2, 3, 4, 5, 6], p = [0.3, 1.7, 2.9, 0.1, 5.3, 0.0, 1.1];
        var a = Spectral.OccupiedBandwidth(f, p, 0.9);
        var b = Spectral.OccupiedBandwidth([.. f.Select(v => Math.ScaleB(v, j))], [.. p.Select(v => Math.ScaleB(v, k))], 0.9);
        Assert.Equal(Math.ScaleB(a.Lower, j), b.Lower);
        Assert.Equal(Math.ScaleB(a.Upper, j), b.Upper);
    }

    private static readonly double[] ScaledP = [1 + Math.ScaleB(1, -30), 2, 3 + Math.ScaleB(1, -20), 1, 1, 3, 2 + Math.ScaleB(1, -25), 1];
    private static readonly double[] Eight = [0, 1, 2, 3, 4, 5, 6, 7];

    private static double[] Scaled(double[] v, int e) => [.. v.Select(x => Math.ScaleB(x, e))];

    [Theory]
    [InlineData(-60, -960)]
    [InlineData(-60, -1000)]
    [InlineData(-1068, 0)]
    [InlineData(600, 0)]
    [InlineData(300, 700)]
    [InlineData(-10, 1021)]
    public void ChannelPowerAndAcprScaleExactly(int j, int k)
    {
        // ADR 0817: tiny bins on a tiny PSD gave subnormal or zero products power·overlap, wide
        // bins products past the doubles; every power scales by 2^(j + k) exactly, and each dB
        // value to rounding
        double[] f = Scaled(Eight, j), p = Scaled(ScaledP, k);
        double a = Spectral.ChannelPower(Eight, ScaledP, 1.5, 4.25);
        Assert.Equal(Math.ScaleB(a, j + k), Spectral.ChannelPower(f, p, Math.ScaleB(1.5, j), Math.ScaleB(4.25, j)));
        var want = Spectral.Acpr(Eight, ScaledP, 3.5, 2.0, [2.0, 2.5], adjacentBandwidth: 1.5);
        var got = Spectral.Acpr(f, p, Math.ScaleB(3.5, j), Math.ScaleB(2.0, j), Scaled([2.0, 2.5], j),
            adjacentBandwidth: Math.ScaleB(1.5, j));
        Assert.Equal(Math.ScaleB(want.MainPower, j + k), got.MainPower);
        Assert.Equal(Scaled(want.LowerPower, j + k), got.LowerPower);
        Assert.Equal(Scaled(want.UpperPower, j + k), got.UpperPower);
        for (int i = 0; i < 2; i++)
        {
            Assert.Equal(want.LowerDbc[i], got.LowerDbc[i], 1e-12);
            Assert.Equal(want.UpperDbc[i], got.UpperDbc[i], 1e-12);
        }
    }
}
