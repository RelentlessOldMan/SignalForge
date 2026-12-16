using Xunit;

namespace SignalForge.Tests;

/// <summary>A sample rate whose 1/(fs·Σw²) leaves the doubles (ADR 0899).</summary>
public class SpectralRateExponentTests
{
    private static readonly double Tiny = Math.ScaleB(1.0, -1040), Huge = Math.ScaleB(1.0, 1022);
    private static readonly double[] T = [Math.ScaleB(1.0, -100), Math.ScaleB(1.0, -100), 0, 0];
    private static readonly double[] H = [Math.ScaleB(1.0, 500), Math.ScaleB(1.0, 500), 0, 0];

    [Fact]
    public void WelchAndSpectrogram()
    {
        // the scale overflowed to infinity (0·∞, NaN) or 4 fs to infinity (a scale of 0)
        double v = Math.ScaleB(1.0, 840), u = Math.ScaleB(1.0, -22);
        Assert.Equal([v, v, 0.0], Spectral.WelchPsd(T, Tiny, 4, 0, WindowType.Rectangular).Psd);
        Assert.Equal([u, u, 0.0], Spectral.WelchPsd(H, Huge, 4, 0, WindowType.Rectangular).Psd);
        var s = Spectral.Spectrogram(T, Tiny, 4, 0, WindowType.Rectangular);
        Assert.Equal([v, v, 0.0], s.Psd[0]);
        Assert.Equal([double.PositiveInfinity], s.Times);
        Assert.Equal([u, u, 0.0], Spectral.Spectrogram(H, Huge, 4, 0, WindowType.Rectangular).Psd[0]);
    }

    [Fact]
    public void CrossSpectra()
    {
        foreach (var (x, fs, v) in new[] { (T, Tiny, Math.ScaleB(1.0, 840)), (H, Huge, Math.ScaleB(1.0, -22)) })
        {
            var csd = Spectral.CrossSpectralDensity(x, x, fs, 4, 0, WindowType.Rectangular).Csd;
            Assert.Equal([v, v, 0.0], csd.Select(c => c.Real));
            Assert.All(csd, c => Assert.Equal(0.0, c.Imaginary));
            var r = Spectral.CoherentOutputPower(x, x, fs, 4, 0, WindowType.Rectangular);
            Assert.Equal([v, v, 0.0], r.Coherent);
            Assert.Equal([0.0, 0.0, 0.0], r.Noncoherent);
        }
    }

    [Fact]
    public void SubnormalRate()
    {
        // the smallest rate, 2^-1074: 1/(4 fs) = 2^1072, so |X|² = 2^-1100 [4, 2, 0] gives
        // [2^-26, 2^-26, 0]
        double a = Math.ScaleB(1.0, -550), v = Math.ScaleB(1.0, -26);
        Assert.Equal([v, v, 0.0], Spectral.WelchPsd([a, a, 0, 0], double.Epsilon, 4, 0, WindowType.Rectangular).Psd);
    }
    [Fact]
    public void Estimators()
    {
        // ADR 0900: each estimator divided the unit-scaled density by fs itself, infinity at a tiny
        // rate and subnormal at a huge one; the PSD is proportional to the samples squared over the
        // rate, so scaling both by powers of 2 scales it exactly
        double[] x = [.. Enumerable.Range(0, 16).Select(i => Math.Sin(0.7 * i) + (0.3 * Math.Cos(2.1 * i)))];
        Func<double[], double, double[]>[] ests =
        [
            (s, fs) => Spectral.MultitaperPsd(s, fs, 2.0).Psd,
            (s, fs) => Spectral.MultitaperPsd(s, fs, 2.0, adaptive: true).Psd,
            (s, fs) => Spectral.YuleWalkerPsd(s, fs, 3).Psd,
            (s, fs) => Spectral.BurgPsd(s, fs, 3).Psd,
            (s, fs) => Spectral.BlackmanTukeyPsd(s, fs, 4).Psd,
            (s, fs) => Spectral.CovarianceMethodPsd(s, fs, 3).Psd,
        ];
        foreach (var est in ests)
        {
            double[] baseline = est(x, 3.0);
            foreach (var (ks, kf) in new[] { (-540, -1060), (500, 1012) })
            {
                double[] got = est([.. x.Select(v => Math.ScaleB(v, ks))], Math.ScaleB(3.0, kf));
                for (int i = 0; i < got.Length; i++)
                    Assert.Equal(Math.ScaleB(baseline[i], (2 * ks) - kf), got[i], Math.ScaleB(baseline[i], (2 * ks) - kf) * 1e-12);
            }
        }
        double[] ar = Spectral.ArPsd([1.0, -0.6], 0.7, 3.0, 8).Psd;
        foreach (var (ke, kf) in new[] { (-1000, -1060), (1000, 1012) })
        {
            double[] got = Spectral.ArPsd([1.0, -0.6], Math.ScaleB(0.7, ke), Math.ScaleB(3.0, kf), 8).Psd;
            for (int i = 0; i < got.Length; i++)
                Assert.Equal(Math.ScaleB(ar[i], ke - kf), got[i], Math.ScaleB(ar[i], ke - kf) * 1e-12);
        }
    }

    [Fact]
    public void EnbwAndStftTimes()
    {
        // ADR 0901: EnbwBins·fs overflowed first; the periodic Hann window of 4 has EnbwBins 3/2
        double fs = 3 * Math.ScaleB(1.0, 1022), enbw = 9 * Math.ScaleB(1.0, 1019);
        Assert.Equal(enbw, Spectral.WelchPsd([0.0, 0, 0, 0], fs, 4, 0, WindowType.Hann).EnbwHz);
        Assert.Equal(enbw, Spectral.Spectrogram([0.0, 0, 0, 0], fs, 4, 0, WindowType.Hann).EnbwHz);
        var s = Spectral.Stft([1.0, 2, 3, 4], Math.ScaleB(1.0, -1040), 2, 0, WindowType.Rectangular);
        Assert.Equal([double.PositiveInfinity, double.PositiveInfinity], s.Times);
    }
}
