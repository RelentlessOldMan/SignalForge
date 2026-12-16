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
}
