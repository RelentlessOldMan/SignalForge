using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Gammatone impulse response (conventions: Gammatone; ADR 0161).</summary>
public class GammatoneTests
{
    [Fact]
    public void UnitGainAtCenterAndOrder4Bandwidth()
    {
        const double Fs = 16000, Fc = 2000;
        double[] h = Dsp.Gammatone(Fc, Fs, 2000);
        double Gain(double f)
        {
            Complex sum = Complex.Zero;
            for (int n = 0; n < h.Length; n++)
                sum += h[n] * Complex.Exp(new Complex(0, -2 * Math.PI * f / Fs * n));
            return sum.Magnitude;
        }
        Assert.Equal(1.0, Gain(Fc), 1e-12);
        double want = 2 * Math.Sqrt(Math.Pow(2, 0.25) - 1) * 1.019 * Units.ErbBandwidth(Fc);
        double lo = Fc, hi = Fc;
        while (Gain(lo) >= 1 / Math.Sqrt(2))
            lo -= 1;
        while (Gain(hi) >= 1 / Math.Sqrt(2))
            hi += 1;
        Assert.InRange(hi - lo, 0.98 * want, 1.02 * want);
    }

    [Fact]
    public void AnyScale()
    {
        // ADR 0846: t^(N-1), t = n/fs, underflowed to 0 for a large fs, or overflowed for a small one
        // at fs = 1e101 the 24.7 Hz in the ERB is 1e-99 of it, and (n/fs)^3 is still a double
        foreach ((double fc, double fs) in new[] { (3e307, 1e308), (1e119, 1e120) })
        {
            double[] h = Dsp.Gammatone(fc, fs, 48);
            double[] r = Dsp.Gammatone(fc / fs * 1e101, 1e101, 48);
            for (int n = 0; n < 48; n++)
                Assert.Equal(r[n], h[n], 1e-12 + 1e-9 * Math.Abs(r[n]));
        }
        double[] g = Dsp.Gammatone(1e119, 1e308, 6);
        double[] cube = [0, 1, 8, 27, 64, 125];
        for (int n = 0; n < 6; n++)
            Assert.Equal(cube[n], g[n] / g[1], 1e-12 * cube[n]);
        Assert.Equal([0.0, 1.0, 0.0, 0.0], Dsp.Gammatone(1e-300, 1e-299, 4));
        double[] spike = new double[48];
        spike[1] = -1;
        Assert.Equal(spike, Dsp.Gammatone(3e-307, 1e-306, 48));
    }
}
