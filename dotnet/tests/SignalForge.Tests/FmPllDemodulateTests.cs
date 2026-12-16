using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>PLL FM demodulator against the discriminator, closed forms and a modulated message
/// (conventions: Analog modulation; ADR 0926).</summary>
public class FmPllDemodulateTests
{
    private static double[] Message(int n) =>
        [.. Enumerable.Range(0, n).Select(k => Math.Sin(2 * Math.PI * k / 400) + 0.5 * Math.Cos(2 * Math.PI * k / 170 + 1))];

    [Fact]
    public void KpOneWithoutIntegratorIsTheDiscriminator()
    {
        Complex[] y = [.. Modulation.FmModulate(Message(500), 900, 8000).Select(z => z * Complex.FromPolarCoordinates(1, 0.4))];
        double[] pll = Modulation.FmPllDemodulate(y, 900, 8000, 1, 0);
        double[] disc = Modulation.FmDemodulate(y, 900, 8000);
        for (int n = 0; n < y.Length; n++)
            Assert.True(Math.Abs(pll[n] - disc[n]) < 1e-12, $"n {n}");
    }

    [Fact]
    public void FirstOrderLoopClosesOnAToneGeometrically()
    {
        const double W = 0.5, Kp = 0.2;
        Complex[] y = [.. Enumerable.Range(0, 60).Select(n => Complex.FromPolarCoordinates(1, W * n))];
        double[] got = Modulation.FmPllDemodulate(y, 1, 2 * Math.PI, Kp, 0);
        for (int n = 0; n < 60; n++)
            Assert.True(Math.Abs(got[n] - W * (1 - Math.Pow(1 - Kp, n))) < 1e-13, $"n {n}");
    }

    [Fact]
    public void TracksTheMessageThroughAnOffset()
    {
        const int N = 6000;
        const double Fd = 500, Fs = 8000, Offset = 0.02;
        double[] x = Message(N);
        Complex[] tx = Modulation.FmModulate(x, Fd, Fs);
        Complex[] y = [.. tx.Select((z, n) => z * Complex.FromPolarCoordinates(1, Offset * n + 2))];
        var (kp, ki) = Sync.PiLoopGains(0.08, 1 / Math.Sqrt(2), 1);
        double[] got = Modulation.FmPllDemodulate(y, Fd, Fs, kp, ki);
        double shift = Offset / (2 * Math.PI) / (Fd / Fs);
        // the loop lags the faster tone a little: about 0.05 at most here
        for (int n = 1000; n < N; n++)
            Assert.True(Math.Abs(got[n] - x[n] - shift) < 0.1, $"n {n}");
    }

    [Fact]
    public void IntegratorTakesUpACarrierOffset()
    {
        Complex[] y = [.. Enumerable.Range(0, 400).Select(n => Complex.FromPolarCoordinates(1, 0.3 * n + 1))];
        double[] got = Modulation.FmPllDemodulate(y, 1, 2 * Math.PI, 0.3, 0.05);
        for (int n = 300; n < 400; n++)
            Assert.True(Math.Abs(got[n] - 0.3) < 1e-9, $"n {n}");
    }

    [Fact]
    public void AZeroSampleKeepsTheIntegrator()
    {
        double[] got = Modulation.FmPllDemodulate([Complex.ImaginaryOne, 0, 0], 1, 2 * Math.PI, 0.5, 0.25);
        double v = 0.25 * Math.PI / 2;
        double[] want = [0.5 * Math.PI / 2 + v, v, v];
        for (int n = 0; n < 3; n++)
            Assert.True(Math.Abs(got[n] - want[n]) < 1e-15, $"n {n}");
    }

    [Fact]
    public void AZeroSampleWithThePhaseInTheThirdQuadrantGivesNoError()
    {
        // turning 0 back by -2 gives a real part of -0 + -0, and atan2(+0, -0) would be π
        double[] got = Modulation.FmPllDemodulate([Complex.FromPolarCoordinates(1, -2), 0, 0], 1, 2 * Math.PI, 1, 0);
        Assert.Equal([-2.0, 0, 0], got);
    }

    [Fact]
    public void ScaleDoesNotMatter()
    {
        Complex[] y = Modulation.FmModulate(Message(80), 300, 2000);
        Complex[] small = [.. y.Select(z => new Complex(Math.ScaleB(z.Real, -1000), Math.ScaleB(z.Imaginary, -1000)))];
        Assert.Equal(Modulation.FmPllDemodulate(y, 300, 2000, 0.4, 0.05), Modulation.FmPllDemodulate(small, 300, 2000, 0.4, 0.05));
    }

    [Fact]
    public void EmptyInEmptyOut() => Assert.Empty(Modulation.FmPllDemodulate([], 1, 2, 0.5, 0.1));

    [Theory]
    [InlineData(0.0, 4.0, 0.5, 0.1, "deviation")]
    [InlineData(1.0, double.PositiveInfinity, 0.5, 0.1, "sampleRate")]
    [InlineData(1.0, 4.0, -1.0, 0.1, "kp")]
    [InlineData(1.0, 4.0, double.NaN, 0.1, "kp")]
    [InlineData(1.0, 4.0, 0.5, -1.0, "ki")]
    [InlineData(1.0, 4.0, 0.5, double.PositiveInfinity, "ki")]
    public void BadArguments(double deviation, double sampleRate, double kp, double ki, string name)
    {
        var ex = Assert.ThrowsAny<ArgumentException>(() => Modulation.FmPllDemodulate([1, Complex.ImaginaryOne], deviation, sampleRate, kp, ki));
        Assert.Equal(name, ex.ParamName);
    }

    [Fact]
    public void NonFiniteSampleThrows() =>
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmPllDemodulate([1, double.NaN], 1, 4, 0.5, 0.1));

    [Fact]
    public void IntegratorPastTheDoublesThrows() =>
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmPllDemodulate([Complex.FromPolarCoordinates(1, 2)], 1, 4, 1, 1e308));
}
