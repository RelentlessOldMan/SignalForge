using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>AM, FM, PM and single-sideband AM at complex baseband and their demodulators (conventions:
/// Analog modulation; ADRs 0764 and 0765).</summary>
public class AnalogModulationTests
{
    private static readonly double[] Message = MakeMessage();

    private static double[] MakeMessage()
    {
        var rng = new Random(764);
        return [.. Enumerable.Range(0, 200).Select(_ => (rng.NextDouble() * 2) - 1)];
    }

    private static void Near(ReadOnlySpan<double> want, ReadOnlySpan<double> got, double tol)
    {
        Assert.Equal(want.Length, got.Length);
        for (int i = 0; i < want.Length; i++)
            Assert.True(Math.Abs(want[i] - got[i]) <= tol, $"{i}: {got[i]} against {want[i]}");
    }

    [Theory]
    [InlineData(0.1, 0.0)]
    [InlineData(0.5, 0.7)]
    [InlineData(0.99, -2.9)]
    [InlineData(0.5, Math.PI)]
    public void AmRoundTripWhateverTheCarrierPhase(double mu, double phase)
    {
        Complex[] y = Modulation.AmModulate(Message, mu);
        for (int i = 0; i < y.Length; i++)
        {
            Assert.Equal(1.0 + (mu * Message[i]), y[i].Real);
            Assert.Equal(0.0, y[i].Imaginary);
        }
        Complex rot = Complex.FromPolarCoordinates(1, phase);
        Near(Message, Modulation.AmDemodulate([.. y.Select(v => v * rot)], mu), 1e-14);
    }

    [Theory]
    [InlineData(100.0, 1000.0)]
    [InlineData(3.0, 48000.0)]
    [InlineData(0.45, 1.0)]
    public void FmRoundTrip(double fd, double fs)
    {
        Complex[] y = Modulation.FmModulate(Message, fd, fs);
        Assert.All(y, v => Assert.True(Math.Abs(v.Magnitude - 1) <= 1e-15));
        Near(Message, Modulation.FmDemodulate(y, fd, fs), 1e-12);
    }

    [Fact]
    public void FmConstantIsAToneAndSampleZeroCarriesTheFirstValue()
    {
        Complex[] y = Modulation.FmModulate([.. Enumerable.Repeat(0.75, 64)], 200.0, 1000.0);
        for (int n = 0; n < 64; n++)
        {
            Complex want = Complex.FromPolarCoordinates(1, 2 * Math.PI * 0.75 * 0.2 * (n + 1));
            Assert.True((y[n] - want).Magnitude <= 1e-13, $"{n}");
        }
        Complex first = Modulation.FmModulate([0.5], 1.0, 4.0)[0];
        Assert.True((first - Complex.FromPolarCoordinates(1, Math.PI / 4)).Magnitude <= 1e-16);
    }

    [Fact]
    public void FmDemodulatesAFrequencyOffsetAndIgnoresTheCarrierPhase()
    {
        Complex[] y = [.. Enumerable.Range(0, 100).Select(n => Complex.FromPolarCoordinates(2.5, (2 * Math.PI * 37.0 / 1000.0 * n) + 1.1))];
        double[] got = Modulation.FmDemodulate(y, 50.0, 1000.0);
        for (int n = 1; n < 100; n++)
            Assert.True(Math.Abs(got[n] - (37.0 / 50.0)) <= 1e-12, $"{n}");
        Assert.True(Math.Abs(got[0] - (1.1 / (2 * Math.PI) / 0.05)) <= 1e-14);
    }

    [Theory]
    [InlineData(-1070)]
    [InlineData(-600)]
    [InlineData(600)]
    [InlineData(1000)]
    public void FmRateAndSampleRateScaleTogetherExactly(int k)
    {
        Complex[] want = Modulation.FmModulate(Message, 100.0, 1024.0);
        Assert.Equal(want, Modulation.FmModulate(Message, Math.ScaleB(100.0, k), Math.ScaleB(1024.0, k)));
        Assert.Equal(Modulation.FmDemodulate(want, 100.0, 1024.0),
            Modulation.FmDemodulate(want, Math.ScaleB(100.0, k), Math.ScaleB(1024.0, k)));
    }

    [Theory]
    [InlineData(-1000)]
    [InlineData(-20)]
    [InlineData(20)]
    [InlineData(1000)]
    [InlineData(1023)]
    public void FmAndPmDemodulateScaleFreeByPowersOfTwo(int k)
    {
        // only the angles matter; each sample is scaled by a power of 2 before the product
        Complex[] y = Modulation.FmModulate(Message, 100.0, 1000.0);
        Complex[] scaled = [.. y.Select(v => new Complex(Math.ScaleB(v.Real, k), Math.ScaleB(v.Imaginary, k)))];
        Assert.Equal(Modulation.FmDemodulate(y, 100.0, 1000.0), Modulation.FmDemodulate(scaled, 100.0, 1000.0));
        Assert.Equal(Modulation.PmDemodulate(y, 1.0), Modulation.PmDemodulate(scaled, 1.0));
    }

    [Fact]
    public void FmPhaseIsReducedExactly()
    {
        Complex[] y = Modulation.FmModulate([Math.ScaleB(1, 62), Math.ScaleB(1, 62), -Math.ScaleB(1, 63), 0.5], 0.25, 1.0);
        Assert.Equal(Complex.One, y[0]);
        Assert.Equal(Complex.One, y[1]);
        Assert.Equal(Complex.One, y[2]);
        Assert.True((y[3] - Complex.FromPolarCoordinates(1, Math.PI / 4)).Magnitude <= 1e-16);
    }

    [Theory]
    [InlineData(0.3)]
    [InlineData(1.0)]
    [InlineData(3.0)]
    public void PmRoundTrip(double k)
    {
        Complex[] y = Modulation.PmModulate(Message, k);
        for (int i = 0; i < y.Length; i++)
            Assert.True((y[i] - Complex.FromPolarCoordinates(1, k * Message[i])).Magnitude <= 1e-15);
        Near(Message, Modulation.PmDemodulate(y, k), 1e-15);
    }

    [Fact]
    public void PmDemodulateRangeAndZeros()
    {
        Complex[] y = [new(-1, 0), new(-1, -0.0), Complex.Zero, new(-0.0, -0.0), new(0, -2)];
        Assert.Equal([Math.PI / 2, Math.PI / 2, 0.0, 0.0, -Math.PI / 4], Modulation.PmDemodulate(y, 2.0));
    }

    [Fact]
    public void FmDemodulateZeroSamplesAndHalfTurns()
    {
        double[] got = Modulation.FmDemodulate([new(0.6, 0.8), Complex.Zero, Complex.ImaginaryOne, new(-0.0, -0.0), new(-1, 0)], 1.0, 4.0);
        Assert.Equal([0.0, 0.0, 0.0, 0.0], got[1..]);
        Assert.Equal([1.0, 1.0, 1.0], Modulation.FmDemodulate([new(-1, 0), new(1, 0), new(-1, -0.0)], 1.0, 2.0));
    }

    [Fact]
    public void Empty()
    {
        Assert.Empty(Modulation.AmModulate([], 1.0));
        Assert.Empty(Modulation.AmDemodulate([], 1.0));
        Assert.Empty(Modulation.FmModulate([], 1.0, 1.0));
        Assert.Empty(Modulation.FmDemodulate([], 1.0, 1.0));
        Assert.Empty(Modulation.PmModulate([], 1.0));
        Assert.Empty(Modulation.PmDemodulate([], 1.0));
    }

    [Fact]
    public void RejectsBadArguments()
    {
        foreach (double bad in new[] { 0.0, -1.0, double.PositiveInfinity, double.NaN })
        {
            Assert.ThrowsAny<ArgumentException>(() => Modulation.AmModulate([0.5], bad));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.AmDemodulate([Complex.One], bad));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.PmModulate([0.5], bad));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.PmDemodulate([Complex.One], bad));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.FmModulate([0.5], bad, 1.0));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.FmModulate([0.5], 1.0, bad));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.FmDemodulate([Complex.One], bad, 1.0));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.FmDemodulate([Complex.One], 1.0, bad));
        }
        foreach (double bad in new[] { double.NaN, double.NegativeInfinity })
        {
            Assert.ThrowsAny<ArgumentException>(() => Modulation.AmModulate([0.5, bad], 1.0));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.FmModulate([bad], 1.0, 1.0));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.PmModulate([bad], 1.0));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.AmDemodulate([new(1, bad)], 1.0));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.FmDemodulate([new(bad, 0)], 1.0, 1.0));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.PmDemodulate([new(1, bad)], 1.0));
        }
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmModulate([0.5], 1e308, 1e-10));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmDemodulate([Complex.One], double.Epsilon, 10.0));
    }

    [Fact]
    public void PastTheDoubles()
    {
        static void Past(Action f) => Assert.Contains("past the doubles", Assert.ThrowsAny<ArgumentException>(f).Message, StringComparison.Ordinal);
        Past(() => Modulation.AmModulate([1e10], 1e300));
        Past(() => Modulation.AmDemodulate([new(1e308, 0)], 1e-10));
        Past(() => Modulation.FmModulate([1e308, 1e308], 1.0, 1.0));
        Past(() => Modulation.FmDemodulate([Complex.ImaginaryOne], 1e-300, 1e10));
        Past(() => Modulation.PmModulate([1e10], 1e300));
        Past(() => Modulation.PmDemodulate([Complex.ImaginaryOne], 1e-310));
    }

    [Theory]
    [InlineData(16)]
    [InlineData(17)]
    [InlineData(200)]
    public void SsbKeepsOneSideband(int n)
    {
        double[] x = Message[..n];
        Complex[] up = Modulation.SsbModulate(x);
        Complex[] lo = Modulation.SsbModulate(x, Sideband.Lower);
        for (int i = 0; i < n; i++)
        {
            Assert.Equal(Complex.Conjugate(up[i]), lo[i]);
            Assert.True(Math.Abs(up[i].Real - x[i]) <= 1e-14, $"{i}: {up[i].Real} against {x[i]}");
        }
        // the negative frequencies of the upper sideband vanish, by a direct DFT; N/2 is kept
        for (int k = (n / 2) + 1; k < n; k++)
        {
            Complex s = Complex.Zero;
            for (int m = 0; m < n; m++)
                s += up[m] * Complex.FromPolarCoordinates(1, -2 * Math.PI * k * m / n);
            Assert.True(s.Magnitude <= 1e-13 * n, $"{k}: {s.Magnitude}");
        }
    }
    [Theory]
    [InlineData(0.0, Sideband.Upper)]
    [InlineData(0.4, Sideband.Lower)]
    [InlineData(-2.9, Sideband.Upper)]
    [InlineData(Math.PI, Sideband.Lower)]
    public void SsbCoherentRoundTrip(double phase, Sideband sideband)
    {
        Complex rot = Complex.FromPolarCoordinates(1, phase);
        Complex[] y = [.. Modulation.SsbModulate(Message, sideband).Select(v => v * rot)];
        Near(Message, Modulation.SsbDemodulate(y, phase), 1e-14);
        Assert.Equal(y.Select(v => v.Real), Modulation.SsbDemodulate(y));
    }

    [Fact]
    public void SsbEmptyAndBadArguments()
    {
        Assert.Empty(Modulation.SsbModulate([]));
        Assert.Empty(Modulation.SsbDemodulate([], 1.0));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.SsbModulate([1.0], (Sideband)2));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.SsbModulate([1.0, double.NaN]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.SsbDemodulate([Complex.One], double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.SsbDemodulate([new(1, double.PositiveInfinity)]));
        double big = 0.9 * double.MaxValue;
        static void Past(Action f) => Assert.Contains("past the doubles", Assert.ThrowsAny<ArgumentException>(f).Message, StringComparison.Ordinal);
        Past(() => Modulation.SsbModulate([.. Enumerable.Range(0, 64).Select(m => m < 32 ? big : -big)]));
        Past(() => Modulation.SsbDemodulate([new(big, big)], Math.PI / 4));
    }

    private static readonly double[] FullScale = [.. Enumerable.Range(0, 400).Select(n => Math.Sin(2 * Math.PI * n / 40))];

    [Theory]
    [InlineData(0.05, 0.0)]
    [InlineData(0.3, 1.3)]
    [InlineData(0.8, 0.0)]
    [InlineData(1.0, 1.3)]
    public void AmDepthOfAToneIsItsIndex(double mu, double phase)
    {
        Complex rot = Complex.FromPolarCoordinates(1, phase);
        Complex[] y = [.. Modulation.AmModulate(FullScale, mu).Select(v => v * rot)];
        Assert.True(Math.Abs(Modulation.AmDepth(y) - mu) <= 1e-14);
    }

    [Theory]
    [InlineData(-1014)]
    [InlineData(-500)]
    [InlineData(500)]
    [InlineData(1023)]
    public void AmDepthScaleFreeByPowersOfTwo(int k)
    {
        Complex rot = Complex.FromPolarCoordinates(1, 0.4);
        Complex[] y = [.. Modulation.AmModulate(Message, 0.5).Select(v => v * rot)];
        Complex[] scaled = [.. y.Select(v => new Complex(Math.ScaleB(v.Real, k - 1), Math.ScaleB(v.Imaginary, k - 1)))];
        Assert.Equal(Modulation.AmDepth(y), Modulation.AmDepth(scaled));
    }

    [Theory]
    [InlineData(75e3, 1e6)]
    [InlineData(5.0, 48000.0)]
    [InlineData(0.2, 1.0)]
    public void FmDeviationOfAFullScaleMessageIsTheDeviation(double fd, double fs)
    {
        Complex[] y = Modulation.FmModulate(FullScale, fd, fs);
        Assert.True(Math.Abs(Modulation.FmDeviation(y, fs) - fd) <= 1e-12 * fd);
        Complex[] offset = [.. y.Select((v, n) => 3.5 * v * Complex.FromPolarCoordinates(1, 2 * Math.PI * 0.01 * n))];
        // the offset's own rounding, near 1e-15 radians a sample, is 1e-12 of fd at fd/fs = 1e-4
        Assert.True(Math.Abs(Modulation.FmDeviation(offset, fs) - fd) <= 1e-10 * fd);
        Complex[] scaled = [.. y.Select(v => new Complex(Math.ScaleB(v.Real, 700), Math.ScaleB(v.Imaginary, 700)))];
        Assert.Equal(Modulation.FmDeviation(y, fs), Modulation.FmDeviation(scaled, fs));
    }

    [Fact]
    public void DepthAndDeviationBadArguments()
    {
        Assert.ThrowsAny<ArgumentException>(() => Modulation.AmDepth([]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.AmDepth([Complex.Zero, Complex.Zero]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.AmDepth([Complex.One, new(double.NaN, 0)]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmDeviation([Complex.One], 1.0));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmDeviation([Complex.One, Complex.Zero], 1.0));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmDeviation([Complex.One, new(1, double.PositiveInfinity)], 1.0));
        foreach (double fs in new[] { 0.0, -1.0, double.PositiveInfinity, double.NaN })
            Assert.ThrowsAny<ArgumentException>(() => Modulation.FmDeviation([Complex.One, Complex.ImaginaryOne], fs));
        Assert.Equal(1.0, Modulation.AmDepth([new(2, 0), Complex.Zero]));
        Assert.Equal(1.0, Modulation.FmDeviation([Complex.One, new(-1, 0), new(-1, -0.0)], 4.0));
    }

    [Theory]
    [InlineData(0.3, 0.0)]
    [InlineData(2.5, 2.9)]
    [InlineData(10.0, 2.9)]
    public void PmDeviationOfAFullScaleMessageIsItsDeviation(double k, double phase)
    {
        Complex rot = Complex.FromPolarCoordinates(0.25, phase);
        Complex[] y = [.. Modulation.PmModulate(FullScale, k).Select(v => v * rot)];
        Assert.True(Math.Abs(Modulation.PmDeviation(y) - k) <= 1e-13 * k);
        Complex[] scaled = [.. y.Select(v => new Complex(Math.ScaleB(v.Real, -1000), Math.ScaleB(v.Imaginary, -1000)))];
        Assert.Equal(Modulation.PmDeviation(y), Modulation.PmDeviation(scaled));
    }

    [Fact]
    public void PmDeviationBadArguments()
    {
        Assert.ThrowsAny<ArgumentException>(() => Modulation.PmDeviation([]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.PmDeviation([Complex.One, Complex.Zero]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.PmDeviation([Complex.One, new(double.NaN, 0)]));
        Assert.Equal(0.0, Modulation.PmDeviation([Complex.ImaginaryOne]));
        Assert.Equal(Math.PI, Modulation.PmDeviation([Complex.One, new(-1, 0), Complex.One]));
    }
}
