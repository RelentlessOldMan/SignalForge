using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Notch and peak filters (ADR 0698).</summary>
public class NotchFilterTests
{
    [Fact]
    public void QuarterRateWithQOneHalf()
    {
        // w0 = pi/2 and q = 1/2: c = 0 and alpha = 1, so a = [2, 0, 0] / 2
        double[] notch = Dsp.NotchFilter(0.25, 0.5, 1.0)[0], peak = Dsp.PeakFilter(0.25, 0.5, 1.0)[0];
        double[] wantNotch = [0.5, 0.0, 0.5, 1.0, 0.0, 0.0], wantPeak = [0.5, 0.0, -0.5, 1.0, 0.0, 0.0];
        for (int i = 0; i < 6; i++)
        {
            Assert.Equal(wantNotch[i], notch[i], 1e-16);
            Assert.Equal(wantPeak[i], peak[i], 1e-16);
        }
    }

    [Theory]
    [InlineData(1000.0, 5.0, 48000.0)]
    [InlineData(0.3, 0.8, 1.0)]
    public void GainsAtTheCentreAndTheEnds(double f, double q, double fs)
    {
        Complex[] notch = Dsp.SosResponse(Dsp.NotchFilter(f, q, fs), [0.0, f, fs / 2], fs);
        Complex[] peak = Dsp.SosResponse(Dsp.PeakFilter(f, q, fs), [0.0, f, fs / 2], fs);
        double[] wantNotch = [1.0, 0.0, 1.0], wantPeak = [0.0, 1.0, 0.0];
        for (int i = 0; i < 3; i++)
        {
            Assert.Equal(wantNotch[i], notch[i].Magnitude, 1e-12);
            Assert.Equal(wantPeak[i], peak[i].Magnitude, 1e-12);
        }
    }

    [Theory]
    [InlineData(1000.0, 5.0, 48000.0)]
    [InlineData(0.3, 0.8, 1.0)]
    public void HalfPowerEdges(double f, double q, double fs)
    {
        // |notch| = |peak| = 1/sqrt 2 where alpha sin w = |cos w - c|: w = acos(c / sqrt(1 + a^2)) +- atan a
        double w0 = 2 * Math.PI * f / fs, c = Math.Cos(w0), al = Math.Sin(w0) / (2 * q);
        double mid = Math.Acos(c / Math.Sqrt(1 + al * al)), half = Math.Atan(al);
        double[] edges = [(mid - half) * fs / (2 * Math.PI), (mid + half) * fs / (2 * Math.PI)];
        foreach (double[][] sos in new[] { Dsp.NotchFilter(f, q, fs), Dsp.PeakFilter(f, q, fs) })
            foreach (Complex h in Dsp.SosResponse(sos, edges, fs))
                Assert.Equal(Math.Sqrt(0.5), h.Magnitude, 1e-12);
    }

    [Fact]
    public void NotchAndPeakSumToOne()
    {
        double[] freqs = [.. Enumerable.Range(0, 41).Select(i => i / 80.0)];
        Complex[] notch = Dsp.SosResponse(Dsp.NotchFilter(0.12, 2.0, 1.0), freqs, 1.0);
        Complex[] peak = Dsp.SosResponse(Dsp.PeakFilter(0.12, 2.0, 1.0), freqs, 1.0);
        for (int i = 0; i < freqs.Length; i++)
            Assert.Equal(0.0, (notch[i] + peak[i] - 1).Magnitude, 1e-14);
    }

    [Fact]
    public void OnlyTheRatioOfFrequencyToRateMatters()
    {
        Assert.Equal(Dsp.NotchFilter(3.0, 2.0, 64.0), Dsp.NotchFilter(3 * Math.ScaleB(1, -1070), 2.0, Math.ScaleB(1, -1064)));
        Assert.Equal(Dsp.PeakFilter(0.375, 2.0, 1.0), Dsp.PeakFilter(0.375 * Math.ScaleB(1, 1023), 2.0, Math.ScaleB(1, 1023)));
    }

    [Theory]
    [InlineData(0.0, 1.0, 1.0)]
    [InlineData(0.5, 1.0, 1.0)]
    [InlineData(0.1, 0.0, 1.0)]
    [InlineData(0.1, -1.0, 1.0)]
    [InlineData(0.1, double.NaN, 1.0)]
    [InlineData(0.1, double.PositiveInfinity, 1.0)]
    [InlineData(0.1, 1e20, 1.0)]
    [InlineData(0.1, 1.0, 0.0)]
    public void BadArgumentsThrow(double f, double q, double fs)
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.NotchFilter(f, q, fs));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.PeakFilter(f, q, fs));
    }
}
