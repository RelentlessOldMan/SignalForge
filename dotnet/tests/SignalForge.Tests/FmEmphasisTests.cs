using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>FM pre-emphasis and de-emphasis against each other, the one-pole response and steps
/// (conventions: Analog modulation; ADR 0927).</summary>
public class FmEmphasisTests
{
    private const double Fs = 48000;

    private static double[] Message(int n) =>
        [.. Enumerable.Range(0, n).Select(k => Math.Sin(2 * Math.PI * 1000 * k / Fs) + 0.5 * Math.Cos(2 * Math.PI * 7000 * k / Fs + 1))];

    [Fact]
    public void EachUndoesTheOther()
    {
        double[] x = Message(500);
        double[] a = Modulation.FmDeemphasis(Modulation.FmPreemphasis(x, 75e-6, Fs), 75e-6, Fs);
        double[] b = Modulation.FmPreemphasis(Modulation.FmDeemphasis(x, 50e-6, Fs), 50e-6, Fs);
        for (int n = 0; n < x.Length; n++)
        {
            Assert.True(Math.Abs(a[n] - x[n]) < 1e-12, $"n {n}");
            Assert.True(Math.Abs(b[n] - x[n]) < 1e-12, $"n {n}");
        }
    }

    [Theory]
    [InlineData(100.0)]
    [InlineData(2122.0)]
    [InlineData(10000.0)]
    public void DeemphasisGainIsTheOnePoleResponse(double f)
    {
        const double Tau = 75e-6;
        double a = Math.Exp(-1 / (Tau * Fs));
        double w = 2 * Math.PI * f / Fs;
        double[] x = [.. Enumerable.Range(0, 4000).Select(n => Math.Cos(w * n))];
        double[] y = Modulation.FmDeemphasis(x, Tau, Fs);
        Complex h = (1 - a) / (1 - a * Complex.FromPolarCoordinates(1, -w));
        for (int n = 2000; n < 4000; n++)
            Assert.True(Math.Abs(y[n] - h.Magnitude * Math.Cos(w * n + h.Phase)) < 1e-12, $"n {n}");
    }

    [Fact]
    public void StepAndImpulseByHand()
    {
        double a = Math.Exp(-0.5), c = 1 - a;
        double[] step = Modulation.FmDeemphasis([1.0, 1, 1, 1, 1, 1], 1e-3, 2000);
        for (int n = 0; n < 6; n++)
            Assert.True(Math.Abs(step[n] - (1 - Math.Pow(a, n + 1))) < 1e-15, $"n {n}");
        double[] imp = Modulation.FmPreemphasis([1.0, 0, 0], 1e-3, 2000);
        double[] want = [1 / c, -a / c, 0];
        for (int n = 0; n < 3; n++)
            Assert.True(Math.Abs(imp[n] - want[n]) < 1e-14, $"n {n}");
    }

    [Fact]
    public void ALongTimeConstantKeepsItsPrecision()
    {
        // T = 1e-12: 1 − e^−T computed directly would keep only about 4 digits
        double[] y = Modulation.FmDeemphasis([1.0, 0.0], 1e6, 1e6);
        Assert.True(Math.Abs(y[0] / (1e-12 - 5e-25) - 1) < 1e-14, $"{y[0]}");
    }

    [Fact]
    public void EmptyInEmptyOut()
    {
        Assert.Empty(Modulation.FmDeemphasis([], 75e-6, Fs));
        Assert.Empty(Modulation.FmPreemphasis([], 75e-6, Fs));
    }

    [Theory]
    [InlineData(0.0, Fs, "timeConstant")]
    [InlineData(-1.0, Fs, "timeConstant")]
    [InlineData(75e-6, double.PositiveInfinity, "sampleRate")]
    [InlineData(1e200, 1e200, "timeConstant")]
    [InlineData(1e-200, 1e-200, "timeConstant")]
    public void BadScales(double tau, double fs, string name)
    {
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Modulation.FmDeemphasis([1.0], tau, fs)).ParamName);
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Modulation.FmPreemphasis([1.0], tau, fs)).ParamName);
    }

    [Fact]
    public void BadMessageAndOverflowThrow()
    {
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmDeemphasis([1.0, double.NaN], 75e-6, Fs));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmPreemphasis([1.0, double.NaN], 75e-6, Fs));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmPreemphasis([1e300], 1, 1e10));
    }
}
