using Xunit;

namespace SignalForge.Tests;

/// <summary>The FM stereo multiplex against coherent products and by hand (conventions: Analog
/// modulation; ADR 0928).</summary>
public class FmStereoCompositeTests
{
    private const double Fp = 19000, Fs = 228000;

    [Fact]
    public void CoherentProductsReturnTheSumTheDifferenceAndThePilot()
    {
        const int N = 12 * 50;
        double[] left = [.. Enumerable.Repeat(0.6, N)], right = [.. Enumerable.Repeat(-0.2, N)];
        double[] y = Modulation.FmStereoComposite(left, right, Fp, Fs, 0.1);
        double m = 0, s = 0, p = 0;
        for (int n = 0; n < N; n++)
        {
            double theta = 2 * Math.PI * n / 12;
            m += y[n] / N;
            s += 2 * y[n] * Math.Sin(2 * theta) / N;
            p += 2 * y[n] * Math.Sin(theta) / N;
        }
        Assert.True(Math.Abs(m - 0.18) < 1e-14, $"{m}");
        Assert.True(Math.Abs(s - 0.36) < 1e-14, $"{s}");
        Assert.True(Math.Abs(p - 0.1) < 1e-14, $"{p}");
    }

    [Fact]
    public void ByHandAtAnEighthOfTheRate()
    {
        double h = Math.Sqrt(0.5);
        double[] s1 = [0, h, 1, h, 0, -h, -1, -h], s2 = [0, 1, 0, -1, 0, 1, 0, -1];
        double[] y = Modulation.FmStereoComposite([1.0, 1, 1, 1, 1, 1, 1, 1], new double[8], 6000, 48000, 0.2);
        for (int n = 0; n < 8; n++)
            Assert.True(Math.Abs(y[n] - (0.8 * (0.5 + 0.5 * s2[n]) + 0.2 * s1[n])) < 1e-15, $"n {n}");
    }

    [Fact]
    public void LeftAndRightSwapFlipsTheSubcarrierOnly()
    {
        var rng = new Random(5);
        double[] left = [.. Enumerable.Range(0, 100).Select(_ => rng.NextDouble() * 2 - 1)];
        double[] right = [.. Enumerable.Range(0, 100).Select(_ => rng.NextDouble() * 2 - 1)];
        double[] a = Modulation.FmStereoComposite(left, right, Fp, 192000, 0);
        double[] b = Modulation.FmStereoComposite(right, left, Fp, 192000, 0);
        for (int n = 0; n < 100; n++)
        {
            Assert.True(Math.Abs(a[n] + b[n] - (left[n] + right[n])) < 1e-14, $"n {n}");
            double s2 = Math.Sin(4 * Math.PI * (Fp / 192000) * n);
            Assert.True(Math.Abs(a[n] - b[n] - ((left[n] - right[n]) * s2)) < 1e-12, $"n {n}");
        }
    }

    [Fact]
    public void PilotFrequencyReducesByTheRateAndHugeChannelsStayFinite()
    {
        double[] x = [.. Enumerable.Range(0, 30).Select(i => -1 + i / 14.5)];
        double[] minus = [.. x.Select(v => -v)];
        double[] a = Modulation.FmStereoComposite(x, minus, Fp + 4 * Fs, Fs, 0.1);
        double[] b = Modulation.FmStereoComposite(x, minus, Fp, Fs, 0.1);
        for (int n = 0; n < 30; n++)
            Assert.True(Math.Abs(a[n] - b[n]) < 1e-12, $"n {n}");
        double[] y = Modulation.FmStereoComposite([1.7e308, -1.7e308], [1.7e308, 1.7e308], 6000, 48000, 0);
        Assert.Equal(1.7e308, y[0]);
        Assert.True(double.IsFinite(y[1]));
        Assert.Empty(Modulation.FmStereoComposite([], [], Fp, Fs, 0.1));
    }

    [Fact]
    public void AHugePilotFrequencyTakesItsExactRemainder()
    {
        // 2^1000 mod 3/8 = 2^−3 (2^1003 mod 3) = 1/4, so ν = 2/3 and θ = 0, −2π/3, 2π/3
        double[] y = Modulation.FmStereoComposite(new double[3], new double[3], Math.Pow(2, 1000), 0.375, 0.5);
        double r = Math.Sqrt(3) / 4;
        double[] want = [0, -r, r];
        for (int n = 0; n < 3; n++)
            Assert.True(Math.Abs(y[n] - want[n]) < 1e-15, $"n {n}");
    }

    [Fact]
    public void ALongRecordKeepsThePhaseExact()
    {
        // ν = 7/8: θ is a multiple of π/4 after reducing k = 7n/8 by its nearest integer
        const int N = 100000;
        double h = Math.Sqrt(0.5);
        double[] cycle = [0, -h, -1, -h, 0, h, 1, h];
        double[] y = Modulation.FmStereoComposite(new double[N], new double[N], 7000, 8000, 0.5);
        for (int n = 0; n < N; n++)
            Assert.True(Math.Abs(y[n] - (0.5 * cycle[n % 8])) < 1e-15, $"n {n}");
    }

    [Theory]
    [InlineData(0.0, Fs, 0.1, "pilotFrequency")]
    [InlineData(-1.0, Fs, 0.1, "pilotFrequency")]
    [InlineData(Fp, double.PositiveInfinity, 0.1, "sampleRate")]
    [InlineData(Fp, 0.0, 0.1, "sampleRate")]
    [InlineData(Fp, Fs, 1.0, "pilotLevel")]
    [InlineData(Fp, Fs, -0.1, "pilotLevel")]
    [InlineData(Fp, Fs, double.NaN, "pilotLevel")]
    public void BadScalars(double fp, double fs, double p, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoComposite([0.1, 0.2], [0.3, -0.1], fp, fs, p)).ParamName);

    [Fact]
    public void BadChannels()
    {
        Assert.Equal("right", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoComposite([0.1, 0.2], [0.3], Fp, Fs, 0.1)).ParamName);
        Assert.Equal("left", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoComposite([0.1, double.NaN], [0.3, 0], Fp, Fs, 0.1)).ParamName);
        Assert.Equal("right", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoComposite([0.1, 0.2], [double.PositiveInfinity, 0], Fp, Fs, 0.1)).ParamName);
    }
}
