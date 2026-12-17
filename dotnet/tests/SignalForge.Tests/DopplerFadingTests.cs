using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Sum-of-sinusoids Doppler fading (conventions: Channel, Doppler fading; ADR 0931).</summary>
public sealed class DopplerFadingTests
{
    private static Complex[] Ones(int n) => [.. Enumerable.Repeat(Complex.One, n)];

    // the power series, ample for |x| < 10
    private static double J0(double x)
    {
        double term = 1, sum = 1;
        for (int k = 1; k < 40; k++)
        {
            term *= -0.25 * x * x / ((double)k * k);
            sum += term;
        }
        return sum;
    }

    [Fact]
    public void OneSinusoidIsAFrequencyOffset()
    {
        Complex[] x = [.. Enumerable.Range(0, 30).Select(n => Complex.FromPolarCoordinates(1, 0.3 * n))];
        Complex[] got = Channel.SinusoidFading(x, 70, 1000, [0.4], [0.9]);
        Complex[] want = Channel.FrequencyOffset(x, 70 * Math.Cos(0.4), 1000, 0.9);
        for (int n = 0; n < x.Length; n++)
            Assert.True((got[n] - want[n]).Magnitude < 1e-12, $"{n}");
    }

    // f = 1/8 exactly: the cycles are reduced before they become radians
    [Fact]
    public void LongRecordStaysAccurate()
    {
        Complex[] g = Channel.SinusoidFading(Ones(2_000_000), 125, 1000, [0.0], [0.0]);
        for (int n = 1_999_990; n < 2_000_000; n++)
            Assert.True((g[n] - Complex.FromPolarCoordinates(1, 2 * Math.PI * (n % 8) / 8)).Magnitude < 1e-15, $"{n}");
    }

    [Fact]
    public void DopplerFadingDrawsTheAnglesAndPhases()
    {
        var rng = new Random(5);
        double theta = Math.PI * ((2 * rng.NextDouble()) - 1);
        double[] phases = [.. Enumerable.Range(0, 6).Select(_ => Math.PI * ((2 * rng.NextDouble()) - 1))];
        double[] angles = [.. Enumerable.Range(1, 6).Select(m => ((2 * Math.PI * m) + theta) / 6)];
        Complex[] x = [.. Enumerable.Range(0, 20).Select(n => new Complex(n, 1))];
        Assert.Equal(Channel.SinusoidFading(x, 40, 1000, angles, phases),
            Channel.DopplerFading(x, 40, 1000, new Random(5), 6));
    }

    // E[g[k]·conj(g[0])] = J0(2π·fd·k/fs) exactly; 4000 draws leave a standard error near 0.016
    [Fact]
    public void AutocorrelationIsBesselJ0()
    {
        const double fd = 50, fs = 1000;
        const int lags = 41, draws = 4000;
        var acc = new Complex[lags];
        double power = 0;
        var rng = new Random(11);
        for (int d = 0; d < draws; d++)
        {
            Complex[] g = Channel.DopplerFading(Ones(lags), fd, fs, rng);
            for (int k = 0; k < lags; k++)
            {
                acc[k] += g[k] * Complex.Conjugate(g[0]);
                power += g[k].Magnitude * g[k].Magnitude / lags;
            }
        }
        for (int k = 0; k < lags; k++)
        {
            Complex r = acc[k] / draws;
            Assert.True(Math.Abs(r.Real - J0(2 * Math.PI * fd * k / fs)) < 0.08, $"{k}: {r}");
            Assert.True(Math.Abs(r.Imaginary) < 0.08, $"{k}: {r}");
        }
        Assert.True(Math.Abs((power / draws) - 1) < 0.05);
    }

    [Fact]
    public void SeededRunsRepeat() =>
        Assert.Equal(Channel.DopplerFading(Ones(50), 30, 1000, 3), Channel.DopplerFading(Ones(50), 30, 1000, 3));

    [Fact]
    public void NumSinusoidsUpToTheCap()
    {
        // 1 and 2^20 sinusoids are taken (ADR 0947); 0 and 2^20 + 1 throw (below).
        Complex[] x = [1, 1];
        Assert.All(Channel.DopplerFading(x, 10, 100, 1, 1), z => Assert.True(double.IsFinite(z.Magnitude)));
        Assert.All(Channel.DopplerFading(x, 10, 100, 1, Channel.MaxSinusoids), z => Assert.True(double.IsFinite(z.Magnitude)));
        Assert.All(Channel.RicianDopplerFading(x, 10, 100, 2, 1, numSinusoids: Channel.MaxSinusoids), z => Assert.True(double.IsFinite(z.Magnitude)));
        Assert.All(Channel.DopplerMultipath(x, [0], [1.0], 10, 100, 1, Channel.MaxSinusoids), z => Assert.True(double.IsFinite(z.Magnitude)));
        Assert.Equal(1 << 20, Channel.MaxSinusoids);
    }

    [Fact]
    public void Rejects()
    {
        Complex[] x = [1, Complex.ImaginaryOne];
        Assert.ThrowsAny<ArgumentException>(() => Channel.SinusoidFading(x, 10, 100, [0.0, 1.0], [0.0]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.SinusoidFading(x, 10, 100, [], []));
        Assert.ThrowsAny<ArgumentException>(() => Channel.SinusoidFading(x, -1, 100, [0.0], [0.0]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.SinusoidFading(x, double.NaN, 100, [0.0], [0.0]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.SinusoidFading(x, 1e300, 1e-10, [0.0], [0.0]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.SinusoidFading(x, 10, 0, [0.0], [0.0]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.SinusoidFading(x, 10, 100, [double.NaN], [0.0]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.SinusoidFading(x, 10, 100, [0.0], [double.PositiveInfinity]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerFading(x, 10, 100, 1, 0));
        Assert.Equal("numSinusoids", Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerFading(x, 10, 100, 1, (1 << 20) + 1)).ParamName);
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerFading(x, -1, 100, 1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerFading(x, 10, double.PositiveInfinity, 1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerFading(x, 10, 100, -1));
    }
}
