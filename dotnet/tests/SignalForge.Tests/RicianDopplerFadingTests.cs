using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Rician Doppler fading (conventions: Channel, Doppler fading; ADR 0932).</summary>
public sealed class RicianDopplerFadingTests
{
    private static Complex[] Ones(int n) => [.. Enumerable.Repeat(Complex.One, n)];

    private static Complex[] Ramp(int n) => [.. Enumerable.Range(0, n).Select(k => new Complex(k, 1))];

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
    public void InfiniteKIsTheLineOfSight()
    {
        Complex[] x = [.. Enumerable.Range(0, 30).Select(n => Complex.FromPolarCoordinates(1, 0.3 * n))];
        Assert.Equal(Channel.SinusoidFading(x, 70, 1000, [0.4], [0.0]),
            Channel.RicianDopplerFading(x, 70, 1000, double.PositiveInfinity, 1, losAngle: 0.4));
    }

    [Fact]
    public void ZeroKIsTheScatter() =>
        Assert.Equal(Channel.DopplerFading(Ramp(20), 40, 1000, 5, 6),
            Channel.RicianDopplerFading(Ramp(20), 40, 1000, 0, 5, numSinusoids: 6));

    [Fact]
    public void MixesLineOfSightAndScatter()
    {
        Complex[] los = Channel.SinusoidFading(Ramp(20), 40, 1000, [1.2], [0.0]);
        Complex[] scatter = Channel.DopplerFading(Ramp(20), 40, 1000, 5);
        Complex[] got = Channel.RicianDopplerFading(Ramp(20), 40, 1000, 3, 5, losAngle: 1.2);
        for (int n = 0; n < got.Length; n++)
            Assert.True((got[n] - ((Math.Sqrt(0.75) * los[n]) + (0.5 * scatter[n]))).Magnitude < 1e-14, $"{n}");
    }

    // E[g[k]·conj(g[0])] = K/(K+1)·e^{j2π·f0·k} + J0(2π·fd·k/fs)/(K+1), f0 = fd·cos(a0)/fs;
    // the scatter's quarter share leaves a standard error near 0.008 over 4000 draws
    [Fact]
    public void Autocorrelation()
    {
        const double fd = 50, fs = 1000, k = 3, a0 = 0.5;
        const int lags = 41, draws = 4000;
        var acc = new Complex[lags];
        var rng = new Random(11);
        for (int d = 0; d < draws; d++)
        {
            Complex[] g = Channel.RicianDopplerFading(Ones(lags), fd, fs, k, rng, losAngle: a0);
            for (int n = 0; n < lags; n++)
                acc[n] += g[n] * Complex.Conjugate(g[0]);
        }
        double f0 = fd * Math.Cos(a0) / fs;
        for (int n = 0; n < lags; n++)
        {
            Complex want = (0.75 * Complex.FromPolarCoordinates(1, 2 * Math.PI * f0 * n)) + (0.25 * J0(2 * Math.PI * fd * n / fs));
            Assert.True((acc[n] / draws - want).Magnitude < 0.04, $"{n}: {acc[n] / draws} against {want}");
        }
    }

    [Fact]
    public void Rejects()
    {
        Complex[] x = [1, Complex.ImaginaryOne];
        double inf = double.PositiveInfinity;
        Assert.ThrowsAny<ArgumentException>(() => Channel.RicianDopplerFading(x, 10, 100, -1, 1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.RicianDopplerFading(x, 10, 100, double.NaN, 1));
        Assert.Equal("losAngle", Assert.ThrowsAny<ArgumentException>(() => Channel.RicianDopplerFading(x, 10, 100, 2, 1, losAngle: double.NaN)).ParamName);
        Assert.Equal("losAngle", Assert.ThrowsAny<ArgumentException>(() => Channel.RicianDopplerFading(x, 10, 100, inf, 1, losAngle: inf)).ParamName);
        Assert.ThrowsAny<ArgumentException>(() => Channel.RicianDopplerFading(x, 10, 100, inf, 1, numSinusoids: 0));
        Assert.Equal("numSinusoids", Assert.ThrowsAny<ArgumentException>(() => Channel.RicianDopplerFading(x, 10, 100, inf, 1, numSinusoids: (1 << 20) + 1)).ParamName);
        Assert.ThrowsAny<ArgumentException>(() => Channel.RicianDopplerFading(x, 10, 100, inf, -1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.RicianDopplerFading(x, -1, 100, 2, 1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.RicianDopplerFading(x, 10, 0, 2, 1));
    }
}
