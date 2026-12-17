using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Time-varying multipath and Doppler multipath (conventions: Channel, Multipath; ADR 0933).</summary>
public sealed class DopplerMultipathTests
{
    private static Complex[] Ones(int n) => [.. Enumerable.Repeat(Complex.One, n)];

    [Fact]
    public void ConstantRowsAreTheStaticLine()
    {
        Complex[] x = [.. Enumerable.Range(0, 25).Select(n => Complex.FromPolarCoordinates(1, 0.3 * n) + 0.1)];
        Complex[] gains = [new(0.8, -0.1), new(0, 0.3), new(-0.2, 0.05)];
        int[] delays = [0, 3, 3];
        Complex[][] rows = [.. gains.Select(g => Enumerable.Repeat(g, 25).ToArray())];
        Complex[] got = Channel.TimeVaryingMultipath(x, delays, rows);
        Complex[] want = Channel.Multipath(x, delays, gains);
        for (int n = 0; n < x.Length; n++)
            Assert.True((got[n] - want[n]).Magnitude < 1e-15, $"{n}");
    }

    [Fact]
    public void DopplerMultipathDrawsEachPathInOrder()
    {
        Complex[] x = [.. Enumerable.Range(0, 40).Select(n => new Complex(n, 0.5))];
        double[] powers = [0.5, 0.3, 0.2];
        var rng = new Random(9);
        Complex[][] rows = [.. powers.Select(p => Channel.DopplerFading(Ones(40), 30, 1000, rng, 6).Select(g => Math.Sqrt(p) * g).ToArray())];
        Assert.Equal(Channel.TimeVaryingMultipath(x, [0, 2, 5], rows),
            Channel.DopplerMultipath(x, [0, 2, 5], powers, 30, 1000, 9, 6));
    }

    // an impulse puts path i's gain at sample delays[i]: E|g_i|² = p_i, E[g_i·conj g_j] = 0;
    // 4000 draws leave a standard error of p_i/63 on each power
    [Fact]
    public void PathPowersAndIndependence()
    {
        int[] delays = [0, 2, 5];
        double[] powers = [0.6, 0.3, 0.1];
        var x = new Complex[8];
        x[0] = 1;
        var rng = new Random(4);
        var acc = new Complex[3, 3];
        const int draws = 4000;
        for (int d = 0; d < draws; d++)
        {
            Complex[] y = Channel.DopplerMultipath(x, delays, powers, 20, 1000, rng);
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    acc[i, j] += y[delays[i]] * Complex.Conjugate(y[delays[j]]);
        }
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
            {
                Complex r = acc[i, j] / draws;
                if (i == j)
                    Assert.True(Math.Abs(r.Real - powers[i]) < 0.08 * powers[i], $"{i}: {r}");
                else
                    Assert.True(r.Magnitude < 0.03, $"{i},{j}: {r}");
            }
    }

    [Fact]
    public void ZeroPowerPathIsSilent()
    {
        Complex[] y = Channel.DopplerMultipath(Ones(10), [0, 4], [0.0, 1.0], 20, 1000, 2);
        for (int n = 0; n < 4; n++)
            Assert.Equal(Complex.Zero, y[n]);
    }

    [Fact]
    public void TimeVaryingMultipathRejects()
    {
        Complex[] x = [1, Complex.ImaginaryOne];
        Complex[][] one = [[1, 1]];
        Assert.ThrowsAny<ArgumentException>(() => Channel.TimeVaryingMultipath(x, [], []));
        Assert.ThrowsAny<ArgumentException>(() => Channel.TimeVaryingMultipath(x, [-1], one));
        Assert.ThrowsAny<ArgumentException>(() => Channel.TimeVaryingMultipath(x, [0, 1], one));
        Assert.ThrowsAny<ArgumentException>(() => Channel.TimeVaryingMultipath(x, [0], [[1, 1, 1]]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.TimeVaryingMultipath(x, [0, 1], [[1, 1], [1]]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.TimeVaryingMultipath(x, [0], [[1, double.NaN]]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.TimeVaryingMultipath(x, [0], [[1, new Complex(0, double.PositiveInfinity)]]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.TimeVaryingMultipath(x, [0], [null!]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.TimeVaryingMultipath(x, [0], null!));
    }

    [Fact]
    public void DopplerMultipathRejects()
    {
        Complex[] x = [1, Complex.ImaginaryOne];
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerMultipath(x, [], [], 10, 100, 1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerMultipath(x, [-1, 0], [0.5, 0.5], 10, 100, 1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerMultipath(x, [0, 1], [1.0], 10, 100, 1));
        Assert.Equal("powers", Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerMultipath(x, [0, 1], [1.0, -0.5], 10, 100, 1)).ParamName);
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerMultipath(x, [0, 1], [1.0, double.PositiveInfinity], 10, 100, 1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerMultipath(x, [0, 1], [1.0, double.NaN], 10, 100, 1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerMultipath(x, [0, 1], [0.5, 0.5], -1, 100, 1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerMultipath(x, [0, 1], [0.5, 0.5], 10, 0, 1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerMultipath(x, [0, 1], [0.5, 0.5], 10, 100, 1, 0));
        Assert.Equal("numSinusoids", Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerMultipath(x, [0, 1], [0.5, 0.5], 10, 100, 1, (1 << 20) + 1)).ParamName);
        Assert.ThrowsAny<ArgumentException>(() => Channel.DopplerMultipath(x, [0, 1], [0.5, 0.5], 10, 100, -1));
    }
}
