using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Automatic gain control (conventions: Synchronization, Automatic gain control; ADR 0922).</summary>
public class AgcTests
{
    [Fact]
    public void ConstantEnvelopeClosedForm()
    {
        var x = Enumerable.Repeat(new Complex(0.3, -0.4), 60).ToArray();
        var r = Sync.Agc(x, 0.2);
        for (int n = 0; n < x.Length; n++)
        {
            double want = 2 - Math.Pow(0.9, n);
            Assert.Equal(want, r.Gains[n], 1e-12);
            Assert.Equal(want * 0.3, r.Samples[n].Real, 1e-12);
            Assert.Equal(want * -0.4, r.Samples[n].Imaginary, 1e-12);
        }
    }

    [Fact]
    public void SettlesOnTheReference()
    {
        var x = new Complex[6000];
        for (int n = 0; n < x.Length; n++)
            x[n] = Complex.FromPolarCoordinates(0.01, 0.37 * n);
        var r = Sync.Agc(x, 0.5, reference: 0.8);
        Assert.Equal(0.8, r.Samples[^1].Magnitude, 1e-9);
        Assert.Equal(80, r.Gains[^1], 1e-7);
    }

    [Fact]
    public void UpperLimitHolds()
    {
        var r = Sync.Agc(Enumerable.Repeat(1e-3, 30).ToArray(), 0.5, maxGain: 7);
        int first = Array.IndexOf(r.Gains, 7.0);
        Assert.True(first > 0);
        Assert.All(r.Gains[first..], g => Assert.Equal(7.0, g));
    }

    [Fact]
    public void FloorAtZeroAndStepByHand()
    {
        var r = Sync.Agc([1.0, -1.0, 2.0, 0.5], 3, reference: 0);
        Assert.Equal([1.0, 0.0, 0.0, 0.0], r.Gains);
        var s = Sync.Agc([new Complex(3, 4), 1], 0.01, gain: 2);
        Assert.Equal(new Complex(6, 8), s.Samples[0]);
        Assert.Equal(1.91, s.Gains[1], 1e-15);
    }

    [Fact]
    public void RateZeroAndEmpty()
    {
        var r = Sync.Agc([0.5, -2.0], 0, gain: 2.5);
        Assert.Equal([2.5, 2.5], r.Gains);
        Assert.Equal(new Complex(-5, 0), r.Samples[1]);
        var e = Sync.Agc(ReadOnlySpan<double>.Empty, 0.1);
        Assert.Empty(e.Samples);
        Assert.Empty(e.Gains);
        Assert.Equal([2.0], Sync.Agc([1.0], 0.1, gain: 2, maxGain: 2).Gains);
    }

    [Fact]
    public void BadArguments()
    {
        Assert.Throws<ArgumentException>(() => Sync.Agc([1.0, double.NaN], 0.1));
        Assert.Throws<ArgumentException>(() => Sync.Agc([new Complex(1, double.PositiveInfinity)], 0.1));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Agc([1.0], -0.1));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Agc([1.0], double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Agc([1.0], 0.1, reference: -1));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Agc([1.0], 0.1, reference: double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Agc([1.0], 0.1, gain: -1));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Agc([1.0], 0.1, maxGain: 0));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Agc([1.0], 0.1, maxGain: double.PositiveInfinity));
        var e = Assert.ThrowsAny<ArgumentException>(() => Sync.Agc([1.0], 0.1, gain: 3, maxGain: 2));
        Assert.Equal("gain", e.ParamName);
        e = Assert.ThrowsAny<ArgumentException>(() => Sync.Agc([1.0], -1, reference: -1));
        Assert.Equal("rate", e.ParamName);
    }
}
