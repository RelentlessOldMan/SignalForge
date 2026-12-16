using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>GMSK: the modulator and its differential detector (conventions: Bits and symbols, GMSK;
/// ADRs 0861, 0862).</summary>
public class GmskTests
{
    private static byte[] RandomBits(int seed, int n)
    {
        var rng = new Random(seed);
        return [.. Enumerable.Range(0, n).Select(_ => (byte)rng.Next(2))];
    }

    private static double MaxDiff(Complex[] a, Complex[] b)
    {
        Assert.Equal(a.Length, b.Length);
        // Math.Max keeps a NaN, where Enumerable.Max would skip it
        return a.Zip(b, (u, v) => (u - v).Magnitude).Aggregate(0.0, Math.Max);
    }

    [Theory]
    [InlineData(1, 0.3)]
    [InlineData(2, 0.5)]
    [InlineData(4, 0.25)]
    [InlineData(8, 0.3)]
    [InlineData(3, 0.05)]
    public void UnitAmplitudeAndLength(int sps, double bt)
    {
        Complex[] x = Modulation.GmskModulate(RandomBits(sps, 40), sps, bt);
        Assert.Equal(40 * sps, x.Length);
        Assert.All(x, v => Assert.True(Math.Abs(v.Magnitude - 1) < 1e-14));
    }

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(4)]
    [InlineData(7)]
    public void WideFilterIsMsk(int sps)
    {
        byte[] bits = RandomBits(sps + 10, 60);
        // at BT = 1e6 the pulse leaks 1e-7 of a symbol; at 1e300 nothing
        Assert.True(MaxDiff(Modulation.GmskModulate(bits, sps, 1e6), Modulation.MskModulate(bits, sps)) < 1e-6);
        Assert.True(MaxDiff(Modulation.GmskModulate(bits, sps, 1e300), Modulation.MskModulate(bits, sps)) < 1e-12);
    }

    [Theory]
    [InlineData(0.25)]
    [InlineData(0.3)]
    [InlineData(0.5)]
    [InlineData(1.0)]
    public void InvertedBitsConjugate(double bt)
    {
        byte[] bits = RandomBits(3, 33);
        byte[] inverted = [.. bits.Select(b => (byte)(1 - b))];
        Complex[] x = Modulation.GmskModulate(bits, 4, bt);
        Assert.True(MaxDiff(Modulation.GmskModulate(inverted, 4, bt), [.. x.Select(Complex.Conjugate)]) < 1e-12);
    }

    [Fact]
    public void ByHand()
    {
        // one bit: 2q(0) = 1/2 at its centre, so the phase there is pi/4
        Complex[] x = Modulation.GmskModulate([1], 2, 0.3);
        Assert.True((x[1] - new Complex(Math.Sqrt(0.5), Math.Sqrt(0.5))).Magnitude < 1e-15);
        // deep in a run of ones every symbol turns the phase a quarter turn
        Complex[] y = Modulation.GmskModulate([.. Enumerable.Repeat((byte)1, 40)], 4, 0.3);
        for (int n = 80; n < 112; n++)
            Assert.True((y[n + 4] / y[n] - Complex.ImaginaryOne).Magnitude < 1e-13);
        Assert.Empty(Modulation.GmskModulate([], 4, 0.3));
    }

    [Theory]
    [InlineData(4, 0.0)]
    [InlineData(4, -0.3)]
    [InlineData(4, double.PositiveInfinity)]
    [InlineData(4, double.NaN)]
    [InlineData(4, 1e308)]
    [InlineData(0, 0.3)]
    public void BadArguments(int sps, double bt)
    {
        string name = sps < 1 ? "samplesPerSymbol" : "bt";
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Modulation.GmskModulate([1], sps, bt)).ParamName);
    }

    [Fact]
    public void BtTooLargeBeforeBits()
    {
        // ADR 0904: c = 2π·bt/√ln 2 past the doubles is checked with bt, before the bits
        Assert.Equal("bt", Assert.ThrowsAny<ArgumentException>(() => Modulation.GmskModulate([], 4, 1e308)).ParamName);
        Assert.Equal("bt", Assert.ThrowsAny<ArgumentException>(() => Modulation.GmskModulate([2], 4, 1e308)).ParamName);
    }

    [Fact]
    public void BadBit() =>
        Assert.Equal("bits", Assert.ThrowsAny<ArgumentException>(() => Modulation.GmskModulate([1, 2], 4, 0.3)).ParamName);

    [Theory]
    [InlineData(2, 0.5)]
    [InlineData(3, 0.3)]
    [InlineData(4, 0.3)]
    [InlineData(8, 0.25)]
    [InlineData(4, 0.2)]
    public void RoundTripAnyGainAndPhase(int sps, double bt)
    {
        byte[] bits = RandomBits(sps, 200);
        Complex[] x = Modulation.GmskModulate(bits, sps, bt);
        Assert.Equal(bits, Modulation.GmskDemodulate(x, sps));
        // the detector needs no phase reference and no gain
        Complex turn = Complex.FromPolarCoordinates(0.01, 2.1);
        Assert.Equal(bits, Modulation.GmskDemodulate([.. x.Select(v => turn * v)], sps));
        Assert.Equal(bits, Modulation.GmskDemodulate(Modulation.MskModulate(bits, sps), sps));
    }

    [Fact]
    public void DemodulateByHand()
    {
        double r = Math.Sqrt(0.5);
        Complex[] x = [1, Complex.ImaginaryOne, Complex.ImaginaryOne, 1, -1, new(r, -r), 1, 1];
        Assert.Equal([1, 0, 1, 0], Modulation.GmskDemodulate(x, 2));
        Assert.Equal([0, 0], Modulation.GmskDemodulate(new Complex[6], 3));
        Assert.Empty(Modulation.GmskDemodulate([], 2));
    }

    [Fact]
    public void DemodulateBadArguments()
    {
        Assert.Equal("samplesPerSymbol", Assert.ThrowsAny<ArgumentException>(() => Modulation.GmskDemodulate([1, 1], 1)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Modulation.GmskDemodulate([1, 1, 1], 2)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(
            () => Modulation.GmskDemodulate([1, double.PositiveInfinity], 2)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(
            () => Modulation.GmskDemodulate([new(1, double.NaN), 1], 2)).ParamName);
    }

    [Theory]
    [InlineData(1, 0.3)]
    [InlineData(4, 0.5)]
    [InlineData(8, 0.25)]
    public void GfskAtHalfIsGmsk(int sps, double bt)
    {
        byte[] bits = RandomBits(sps, 40);
        Assert.Equal(Modulation.GmskModulate(bits, sps, bt), Modulation.GfskModulate(bits, sps, bt, 0.5));
    }

    [Theory]
    [InlineData(4, 0.5, 0.32)]
    [InlineData(2, 0.3, 0.7)]
    [InlineData(8, 0.25, 1.5)]
    public void GfskScalesThePhase(int sps, double bt, double h)
    {
        byte[] bits = RandomBits(sps, 40);
        Complex[] x = Modulation.GfskModulate(bits, sps, bt, h);
        Complex[] g = Modulation.GmskModulate(bits, sps, bt);
        // the phase is GMSK's, unwrapped, times 2h
        double phase = 0;
        var expected = new Complex[g.Length];
        for (int n = 0; n < g.Length; n++)
        {
            if (n > 0)
                phase += (g[n] * Complex.Conjugate(g[n - 1])).Phase;
            else
                phase = g[0].Phase;
            expected[n] = Complex.FromPolarCoordinates(1, 2 * h * phase);
        }
        Assert.True(MaxDiff(expected, x) < 1e-12);
    }

    [Theory]
    [InlineData(4, 0.5, 0.32)]
    [InlineData(2, 0.3, 0.7)]
    [InlineData(8, 0.5, 0.25)]
    public void GfskDetectedDifferentially(int sps, double bt, double h)
    {
        byte[] bits = RandomBits(sps, 200);
        Assert.Equal(bits, Modulation.GmskDemodulate(Modulation.GfskModulate(bits, sps, bt, h), sps));
    }

    [Theory]
    [InlineData(4, 0.5, 0.0, "modulationIndex")]
    [InlineData(4, 0.5, -0.32, "modulationIndex")]
    [InlineData(4, 0.5, double.PositiveInfinity, "modulationIndex")]
    [InlineData(4, 0.5, double.NaN, "modulationIndex")]
    [InlineData(4, 0.0, 0.32, "bt")]
    [InlineData(4, 1e308, 0.32, "bt")]
    [InlineData(0, 0.5, 0.32, "samplesPerSymbol")]
    public void GfskBadArguments(int sps, double bt, double h, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Modulation.GfskModulate([1, 0], sps, bt, h)).ParamName);


    [Fact]
    public void GfskPhaseOverflowRejected()
    {
        // ADR 0865: where (π·h)·N overflows the samples were NaN
        byte[] ones = [1, 1, 1, 1, 1, 1, 1, 1];
        Assert.Equal("modulationIndex", Assert.ThrowsAny<ArgumentException>(() => Modulation.GfskModulate(ones, 4, 0.5, 1e307)).ParamName);
        Assert.All(Modulation.GfskModulate(ones.AsSpan(0, 4), 4, 0.5, 1e307), z => Assert.True(double.IsFinite(z.Real)));
    }
    [Theory]
    [InlineData(-1000)]
    [InlineData(-600)]
    [InlineData(600)]
    [InlineData(1000)]
    public void DemodulateAnyScale(int k)
    {
        // ADR 0880: the products overflowed to inf - inf or underflowed to 0
        double r = Math.Sqrt(0.5), s = Math.ScaleB(1.0, k);
        Complex[] x = [1, Complex.ImaginaryOne, Complex.ImaginaryOne, 1, -1, new(r, -r), 1, 1];
        Assert.Equal([1, 0, 1, 0], Modulation.GmskDemodulate([.. x.Select(v => v * s)], 2));
        Assert.Equal([1], Modulation.GmskDemodulate([s, new Complex(s, Math.ScaleB(1.0, -k))], 2));
        // Im((1 + 2i) conj(1 + i)) = 2 - 1: both terms overflow, or both underflow
        Assert.Equal([1], Modulation.GmskDemodulate([new Complex(s, s), new Complex(s, 2 * s)], 2));
    }
    [Theory]
    [InlineData(double.Epsilon)]
    [InlineData(1e-310)]
    [InlineData(1e-300)]
    public void NarrowFilterIsFlat(double bt)
    {
        // ADR 0896: every pulse is 1/2 to within c, so the phase is pi h sum(a)/2 at every sample
        byte[] bits = [1, 0, 1, 1, 0, 1];
        Assert.All(Modulation.GmskModulate(bits, 3, bt), v => Assert.True((v - Complex.FromPolarCoordinates(1, Math.PI / 2)).Magnitude < 1e-12));
        Assert.All(Modulation.GfskModulate(bits, 3, bt, 0.32), v => Assert.True((v - Complex.FromPolarCoordinates(1, Math.PI * 0.32)).Magnitude < 1e-12));
    }
}
