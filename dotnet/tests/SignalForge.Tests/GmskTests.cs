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
}
