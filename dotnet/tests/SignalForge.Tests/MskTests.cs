using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>MSK: the modulator, its coherent detector and its bit error rate (conventions: Bits and symbols,
/// MSK; MSK BER theory; ADR 0780).</summary>
public class MskTests
{
    private static byte[] RandomBits(int seed, int n)
    {
        var rng = new Random(seed);
        return [.. Enumerable.Range(0, n).Select(_ => (byte)rng.Next(2))];
    }

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(8)]
    public void IsBinaryFskAtHalfIndex(int sps)
    {
        byte[] bits = RandomBits(sps, 50);
        Complex[] x = Modulation.MskModulate(bits, sps);
        Assert.Equal(Modulation.FskModulate(bits, 2, sps, 0.5), x);
        // each bit turns the phase a quarter turn, up for 1 and down for 0
        int turns = 0;
        for (int i = 0; i < bits.Length; i++)
        {
            Complex want = Complex.FromPolarCoordinates(1, Math.PI / 2 * turns);
            Assert.True((x[i * sps] - want).Magnitude < 1e-12);
            turns += 2 * bits[i] - 1;
        }
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(8)]
    [InlineData(16)]
    public void RoundTripWithGain(int sps)
    {
        byte[] bits = RandomBits(sps + 20, 301);
        Complex[] x = Modulation.MskModulate(bits, sps);
        Assert.Equal(bits, Modulation.MskDemodulate([.. x.Select(v => 0.3 * v)], sps));
        // a phase of pi flips every decision but the first, taken as +1, so only bit 0 flips
        byte[] flipped = [.. bits];
        flipped[0] ^= 1;
        Assert.Equal(flipped, Modulation.MskDemodulate([.. x.Select(v => -v)], sps));
    }

    [Fact]
    public void OneBoundaryFlipsTwoBits()
    {
        byte[] bits = [1, 1, 0, 1, 0, 0, 1, 0];
        for (int k = 1; k < 8; k++)
        {
            Complex[] x = Modulation.MskModulate(bits, 4);
            for (int i = 4 * k - 3; i < 4 * k + 4; i++) // odd boundaries are read on Q, even ones on I
                x[i] = k % 2 == 1 ? Complex.Conjugate(x[i]) : -Complex.Conjugate(x[i]);
            byte[] want = [.. bits];
            want[k - 1] ^= 1;
            want[k] ^= 1;
            Assert.Equal(want, Modulation.MskDemodulate(x, 4));
        }
    }

    [Fact]
    public void TiesDecidePlusOne()
    {
        Assert.Equal([1, 0, 1, 0], Modulation.MskDemodulate(new Complex[12], 3));
        Assert.Equal([1, 0], Modulation.MskDemodulate([1, 1, 1, 1], 2));
        Assert.Empty(Modulation.MskDemodulate([], 4));
    }

    // About 960 errors at 6 dB: 3 sigma is under 10 %.
    [Fact]
    public void MonteCarloMatchesTheory()
    {
        const int sps = 4;
        const double db = 6.0;
        byte[] bits = RandomBits(80, 200000);
        Complex[] y = Channel.Awgn(Modulation.MskModulate(bits, sps), db, sps, 80, signalPower: 1.0);
        byte[] got = Modulation.MskDemodulate(y, sps);
        int errors = 0;
        for (int i = 0; i < bits.Length; i++)
            errors += got[i] != bits[i] ? 1 : 0;
        double pb = Metrics.MskBerTheory(db);
        Assert.InRange((double)errors / bits.Length, 0.88 * pb, 1.12 * pb);
    }

    [Fact]
    public void Theory()
    {
        Assert.Equal(0.1449277, Metrics.MskBerTheory(0.0), 1e-7); // p = erfc(1)/2, by hand
        Assert.Equal(0.5, Metrics.MskBerTheory(double.NegativeInfinity));
        Assert.Equal(0.0, Metrics.MskBerTheory(double.PositiveInfinity));
        foreach (double db in new[] { -10.0, 0.0, 6.0, 10.0 }) // differential decoding doubles errors at most
        {
            Assert.True(Metrics.QpskBerTheory(db) < Metrics.MskBerTheory(db));
            Assert.True(Metrics.MskBerTheory(db) < 2 * Metrics.QpskBerTheory(db));
        }
    }

    [Fact]
    public void BadArguments()
    {
        Assert.ThrowsAny<ArgumentException>(() => Modulation.MskModulate([0], 0));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.MskModulate([0, 2], 4));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.MskDemodulate([1, 1, 1, 1], 1));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.MskDemodulate(new Complex[5], 2));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.MskDemodulate([1, double.NaN], 2));
        Assert.ThrowsAny<ArgumentException>(() => Metrics.MskBerTheory(double.NaN));
    }
}
