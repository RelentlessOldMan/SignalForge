using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Offset QPSK with rectangular pulses and its integrate-and-dump detector (conventions: Bits and
/// symbols, OQPSK; ADR 0781).</summary>
public class OqpskTests
{
    private static byte[] RandomBits(int seed, int n)
    {
        var rng = new Random(seed);
        return [.. Enumerable.Range(0, n).Select(_ => (byte)rng.Next(2))];
    }

    [Theory]
    [InlineData(2)]
    [InlineData(4)]
    [InlineData(6)]
    [InlineData(16)]
    public void OffsetRailsAndEnvelope(int sps)
    {
        byte[] bits = RandomBits(sps, 60);
        Complex[] x = Modulation.OqpskModulate(bits, sps);
        int half = sps / 2, n = 30;
        Assert.Equal(n * sps + half, x.Length);
        Complex[] s = Modulation.QpskMap(bits);
        for (int t = 0; t < x.Length; t++)
        {
            Assert.Equal(t < n * sps ? s[t / sps].Real : 0.0, x[t].Real);
            Assert.Equal(t >= half ? s[(t - half) / sps].Imaginary : 0.0, x[t].Imaginary);
            // I and Q never switch together, so the envelope stays at 1 between the half symbols
            if (t >= half && t < n * sps)
                Assert.Equal(1.0, x[t].Magnitude, 1e-15);
        }
    }

    [Theory]
    [InlineData(2)]
    [InlineData(4)]
    [InlineData(8)]
    public void RoundTripWithGain(int sps)
    {
        byte[] bits = RandomBits(sps + 9, 400);
        Complex[] x = Modulation.OqpskModulate(bits, sps);
        Assert.Equal(bits, Modulation.OqpskDemodulate([.. x.Select(v => 0.2 * v)], sps));
    }

    [Fact]
    public void OffsetIsNeeded()
    {
        // plain QPSK (no delay on Q) read as OQPSK: Q's window takes half of each neighbour, so a Q of -1
        // followed by +1 sums to 0 and decides bit 0
        byte[] bits = [0, 1, 0, 0];
        Complex[] s = Modulation.QpskMap(bits);
        Complex[] plain = [.. s.SelectMany(v => Enumerable.Repeat(v, 4)), 0, 0];
        Assert.Equal([0, 0, 0, 0], Modulation.OqpskDemodulate(plain, 4));
        Assert.Equal(bits, Modulation.OqpskDemodulate(Modulation.OqpskModulate(bits, 4), 4));
    }

    [Fact]
    public void TiesAndEmpty()
    {
        Assert.Equal([0, 0, 0, 0], Modulation.OqpskDemodulate(new Complex[10], 4));
        Assert.Empty(Modulation.OqpskModulate([], 4));
        Assert.Empty(Modulation.OqpskDemodulate([], 4));
    }

    // About 950 errors at 6 dB: 3 sigma is under 10 %.
    [Fact]
    public void MonteCarloIsQpskBer()
    {
        const int sps = 4;
        const double db = 6.0;
        byte[] bits = RandomBits(81, 400000);
        Complex[] y = Channel.Awgn(Modulation.OqpskModulate(bits, sps), db + 10 * Math.Log10(2), sps, 81, signalPower: 1.0);
        byte[] got = Modulation.OqpskDemodulate(y, sps);
        int errors = 0;
        for (int i = 0; i < bits.Length; i++)
            errors += got[i] != bits[i] ? 1 : 0;
        double pb = Metrics.QpskBerTheory(db);
        Assert.InRange((double)errors / bits.Length, 0.88 * pb, 1.12 * pb);
    }

    [Fact]
    public void BadArguments()
    {
        foreach (int sps in new[] { 0, 1, 3 })
        {
            Assert.ThrowsAny<ArgumentException>(() => Modulation.OqpskModulate([0, 1], sps));
            Assert.ThrowsAny<ArgumentException>(() => Modulation.OqpskDemodulate(new Complex[5], sps));
        }
        Assert.ThrowsAny<ArgumentException>(() => Modulation.OqpskModulate([0, 1, 1], 4));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.OqpskModulate([0, 2], 4));
        foreach (int size in new[] { 1, 2, 8 })
            Assert.ThrowsAny<ArgumentException>(() => Modulation.OqpskDemodulate(new Complex[size], 4));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.OqpskDemodulate([1, 1, double.NaN], 2));
    }
}
