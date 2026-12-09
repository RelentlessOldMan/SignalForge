using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>16-PSK map and demap (conventions: Bits and symbols, 16-PSK, Soft demapping; ADR 0782).</summary>
public class Psk16Tests
{
    private static readonly byte[] All =
        [.. Enumerable.Range(0, 16).SelectMany(m => Enumerable.Range(0, 4).Select(i => (byte)((m >> (3 - i)) & 1)))];

    private static double Normal(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());

    private static int Position(Complex z) => (((int)Math.Round(z.Phase / (Math.PI / 8)) % 16) + 16) % 16;

    [Fact]
    public void UnitCirclePositionsAndRoundTrip()
    {
        Complex[] z = Modulation.Psk16Map(All);
        Assert.Equal(16, z.Length);
        Assert.All(z, v => Assert.Equal(1.0, v.Magnitude, 1e-15));
        Assert.Equal([0, 1, 3, 2, 7, 6, 4, 5, 15, 14, 12, 13, 8, 9, 11, 10], z.Select(Position));
        Assert.Equal(All, Modulation.Psk16DemapHard(z));
    }

    [Fact]
    public void GrayNeighboursDifferInOneBit()
    {
        Complex[] z = Modulation.Psk16Map(All);
        var label = new int[16];
        for (int m = 0; m < 16; m++)
            label[Position(z[m])] = m;
        for (int k = 0; k < 16; k++)
            Assert.Equal(1, System.Numerics.BitOperations.PopCount((uint)(label[k] ^ label[(k + 1) % 16])));
    }

    [Fact]
    public void FirstThreeBitsAre8Psk()
    {
        // (p xor p >> 1) >> 1 is (p >> 1) xor (p >> 2): positions 2q and 2q + 1 carry 8-PSK's label of q in
        // their first three bits, so turned back by pi/16 each point decides it as 8-PSK
        Complex turn = Complex.FromPolarCoordinates(1, -Math.PI / 16);
        byte[] got = Modulation.Psk8DemapHard([.. Modulation.Psk16Map(All).Select(z => z * turn)]);
        Assert.Equal(Enumerable.Range(0, 16).SelectMany(m => All.Skip(4 * m).Take(3)), got);
    }

    [Fact]
    public void HardDecisionIsTheNearestPoint()
    {
        var rng = new Random(16);
        Complex[] points = Modulation.Psk16Map(All);
        Complex[] y = [.. Enumerable.Range(0, 2000).Select(_ => 0.8 * new Complex(Normal(rng), Normal(rng)))];
        byte[] got = Modulation.Psk16DemapHard(y);
        int clear = 0;
        for (int n = 0; n < y.Length; n++)
        {
            double[] d = [.. points.Select(p => (y[n] - p).Magnitude)];
            double[] sorted = [.. d.Order()];
            if (sorted[1] - sorted[0] <= 1e-9)
                continue;
            clear++;
            int m = Array.IndexOf(d, sorted[0]);
            for (int i = 0; i < 4; i++)
                Assert.Equal(All[4 * m + i], got[4 * n + i]);
        }
        Assert.True(clear > 1990);
    }

    [Fact]
    public void AngleEdgesAndSignedZeros()
    {
        byte[] got = Modulation.Psk16DemapHard([Complex.Zero, new Complex(-0.0, 0.0), new Complex(-2.0, -0.0), new Complex(0.0, -1.0)]);
        Assert.Equal([0, 0, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 0], got);
        double e = Math.PI / 16;
        Assert.Equal([0, 0, 0, 0, 0, 0, 0, 1],
            Modulation.Psk16DemapHard([Complex.FromPolarCoordinates(1, e - 1e-9), Complex.FromPolarCoordinates(1, e + 1e-9)]));
        Assert.Empty(Modulation.Psk16DemapHard([]));
    }

    [Fact]
    public void LlrSignIsTheHardDecisionAndScales()
    {
        var rng = new Random(4);
        Complex[] y = [.. Enumerable.Range(0, 500).Select(_ => 1.3 * new Complex(Normal(rng), Normal(rng)))];
        double[] llr = Modulation.Psk16DemapLlr(y, 0.1), half = Modulation.Psk16DemapLlr(y, 0.2);
        byte[] hard = Modulation.Psk16DemapHard(y);
        Assert.Equal(2000, llr.Length);
        for (int i = 0; i < llr.Length; i++)
        {
            if (Math.Abs(llr[i]) > 1e-9)
                Assert.Equal(llr[i] < 0, hard[i] == 1);
            Assert.Equal(llr[i] / 2, half[i], 1e-15 * Math.Abs(llr[i]));
        }
    }

    // High SNR: Ps tends to 2 Q(sqrt(2 Es/N0) sin(pi/16)) = erfc(sqrt(Es/N0) sin(pi/16)); about 5500
    // errors at 18 dB, 3 sigma 4 %.
    [Fact]
    public void SerMatchesTheNearestNeighbourBound()
    {
        var rng = new Random(160);
        const int n = 200_000;
        double es = Math.Pow(10, 1.8), sigma = Math.Sqrt(1 / es / 2);
        byte[] bits = [.. Enumerable.Range(0, 4 * n).Select(_ => (byte)rng.Next(2))];
        Complex[] z = Modulation.Psk16Map(bits);
        Complex[] y = [.. z.Select(v => v + sigma * new Complex(Normal(rng), Normal(rng)))];
        byte[] got = Modulation.Psk16DemapHard(y);
        int errors = 0;
        for (int s = 0; s < n; s++)
        {
            bool wrong = false;
            for (int i = 0; i < 4; i++)
                wrong |= got[4 * s + i] != bits[4 * s + i];
            errors += wrong ? 1 : 0;
        }
        // erfc(a) = 2 Q(sqrt 2 a), and QPSK's BER at Eb/N0 = a^2 is Q(sqrt 2 a)
        double a = Math.Sqrt(es) * Math.Sin(Math.PI / 16);
        double ps = 2 * Metrics.QpskBerTheory(10 * Math.Log10(a * a));
        Assert.InRange((double)errors / n, 0.95 * ps, 1.05 * ps);
    }

    [Fact]
    public void BadArguments()
    {
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Psk16Map([0, 1, 1]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Psk16Map([0, 0, 2, 0]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Psk16DemapHard([1.0, new Complex(0.0, double.NaN)]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Psk16DemapLlr([double.PositiveInfinity], 1.0));
        foreach (double n0 in new[] { 0.0, -1.0, double.PositiveInfinity, double.NaN })
            Assert.ThrowsAny<ArgumentException>(() => Modulation.Psk16DemapLlr([1.0], n0));
    }
}
