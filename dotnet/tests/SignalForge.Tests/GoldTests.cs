using Xunit;

namespace SignalForge.Tests;

/// <summary>LFSR sequences and Gold codes (conventions: LFSR sequences and Gold codes; ADR 0909).</summary>
public class GoldTests
{
    private const long G1 = (1L << 10) | (1L << 3) | 1;
    private const long G2 = (1L << 10) | (1L << 9) | (1L << 8) | (1L << 6) | (1L << 3) | (1L << 2) | 1;
    private const long P5A = 37, P5B = 61;
    private static readonly int[] Shifts = [0, 1, 7, 20];

    private static int[] Cyclic(byte[] a, byte[] b) =>
        [.. Enumerable.Range(0, a.Length).Select(k => Enumerable.Range(0, a.Length)
            .Sum(t => (1 - (2 * a[t])) * (1 - (2 * b[(((t - k) % a.Length) + a.Length) % a.Length]))))];

    [Fact]
    public void MatchesPrbs()
    {
        foreach (var (m, k) in new[] { (7, 6), (9, 5), (11, 9), (15, 14) })
        {
            long poly = (1L << m) | (1L << k) | 1;
            Assert.Equal(Waveforms.Prbs(m, 300), Waveforms.LfsrSequence(poly, 300));
            Assert.Equal(Waveforms.Prbs(m, 50, 5), Waveforms.LfsrSequence(poly, 50, 5));
        }
    }

    [Fact]
    public void SeedIsTheFirstBits() =>
        Assert.Equal([1, 0, 1, 1, 0, 0, 1, 1, 1, 0], Waveforms.LfsrSequence(G1, 10, 0b1011001110));

    [Fact]
    public void PrimitiveHasFullPeriodAndBalance()
    {
        foreach (long poly in new[] { G1, G2, P5A, P5B, 137L })
        {
            int m = 63 - System.Numerics.BitOperations.LeadingZeroCount((ulong)poly), n = (1 << m) - 1;
            byte[] a = Waveforms.LfsrSequence(poly, 2 * n);
            Assert.Equal(a[..n], a[n..]);
            Assert.Equal(1 << (m - 1), a[..n].Sum(b => b));
            int[] r = Cyclic(a[..n], a[..n]);
            Assert.Equal(n, r[0]);
            Assert.All(r[1..], v => Assert.Equal(-1, v));
        }
    }

    [Fact]
    public void GpsFirstChips()
    {
        // IS-GPS-200: the C/A code's first 10 chips, octal 1440, 1620, 1133, 1131 and 1712
        foreach (var (delay, first) in new[] { (5, 800), (6, 912), (17, 603), (139, 601), (862, 970) })
        {
            byte[] c = Waveforms.GoldCode(G1, G2, delay);
            Assert.Equal(1023, c.Length);
            Assert.Equal(first, c[..10].Aggregate(0, (v, b) => (2 * v) + b));
        }
    }

    [Fact]
    public void PreferredPairThreeValued()
    {
        foreach (var (p1, p2, t) in new[] { (G1, G2, 65), (P5A, P5B, 9) })
        {
            byte[][] codes = [.. Shifts.Select(s => Waveforms.GoldCode(p1, p2, s))];
            for (int i = 0; i < codes.Length; i++)
            {
                for (int j = i + 1; j < codes.Length; j++)
                    Assert.All(Cyclic(codes[i], codes[j]), v => Assert.Contains(v, new[] { -1, -t, t - 2 }));
            }
        }
    }

    [Fact]
    public void GoldIsXorOfSequences()
    {
        byte[] a = Waveforms.LfsrSequence(P5A, 31), b = Waveforms.LfsrSequence(P5B, 31);
        foreach (int s in new[] { 0, 1, 30 })
        {
            byte[] c = Waveforms.GoldCode(P5A, P5B, s);
            for (int t = 0; t < 31; t++)
                Assert.Equal(a[t] ^ b[(t - s + 31) % 31], c[t]);
        }
    }

    public static TheoryData<long, int, long?, string> LfsrBad => new()
    {
        { 6, 4, null, "poly" },
        { 1, 4, null, "poly" },
        { 0, 4, null, "poly" },
        { -3, 4, null, "poly" },
        { (1L << 31) | 1, 4, null, "poly" },
        { 11, -1, null, "numBits" },
        { 11, 4, 0, "seed" },
        { 11, 4, 8, "seed" },
        { 11, 4, -1, "seed" },
        { 6, -1, null, "poly" },
        { 11, -1, 0, "numBits" },
    };

    [Theory]
    [MemberData(nameof(LfsrBad))]
    public void LfsrBadArguments(long poly, int n, long? seed, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Waveforms.LfsrSequence(poly, n, seed)).ParamName);

    public static TheoryData<long, long, long, string> GoldBad => new()
    {
        { 6, 7, 0, "poly1" },
        { 7, 6, 0, "poly2" },
        { 3, 3, 0, "poly1" },
        { (1L << 25) | 1, (1L << 25) | 1, 0, "poly1" },
        { 7, 11, 0, "poly2" },
        { 11, 7, 0, "poly2" },
        { 7, 7, 3, "shift" },
        { 7, 7, -1, "shift" },
        { 6, 11, 0, "poly1" },
        { 7, 11, -1, "poly2" },
    };

    [Theory]
    [MemberData(nameof(GoldBad))]
    public void GoldBadArguments(long p1, long p2, long shift, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Waveforms.GoldCode(p1, p2, shift)).ParamName);
}
