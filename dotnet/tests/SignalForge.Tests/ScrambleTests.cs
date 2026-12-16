using Xunit;

namespace SignalForge.Tests;

/// <summary>Self-synchronizing scramblers (conventions: Scramblers; ADR 0912).</summary>
public class ScrambleTests
{
    private const long V34 = (1L << 23) | (1L << 18) | 1;
    private const long Atm = (1L << 43) | 1;
    private const long BaseR = (1L << 58) | (1L << 39) | 1;
    private static readonly long[] Polys = [11, V34, Atm, BaseR];

    private static byte[] RandomBits(int seed, int n)
    {
        var rng = new Random(seed);
        return [.. Enumerable.Range(0, n).Select(_ => (byte)rng.Next(2))];
    }

    [Fact]
    public void ByHand()
    {
        Assert.Equal([1, 1, 1, 1, 1, 0], Coding.Scramble([1, 0, 0, 1, 1, 0], 11));
        Assert.Equal([1, 0, 0, 1, 1, 0], Coding.Descramble([1, 1, 1, 1, 1, 0], 11));
        Assert.Equal([1, 1, 1], Coding.Scramble([0, 0, 0], 11, 4));
    }

    [Fact]
    public void ZerosContinueTheLfsr()
    {
        foreach (var (poly, seed) in new[] { (1033L, 0b1011001110L), (V34, 12345L), (11L, 1L) })
        {
            int m = 63 - System.Numerics.BitOperations.LeadingZeroCount((ulong)poly);
            Assert.Equal(Waveforms.LfsrSequence(poly, m + 200, seed)[m..], Coding.Scramble(new byte[200], poly, seed));
        }
    }

    [Fact]
    public void RoundTrip()
    {
        byte[] x = RandomBits(3, 500);
        foreach (long poly in Polys)
        {
            foreach (long seed in new long[] { 0, 1, 5 })
                Assert.Equal(x, Coding.Descramble(Coding.Scramble(x, poly, seed), poly, seed));
        }
    }

    [Fact]
    public void DescramblerSelfSynchronizes()
    {
        byte[] x = RandomBits(4, 300);
        foreach (long poly in new[] { V34, Atm })
        {
            int m = 63 - System.Numerics.BitOperations.LeadingZeroCount((ulong)poly);
            byte[] got = Coding.Descramble(Coding.Scramble(x, poly, 987), poly);
            Assert.Equal(x[m..], got[m..]);
            Assert.NotEqual(x[..m], got[..m]);
        }
    }

    [Fact]
    public void ErrorMultiplication()
    {
        byte[] x = RandomBits(6, 200);
        byte[] y = Coding.Scramble(x, V34);
        y[50] ^= 1;
        byte[] got = Coding.Descramble(y, V34);
        Assert.Equal([50, 68, 73], Enumerable.Range(0, x.Length).Where(i => got[i] != x[i]));
    }

    [Fact]
    public void Widest()
    {
        long poly = (1L << 62) | 1, seed = (1L << 62) - 1;
        byte[] x = [.. Enumerable.Repeat((byte)1, 70)];
        Assert.Equal(x, Coding.Descramble(Coding.Scramble(x, poly, seed), poly, seed));
    }

    public static TheoryData<byte[], long, long, string> Bad => new()
    {
        { [0, 2], 11, 0, "bits" },
        { [0, 1], 10, 0, "poly" },
        { [0, 1], 1, 0, "poly" },
        { [0, 1], -1, 0, "poly" },
        { [0, 1], long.MinValue + 1, 0, "poly" },
        { [0, 1], 11, 8, "seed" },
        { [0, 1], 11, -1, "seed" },
        { [2], 10, 0, "bits" },
        { [0], 10, -1, "poly" },
    };

    [Theory]
    [MemberData(nameof(Bad))]
    public void BadArguments(byte[] bits, long poly, long seed, string name)
    {
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.Scramble(bits, poly, seed)).ParamName);
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.Descramble(bits, poly, seed)).ParamName);
    }
}
