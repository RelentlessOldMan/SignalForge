using Xunit;

namespace SignalForge.Tests;

/// <summary>Hamming codes (conventions: Hamming codes; ADR 0914).</summary>
public class HammingCodeTests
{
    [Fact]
    public void Hamming74ByHand()
    {
        Assert.Equal([0, 1, 1, 0, 0, 1, 1], Coding.HammingEncode([1, 0, 1, 1], 3));
        Assert.Equal([1, 0, 1, 1], Coding.HammingDecode([0, 1, 1, 0, 0, 1, 1], 3));
        Assert.Equal([1, 0, 1, 1], Coding.HammingDecode([0, 1, 1, 0, 1, 1, 1], 3));
    }

    [Fact]
    public void RepetitionCode()
    {
        Assert.Equal([1, 1, 1, 0, 0, 0], Coding.HammingEncode([1, 0], 2));
        Assert.Equal([1, 0], Coding.HammingDecode([1, 0, 1, 0, 0, 1], 2));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    [InlineData(8)]
    public void CorrectsEverySingleError(int r)
    {
        int n = (1 << r) - 1, k = n - r;
        var rng = new Random(r);
        byte[] data = [.. Enumerable.Range(0, 3 * k).Select(_ => (byte)rng.Next(2))];
        byte[] code = Coding.HammingEncode(data, r);
        Assert.Equal(3 * n, code.Length);
        Assert.Equal(data, Coding.HammingDecode(code, r));
        for (int i = 0; i < n; i++)
        {
            byte[] y = [.. code];
            y[i] ^= 1;
            y[n + (i * 7 % n)] ^= 1;
            Assert.Equal(data, Coding.HammingDecode(y, r));
        }
    }

    [Fact]
    public void ParityChecksHold()
    {
        var rng = new Random(1);
        foreach (int r in new[] { 3, 4, 6 })
        {
            int n = (1 << r) - 1;
            byte[] data = [.. Enumerable.Range(0, n - r).Select(_ => (byte)rng.Next(2))];
            byte[] c = Coding.HammingEncode(data, r);
            Assert.Equal(0, Enumerable.Range(1, n).Where(p => c[p - 1] == 1).Aggregate(0, (s, p) => s ^ p));
            Assert.Equal(data, Enumerable.Range(1, n).Where(p => (p & (p - 1)) != 0).Select(p => c[p - 1]));
        }
    }

    [Fact]
    public void DoubleErrorMiscorrects()
    {
        byte[] c = Coding.HammingEncode([0, 0, 0, 0], 3);
        c[0] ^= 1;
        c[1] ^= 1;
        Assert.NotEqual([0, 0, 0, 0], Coding.HammingDecode(c, 3));
    }

    [Fact]
    public void Empty()
    {
        Assert.Empty(Coding.HammingEncode([], 3));
        Assert.Empty(Coding.HammingDecode([], 16));
    }

    public static TheoryData<bool, byte[], int, string> Bad => new()
    {
        { true, [0, 2, 0, 1], 3, "bits" },
        { true, [0, 1, 0, 1], 1, "parityBits" },
        { true, [0, 1, 0, 1], 17, "parityBits" },
        { true, [0, 1, 0], 3, "bits" },
        { true, [0, 1, 0, 1, 1], 3, "bits" },
        { false, [0, 1, 0, 1, 0, 0, 2], 3, "bits" },
        { false, [0, 1, 0, 1, 0, 0, 1], 0, "parityBits" },
        { false, [0, 1, 0, 1], 3, "bits" },
        { false, [0, 1, 0, 1, 0, 0, 1, 1], 3, "bits" },
        { false, [2], 1, "bits" },
        { false, [0], 1, "parityBits" },
    };

    [Theory]
    [MemberData(nameof(Bad))]
    public void BadArguments(bool encode, byte[] bits, int r, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(
            () => encode ? Coding.HammingEncode(bits, r) : Coding.HammingDecode(bits, r)).ParamName);
}
