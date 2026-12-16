using Xunit;

namespace SignalForge.Tests;

/// <summary>Extended Hamming codes (conventions: Extended Hamming codes; ADR 0917).</summary>
public class ExtendedHammingTests
{
    private static byte[] Data(int seed, int n)
    {
        var rng = new Random(seed);
        return [.. Enumerable.Range(0, n).Select(_ => (byte)rng.Next(2))];
    }

    [Fact]
    public void ByHand()
    {
        Assert.Equal([0, 1, 1, 0, 0, 1, 1, 0], Coding.ExtendedHammingEncode([1, 0, 1, 1], 3));
        ExtendedHammingDecoding got = Coding.ExtendedHammingDecode([1, 0, 1, 0, 0, 1, 1, 0], 3);
        Assert.Equal([1, 0, 1, 1], got.Bits);
        Assert.Equal([2], got.Status);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void IsHammingPlusParity(int r)
    {
        int n = (1 << r) - 1;
        byte[] data = Data(r, 3 * (n - r));
        byte[] code = Coding.ExtendedHammingEncode(data, r);
        byte[] hamming = Coding.HammingEncode(data, r);
        for (int b = 0; b < 3; b++)
        {
            Assert.Equal(hamming[(b * n)..((b + 1) * n)], code[(b * (n + 1))..((b * (n + 1)) + n)]);
            Assert.Equal(0, code[(b * (n + 1))..((b + 1) * (n + 1))].Sum(v => v) % 2);
        }
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    public void EverySingleAndDoubleError(int r)
    {
        int size = 1 << r;
        byte[] data = Data(10 + r, size - 1 - r);
        byte[] word = Coding.ExtendedHammingEncode(data, r);
        ExtendedHammingDecoding clean = Coding.ExtendedHammingDecode(word, r);
        Assert.Equal(data, clean.Bits);
        Assert.Equal([0], clean.Status);
        int[] where = [.. Enumerable.Range(1, size - 1).Where(p => (p & (p - 1)) != 0).Select(p => p - 1)];
        for (int e1 = 0; e1 < size; e1++)
        {
            byte[] y = [.. word];
            y[e1] ^= 1;
            ExtendedHammingDecoding one = Coding.ExtendedHammingDecode(y, r);
            Assert.Equal(data, one.Bits);
            Assert.Equal([1], one.Status);
            for (int e2 = e1 + 1; e2 < size; e2++)
            {
                byte[] z = [.. y];
                z[e2] ^= 1;
                ExtendedHammingDecoding two = Coding.ExtendedHammingDecode(z, r);
                Assert.Equal([2], two.Status);
                Assert.Equal(where.Select(p => z[p]), two.Bits);
            }
        }
    }

    [Fact]
    public void DecodeLeavesInputAlone()
    {
        byte[] y = [0, 1, 1, 0, 1, 1, 1, 0];
        Coding.ExtendedHammingDecode(y, 3);
        Assert.Equal([0, 1, 1, 0, 1, 1, 1, 0], y);
    }

    [Fact]
    public void Empty()
    {
        Assert.Empty(Coding.ExtendedHammingEncode([], 3));
        Assert.Empty(Coding.ExtendedHammingDecode([], 3).Status);
    }

    public static TheoryData<byte[], int, string> BadEncode => new()
    {
        { [0, 2, 0, 1], 3, "bits" },
        { [0, 1, 0, 1], 1, "parityBits" },
        { [0, 1, 0, 1], 17, "parityBits" },
        { [0, 1, 0], 3, "bits" },
        { [3], 1, "bits" },
    };

    [Theory]
    [MemberData(nameof(BadEncode))]
    public void BadEncodeArguments(byte[] bits, int r, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.ExtendedHammingEncode(bits, r)).ParamName);

    public static TheoryData<byte[], int, string> BadDecode => new()
    {
        { [0, 1, 0, 1, 0, 0, 2, 0], 3, "bits" },
        { new byte[8], 0, "parityBits" },
        { new byte[7], 3, "bits" },
        { new byte[8], 17, "parityBits" },
    };

    [Theory]
    [MemberData(nameof(BadDecode))]
    public void BadDecodeArguments(byte[] bits, int r, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.ExtendedHammingDecode(bits, r)).ParamName);
}
