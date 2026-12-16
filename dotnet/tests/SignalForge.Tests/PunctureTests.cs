using Xunit;

namespace SignalForge.Tests;

/// <summary>Puncturing and depuncturing (conventions: Puncturing; ADR 0910).</summary>
public class PunctureTests
{
    private static readonly byte[] R23 = [1, 1, 0, 1];
    private static readonly byte[] R34 = [1, 1, 0, 1, 1, 0];
    private static readonly int[] Gens = [121, 91];

    [Fact]
    public void KeepsPatternPositions()
    {
        Assert.Equal([1, 0, 1, 0, 0, 0], Coding.Puncture([1, 0, 1, 1, 0, 0, 1, 0], R23));
        Assert.Equal([0, 1, 0, 1], Coding.Puncture([0, 1, 1, 0, 1], R23));
        Assert.Equal([1], Coding.Puncture([1, 0, 1], [1, 0, 0, 1, 1]));
        Assert.Empty(Coding.Puncture([], R23));
    }

    [Fact]
    public void DepunctureInsertsErasures()
    {
        Assert.Equal([0.5, -1.25, 0.0, 2.0, -0.75, 1.0, 0.0, 3.0], Coding.Depuncture([0.5, -1.25, 2.0, -0.75, 1.0, 3.0], R23, 8));
        Assert.Equal([1.0, -1.0, 0.0], Coding.Depuncture([1.0, -1.0], R23, 3));
        Assert.Empty(Coding.Depuncture([], R23, 0));
        Assert.Equal([double.PositiveInfinity, 0.0, -1.0], Coding.Depuncture([double.PositiveInfinity, -1.0], [1, 0, 1], 3));
    }

    [Fact]
    public void PuncturedCodeDecodes()
    {
        var rng = new Random(7);
        byte[] msg = [.. Enumerable.Range(0, 120).Select(_ => (byte)rng.Next(2))];
        foreach (byte[] pattern in new[] { R23, R34 })
        {
            byte[] code = Coding.ConvolutionalEncode(msg, 7, Gens);
            byte[] sent = Coding.Puncture(code, pattern);
            Assert.True(sent.Length < code.Length);
            double[] llrs = Coding.Depuncture([.. sent.Select(b => 1.0 - (2.0 * b))], pattern, code.Length);
            Assert.Equal(msg, Coding.ViterbiDecodeSoft(llrs, 7, Gens));
        }
    }

    public static TheoryData<byte[], byte[], string> PunctureBad => new()
    {
        { [0, 2, 1], R23, "bits" },
        { [0, 1], [], "pattern" },
        { [0, 1], [0, 0, 0], "pattern" },
        { [0, 1], [1, 2], "pattern" },
        { [3], [], "bits" },
    };

    [Theory]
    [MemberData(nameof(PunctureBad))]
    public void PunctureBadArguments(byte[] bits, byte[] pattern, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.Puncture(bits, pattern)).ParamName);

    public static TheoryData<double[], byte[], int, string> DepunctureBad => new()
    {
        { [1.0, 2.0, 3.0], R23, 3, "llrs" },
        { [1.0], R23, 3, "llrs" },
        { [], R23, -1, "length" },
        { [], [], 0, "pattern" },
        { [], [0], 0, "pattern" },
        { [1.0], [2], 1, "pattern" },
        { [], [], -1, "pattern" },
        { [1.0], [1], -1, "length" },
    };

    [Theory]
    [MemberData(nameof(DepunctureBad))]
    public void DepunctureBadArguments(double[] llrs, byte[] pattern, int length, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.Depuncture(llrs, pattern, length)).ParamName);
}
