using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Block interleaving (conventions: Block interleaving; ADR 0911).</summary>
public class InterleaveTests
{
    [Fact]
    public void WritesRowsReadsColumns()
    {
        Assert.Equal([0, 3, 1, 4, 2, 5], Coding.BlockInterleave<int>([0, 1, 2, 3, 4, 5], 2, 3));
        Assert.Equal([0, 4, 8, 1, 5, 9, 2, 6, 10, 3, 7, 11], Coding.BlockInterleave<int>([.. Enumerable.Range(0, 12)], 3, 4));
        Assert.Empty(Coding.BlockInterleave<double>([], 3, 5));
    }

    [Fact]
    public void BlocksAreIndependent()
    {
        int[] got = Coding.BlockInterleave<int>([.. Enumerable.Range(0, 18)], 2, 3);
        for (int b = 0; b < 3; b++)
            Assert.Equal([6 * b, (6 * b) + 3, (6 * b) + 1, (6 * b) + 4, (6 * b) + 2, (6 * b) + 5], got[(6 * b)..((6 * b) + 6)]);
    }

    [Fact]
    public void AnyElementType()
    {
        Complex[] z = [new(1, 2), new(0, 3), -1, 2.5];
        Assert.Equal([z[0], z[2], z[1], z[3]], Coding.BlockInterleave<Complex>(z, 2, 2));
        Assert.Equal([1, 1, 0, 1], Coding.BlockInterleave<byte>([1, 0, 1, 1], 2, 2));
    }

    [Fact]
    public void InverseAndTranspose()
    {
        var rng = new Random(11);
        foreach (var (r, c) in new[] { (1, 1), (1, 7), (7, 1), (3, 5), (8, 6) })
        {
            double[] x = [.. Enumerable.Range(0, 4 * r * c).Select(_ => rng.NextDouble())];
            double[] y = Coding.BlockInterleave<double>(x, r, c);
            Assert.Equal(x, Coding.BlockDeinterleave<double>(y, r, c));
            Assert.Equal(x, Coding.BlockInterleave<double>(y, c, r));
            Assert.Equal(Coding.BlockInterleave<double>(x, c, r), Coding.BlockDeinterleave<double>(x, r, c));
        }
    }

    public static TheoryData<int, int, int, string> Bad => new()
    {
        { 4, 0, 4, "rows" },
        { 4, -2, 4, "rows" },
        { 4, 2, 0, "columns" },
        { 5, 2, 2, "values" },
        { 3, 2, 2, "values" },
        { 4, 2, 4, "values" },
        { 1, 0, 0, "rows" },
        { 1, 1, 0, "columns" },
    };

    [Theory]
    [MemberData(nameof(Bad))]
    public void BadArguments(int n, int rows, int columns, string name)
    {
        double[] x = new double[n];
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.BlockInterleave<double>(x, rows, columns)).ParamName);
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.BlockDeinterleave<double>(x, rows, columns)).ParamName);
    }
}
