using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Convolutional interleaving (conventions: Convolutional interleaving; ADR 0915).</summary>
public class ConvInterleaveTests
{
    [Fact]
    public void ByHand() =>
        Assert.Equal([1, 0, 0, 4, 2, 0, 7, 5, 3, 10, 8, 6], Coding.ConvolutionalInterleave<int>([.. Enumerable.Range(1, 12)], 3, 1));

    [Theory]
    [InlineData(1, 3)]
    [InlineData(2, 2)]
    [InlineData(3, 1)]
    [InlineData(4, 3)]
    [InlineData(12, 17)]
    [InlineData(5, 0)]
    public void RoundTripDelay(int b, int m)
    {
        var rng = new Random((b * 100) + m);
        int d = (b - 1) * m * b;
        double[] x = [.. Enumerable.Range(0, 700).Select(_ => rng.NextDouble())];
        double[] back = Coding.ConvolutionalDeinterleave<double>(Coding.ConvolutionalInterleave<double>([.. x, .. new double[d]], b, m), b, m);
        Assert.Equal(new double[d], back[..d]);
        Assert.Equal(x, back[d..]);
    }

    [Fact]
    public void SpreadsABurst()
    {
        foreach (var (start, gaps) in new[] { (198, new[] { 23, 23, 23, 23, 23 }), (200, new[] { 23, 23, 23, 29, 23 }) })
        {
            double[] hit = new double[400];
            for (int k = 0; k < 6; k++)
                hit[start + k] = 1;
            double[] marked = Coding.ConvolutionalDeinterleave<double>(hit, 6, 4);
            int[] where = [.. Enumerable.Range(0, 400).Where(t => marked[t] != 0)];
            Assert.Equal(gaps, where.Zip(where.Skip(1), (p, q) => q - p));
        }
    }

    [Fact]
    public void AnyElementType()
    {
        Complex[] z = [new(1, 2), new(0, 3), -1, 2.5];
        Assert.Equal([z[0], Complex.Zero, z[2], z[1]], Coding.ConvolutionalInterleave<Complex>(z, 2, 1));
        Assert.Equal([1, 0, 1, 1], Coding.ConvolutionalInterleave<byte>([1, 1, 1, 1], 2, 1));
        Assert.Empty(Coding.ConvolutionalDeinterleave<double>([], 3, 2));
    }

    public static TheoryData<int, int, string> Bad => new()
    {
        { 0, 1, "branches" },
        { -2, 1, "branches" },
        { 2, -1, "delay" },
        { 0, -1, "branches" },
    };

    [Theory]
    [MemberData(nameof(Bad))]
    public void BadArguments(int branches, int delay, string name)
    {
        double[] x = [1, 2];
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.ConvolutionalInterleave<double>(x, branches, delay)).ParamName);
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.ConvolutionalDeinterleave<double>(x, branches, delay)).ParamName);
    }
}
