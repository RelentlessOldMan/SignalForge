using Xunit;

namespace SignalForge.Tests;

/// <summary>Barker codes (conventions: Barker codes; ADR 0913).</summary>
public class BarkerTests
{
    private static double[] Sidelobes(double[] b) =>
        [.. Enumerable.Range(1, b.Length - 1).Select(k => Enumerable.Range(0, b.Length - k).Sum(i => b[i] * b[i + k]))];

    [Fact]
    public void Table()
    {
        Assert.Equal([1.0, -1], Waveforms.BarkerCode(2));
        Assert.Equal([1.0, 1, -1, 1], Waveforms.BarkerCode(4));
        Assert.Equal([1.0, 1, 1, -1, -1, 1, -1], Waveforms.BarkerCode(7));
        Assert.Equal([1.0, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1], Waveforms.BarkerCode(13));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    [InlineData(7)]
    [InlineData(11)]
    [InlineData(13)]
    public void SidelobesAtMostOne(int n)
    {
        double[] b = Waveforms.BarkerCode(n);
        Assert.Equal(n, b.Length);
        Assert.All(b, v => Assert.True(v is 1.0 or -1.0));
        Assert.Equal(1.0, b[0]);
        Assert.Equal(n, b.Sum(v => v * v));
        Assert.Equal(1.0, Sidelobes(b).Max(Math.Abs));
    }

    [Fact]
    public void FreshArray()
    {
        Waveforms.BarkerCode(5)[0] = 7;
        Assert.Equal(1.0, Waveforms.BarkerCode(5)[0]);
    }

    [Theory]
    [InlineData(-1)]
    [InlineData(0)]
    [InlineData(1)]
    [InlineData(6)]
    [InlineData(8)]
    [InlineData(9)]
    [InlineData(10)]
    [InlineData(12)]
    [InlineData(14)]
    public void BadLengths(int n) =>
        Assert.Equal("length", Assert.ThrowsAny<ArgumentException>(() => Waveforms.BarkerCode(n)).ParamName);
}
