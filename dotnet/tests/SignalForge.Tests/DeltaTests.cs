using Xunit;

namespace SignalForge.Tests;

/// <summary>Delta coefficients (conventions: Delta coefficients; ADR 0158).</summary>
public class DeltaTests
{
    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    public void RampInteriorIsTheSlope(int width)
    {
        double[][] frames = Enumerable.Range(0, 20).Select(t => new[] { 0.5 * t - 3, -2.0 * t }).ToArray();
        double[][] d = Spectral.Delta(frames, width);
        for (int t = width; t < 20 - width; t++)
        {
            Assert.Equal(0.5, d[t][0], 1e-12);
            Assert.Equal(-2.0, d[t][1], 1e-12);
        }
    }

    [Fact]
    public void ConstantGivesZeros()
    {
        double[][] frames = Enumerable.Range(0, 5).Select(_ => Enumerable.Repeat(4.0, 3).ToArray()).ToArray();
        Assert.All(Spectral.Delta(frames), row => Assert.All(row, v => Assert.Equal(0.0, v)));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(50_000)]
    public void TwoFramesGiveThreeOverTwoTimesTwoWidthPlusOne(int width)
    {
        // frames 0 and 1, the edges repeated: each row sums n for n = 1..W over
        // 2 sum n^2 = W(W + 1)(2W + 1)/3, so 3/(2(2W + 1)); every sum is a whole number below 2^53
        // and so exact, and the one division rounds as the ratio does; past W = 46 340, n^2 no
        // longer fits an int
        double[][] result = Spectral.Delta([[0.0], [1.0]], width);
        double expected = 3.0 / (2 * ((2.0 * width) + 1));
        Assert.Equal(expected, result[0][0]);
        Assert.Equal(expected, result[1][0]);
    }

    [Fact]
    public void RejectsRaggedFrames()
    {
        double[][] frames = [[1, 2], [3]];
        Assert.Throws<ArgumentException>(() => Spectral.Delta(frames));
    }

    [Fact]
    public void FramesNearTheLargestDoubleScaleThrough()
    {
        // ADR 0829: a difference passed the doubles, though every delta is finite
        double[][] c = [[1.5, -1], [-1.5, 1], [1, 0.5], [0.25, -1.75]];
        double[][] want = Spectral.Delta(c), got = Spectral.Delta([.. c.Select(r => r.Select(v => Math.ScaleB(v, 1023)).ToArray())]);
        for (int t = 0; t < c.Length; t++)
            Assert.Equal(want[t].Select(v => Math.ScaleB(v, 1023)), got[t]);
    }
}
