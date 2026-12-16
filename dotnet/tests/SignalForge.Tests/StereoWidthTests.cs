using Xunit;

namespace SignalForge.Tests;

/// <summary>Stereo width (ADR 0267).</summary>
public class StereoWidthTests
{
    [Fact]
    public void ZeroWidthIsMono()
    {
        LeftRight lr = Dsp.StereoWidth([1.0, 2.0], [3.0, -2.0], 0.0);
        Assert.Equal([2.0, 0.0], lr.Left);
        Assert.Equal([2.0, 0.0], lr.Right);
    }

    [Fact]
    public void RejectsNegativeWidth() =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.StereoWidth([1.0], [1.0], -1.0));
    [Theory]
    [InlineData(0.0)]
    [InlineData(0.5)]
    [InlineData(1.0)]
    public void ChannelsNearTheLargestDouble(double width)
    {
        // ADR 0881: (left + right)/2 overflowed to infinity, and width 0 times infinity gave NaN
        const double x = 1.5e308;
        LeftRight lr = Dsp.StereoWidth([x, x], [x, -x], width);
        Assert.Equal([x, x * width], lr.Left);
        Assert.Equal([x, -x * width], lr.Right);
    }
}
