using Xunit;

namespace SignalForge.Tests;

/// <summary>The Bray–Curtis dissimilarity (ADR 0418).</summary>
public class BrayCurtisTests
{
    [Fact]
    public void Mixed() =>
        Assert.Equal(1.0 / 3.0, Measurements.BrayCurtis([3.0, 1.0], [1.0, 1.0]), 1e-15);

    [Fact]
    public void RejectsTwoZeroVectors() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.BrayCurtis([0.0, 0.0], [0.0, 0.0]));

    public static TheoryData<double[], double[], int> PastTheDoubles => new()
    {
        { [3.0, 1.0, 4.0, 1.0, 5.0], [2.0, 7.0, 1.0, 8.0, 2.0], 1020 },
        { [1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75], [1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5], 1023 },
    };

    [Theory]
    [MemberData(nameof(PastTheDoubles))]
    public void RecordsPastTheDoublesHaveTheUnscaledDissimilarity(double[] x, double[] y, int shift)
    {
        // the sums at a power-of-2 scale, exactly, so they stay finite: the same value to the
        // bit; each x + y of the second pair is 3.25 2^1023, the total 22.75 2^1023 (ADR 0691)
        double want = Measurements.BrayCurtis(x, y);
        Assert.Equal(want, Measurements.BrayCurtis([.. x.Select(v => Math.ScaleB(v, shift))], [.. y.Select(v => Math.ScaleB(v, shift))]));
    }
}
