using Xunit;

namespace SignalForge.Tests;

/// <summary>Kendall's W (ADR 0379).</summary>
public class KendallWTests
{
    [Fact]
    public void Ties() =>
        Assert.Equal(37.0 / 38, Measurements.KendallW([[1.0, 2.0, 3.0, 4.0], [1.0, 1.0, 2.0, 3.0]]), 1e-15);

    [Fact]
    public void IdenticalRatersOfOverAMillionItemsAgreeFully()
    {
        // m^2 (n^3 - n) is past 2^63 here, and 12S/3 past 2^64; raters with the same order give W = 1
        double[] r = new double[1_600_000];
        for (int i = 0; i < r.Length; i++)
            r[i] = i;
        Assert.Equal(1.0, Measurements.KendallW([r, r, r, r])); // both sides exact and equal (ADR 0642)
    }

    [Fact]
    public void RaterTyingOverTwoMillionItemsCountsItsTiesExactly()
    {
        // t^3 - t is past 2^63 for t = 2 100 000; with one rater tying every item and the other
        // tying none, S = (n^3 - n)/12 and the denominator is 4(n^3 - n) - 2(n^3 - n): W = 1/2,
        // exactly, as both sides are exact (ADR 0642)
        double[] r = new double[2_100_000];
        for (int i = 0; i < r.Length; i++)
            r[i] = i;
        Assert.Equal(0.5, Measurements.KendallW([new double[r.Length], r]));
    }

    [Fact]
    public void RoundsEachSideOnceThenDivides()
    {
        // the second rater ranks item j at 3j mod n + 1; without ties, 12S = 12 sum (j + (3j mod n)
        // + 2 - (n + 1))^2 and the denominator is 4(n^3 - n), both past 2^53. Each rounded to a
        // double, then divided, gives this value, worked out in exact integers outside
        // SignalForge; the exact ratio rounds to the double below it (ADR 0642)
        const int n = 1_000_003;
        double[] a = new double[n], b = new double[n];
        for (int j = 0; j < n; j++)
        {
            a[j] = j;
            b[j] = (3L * j) % n;
        }
        Assert.Equal(0.6666663333346667, Measurements.KendallW([a, b]));
    }

    [Fact]
    public void RejectsRaggedRows() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.KendallW([[1.0, 2.0, 3.0], [1.0, 2.0]]));

    [Fact]
    public void RejectsEveryRowConstant() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.KendallW([[1.0, 1.0, 1.0], [2.0, 2.0, 2.0]]));
}
