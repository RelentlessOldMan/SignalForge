using Xunit;

namespace SignalForge.Tests;

/// <summary>Inharmonicity (conventions: Spectra, Inharmonicity; ADR 0140).</summary>
public class InharmonicityTests
{
    private static readonly double[] Tones = [100, 203, 298.5, 404];
    private static readonly double[] Heights = [5, 3, 2, 1];
    private static readonly int[] Orders = [1, 2, 3, 4];
    private static readonly double[] Stiffness = [0, 1e-4, 1e-3, 1e-2];

    [Fact]
    public void ScalingFrequenciesAndFundamentalLeavesItUnchanged()
    {
        double a = Spectral.Inharmonicity(Tones, Heights, 100, Orders);
        double b = Spectral.Inharmonicity([.. Tones.Select(v => 3.5 * v)], Heights, 350, Orders);
        Assert.Equal(a, b, 1e-12 * a);
    }

    [Fact]
    public void ScalingHeightsLeavesItUnchanged()
    {
        double a = Spectral.Inharmonicity(Tones, Heights, 100, Orders);
        double b = Spectral.Inharmonicity(Tones, [.. Heights.Select(h => 7 * h)], 100, Orders);
        Assert.Equal(a, b, 1e-12 * a);
    }

    [Theory]
    [InlineData(-1070)]
    [InlineData(-1000)]
    [InlineData(1000)]
    [InlineData(1020)]
    public void PowersOfTwoOnTheHeightsChangeNothing(int j)
    {
        // ADR 0812: the heights' sum past the doubles or subnormal
        double a = Spectral.Inharmonicity(Tones, Heights, 100, Orders);
        Assert.Equal(a, Spectral.Inharmonicity(Tones, [.. Heights.Select(h => Math.ScaleB(h, j))], 100, Orders));
    }

    [Theory]
    [InlineData(-1000)]
    [InlineData(1000)]
    [InlineData(1014)]
    public void PowersOfTwoOnTheFrequenciesChangeNothing(int j)
    {
        // ADR 0812: an order times the fundamental, and a height times a spread, past the doubles
        double[] heights = [.. Heights.Select(h => Math.ScaleB(h, 1000))];
        double a = Spectral.Inharmonicity(Tones, heights, 100, Orders);
        double b = Spectral.Inharmonicity([.. Tones.Select(v => Math.ScaleB(v, j))], heights, Math.ScaleB(100, j), Orders);
        Assert.Equal(a, b);
    }

    [Fact]
    public void AnOrderPastTheDoublesCounts() =>
        Assert.Equal(4.0, Spectral.Inharmonicity([Math.ScaleB(1, 1023)], [1.0], Math.ScaleB(1, 1022), [4]));

    [Fact]
    public void StiffStringGrowsWithStiffness()
    {
        int[] m = [.. Enumerable.Range(1, 8)];
        double[] values = [.. Stiffness.Select(b => Spectral.Inharmonicity(
            [.. m.Select(k => 110.0 * k * Math.Sqrt(1 + b * k * k))], [.. m.Select(k => 1.0 / k)], 110, m))];
        Assert.Equal(0.0, values[0]);
        for (int i = 1; i < values.Length; i++)
            Assert.True(values[i] > values[i - 1]);
    }

    [Fact]
    public void ArraysAreCheckedWholeAndBeforeTheFundamental()
    {
        // every frequency before any height, and the arrays before the fundamental, as in Python
        Assert.Equal("frequencies", Assert.ThrowsAny<ArgumentException>(
            () => Spectral.Inharmonicity([100.0, -1.0], [-1.0, 1.0], 100.0, [1, 1])).ParamName);
        Assert.Equal("heights", Assert.ThrowsAny<ArgumentException>(
            () => Spectral.Inharmonicity([100.0, 200.0], [-1.0, 1.0], 0.0, [1, 2])).ParamName);
    }

    [Fact]
    public void HarmonicCentroidChecksEachArrayWhole()
    {
        // every frequency before any height, as in Python
        Assert.Equal("frequencies", Assert.ThrowsAny<ArgumentException>(
            () => Spectral.HarmonicCentroid([100.0, -1.0], [-1.0, 1.0], [1, 1])).ParamName);
    }
}
