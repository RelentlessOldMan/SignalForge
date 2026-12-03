using Xunit;

namespace SignalForge.Tests;

/// <summary>Two-dimensional ordered-statistic CFAR (ADR 0705).</summary>
public class OsCfar2DTests
{
    private static double[][] Fill(int rows, int cols, double v) =>
        [.. Enumerable.Range(0, rows).Select(_ => Enumerable.Repeat(v, cols).ToArray())];

    private static double[][] Exponential(Random rng, int rows, int cols, double mean) =>
        [.. Enumerable.Range(0, rows).Select(_ => Enumerable.Range(0, cols).Select(_ => -mean * Math.Log(1 - rng.NextDouble())).ToArray())];

    private static int FullCount((int Rows, int Columns) guard, (int Rows, int Columns) train) =>
        ((2 * (guard.Rows + train.Rows)) + 1) * ((2 * (guard.Columns + train.Columns)) + 1) - (((2 * guard.Rows) + 1) * ((2 * guard.Columns) + 1));

    /// <summary>The training cells from the definition: inside the window, outside the
    /// guard.</summary>
    private static List<double> Training(double[][] power, int r, int c, (int Rows, int Columns) guard, (int Rows, int Columns) train)
    {
        var cells = new List<double>();
        for (int i = 0; i < power.Length; i++)
        {
            for (int j = 0; j < power[0].Length; j++)
            {
                int di = Math.Abs(i - r), dj = Math.Abs(j - c);
                bool inside = di <= guard.Rows + train.Rows && dj <= guard.Columns + train.Columns;
                if (inside && !(di <= guard.Rows && dj <= guard.Columns))
                    cells.Add(power[i][j]);
            }
        }
        return cells;
    }

    private static double PfaAt(int n, int k, double alpha)
    {
        double p = 1;
        for (int m = 0; m < k; m++)
            p *= (n - m) / (n - m + alpha);
        return p;
    }

    [Fact]
    public void SmallestOfEightWithPfaOneHalf()
    {
        // rank 1 of 8: k = 1 everywhere, and 8 / (8 + a) = 1/2 gives a = 8 at an inner cell; a
        // corner has N = 3, k = ceil(3/8) = 1, 3 / (3 + a) = 1/2, a = 3
        double[][] power = Fill(5, 5, 2.0);
        power[1][1] = 1.0;
        power[2][2] = 17.0;
        CfarDetection2D r = Dsp.OsCfar2D(power, (0, 0), (1, 1), 1, 0.5);
        Assert.Equal(5, r.Thresholds.Length);
        Assert.Equal(8.0, r.Thresholds[2][2], 8e-14); // its smallest is the 1
        Assert.Equal(16.0, r.Thresholds[2][3], 16e-14);
        Assert.Equal(6.0, r.Thresholds[0][4], 6e-14);
        Assert.Equal(3.0, r.Thresholds[0][0], 3e-14); // its three include the 1
        Assert.Equal([(2, 2)], r.Detections);
    }

    [Fact]
    public void LargestOfEight()
    {
        // rank 8 of 8: the largest training cell, and an edge cell (N = 5) takes k = 5, its largest
        double[][] power = Fill(5, 5, 1.0);
        power[0][2] = 3.0;
        CfarDetection2D r = Dsp.OsCfar2D(power, (0, 0), (1, 1), 8, 0.1);
        double alpha8 = r.Thresholds[3][3]; // all its training cells are 1
        Assert.Equal(0.1, PfaAt(8, 8, alpha8), 1e-15);
        Assert.Equal(3 * alpha8, r.Thresholds[1][1], 3 * alpha8 * 1e-15);
        double alpha5 = r.Thresholds[4][2];
        Assert.Equal(0.1, PfaAt(5, 5, alpha5), 1e-15);
        Assert.Equal(3 * alpha5, r.Thresholds[0][1], 3 * alpha5 * 1e-15);
    }

    [Theory]
    [InlineData(0, 0, 1, 1, 5, 5, 6)]
    [InlineData(1, 0, 1, 2, 12, 6, 7)]
    [InlineData(0, 2, 2, 0, 7, 9, 5)]
    [InlineData(1, 1, 0, 1, 2, 3, 8)]
    [InlineData(2, 1, 1, 1, 15, 7, 5)]
    public void MatchesTheCellByCellDefinition(int gr, int gc, int tr, int tc, int rank, int rows, int cols)
    {
        double[][] power = Exponential(new Random(705), rows, cols, 1.0);
        power[1][2] = 50.0;
        CfarDetection2D r = Dsp.OsCfar2D(power, (gr, gc), (tr, tc), rank, 0.05);
        int full = FullCount((gr, gc), (tr, tc));
        var expected = new List<(int, int)>();
        for (int i = 0; i < rows; i++)
        {
            for (int j = 0; j < cols; j++)
            {
                List<double> cells = Training(power, i, j, (gr, gc), (tr, tc));
                cells.Sort();
                int n = cells.Count, k = ((rank * n) + full - 1) / full;
                // alpha from this cell's own N and k: the threshold over the k-th smallest gives pfa
                Assert.Equal(0.05, PfaAt(n, k, r.Thresholds[i][j] / cells[k - 1]), 0.05e-13);
                if (power[i][j] > r.Thresholds[i][j])
                    expected.Add((i, j));
            }
        }
        Assert.Equal(expected, r.Detections);
    }

    [Theory]
    [InlineData(1, 2, 3)]
    [InlineData(0, 3, 6)]
    [InlineData(2, 1, 1)]
    public void OneRowIsOneDimensionalCfar(int guard, int train, int rank)
    {
        double[] power = Exponential(new Random(7), 1, 20, 1.0)[0];
        power[9] = 30.0;
        CfarDetection2D two = Dsp.OsCfar2D([power], (0, guard), (0, train), rank, 0.02);
        CfarDetection one = Dsp.OsCfar(power, guard, train, rank, 0.02);
        Assert.Equal(one.Thresholds, two.Thresholds[0]);
        Assert.Equal(one.Detections, two.Detections.Select(d => d.Column));
        Assert.All(two.Detections, d => Assert.Equal(0, d.Row));
    }

    [Fact]
    public void FalseAlarmRateInExponentialNoise()
    {
        double[][] power = Exponential(new Random(705), 300, 300, 5.0);
        CfarDetection2D r = Dsp.OsCfar2D(power, (1, 1), (2, 2), 18, 0.01);
        Assert.InRange(r.Detections.Length / 90000.0, 0.0085, 0.0115);
    }

    [Theory]
    [InlineData(1020)]
    [InlineData(-1000)]
    [InlineData(-1060)]
    public void ScaledPowerScalesTheThresholds(int shift)
    {
        // past 2^±200 the power is taken at a power-of-2 scale and the thresholds scaled back
        // exactly, so in the subnormals alpha times a cell does not round
        double[][] power = Fill(5, 5, 3.0);
        for (int i = 0; i < 5; i += 2)
        {
            for (int j = 1; j < 5; j += 2)
                power[i][j] = 2.0;
        }
        power[2][2] = 4.0;
        double[][] scaledPower = [.. power.Select(row => row.Select(v => Math.ScaleB(v, shift)).ToArray())];
        CfarDetection2D plain = Dsp.OsCfar2D(power, (0, 0), (1, 1), 2, 0.5);
        CfarDetection2D scaled = Dsp.OsCfar2D(scaledPower, (0, 0), (1, 1), 2, 0.5);
        for (int i = 0; i < 5; i++)
            Assert.Equal(plain.Thresholds[i].Select(v => Math.ScaleB(v, shift)), scaled.Thresholds[i]);
        Assert.Equal(plain.Detections, scaled.Detections);
    }

    [Fact]
    public void SubnormalThresholdDoesNotRoundOntoItsCell()
    {
        // in units of 2^-1074: training cells of 4 and alpha = 8 (1/pfa - 1) = 1.2, so the middle
        // cell's threshold is 4.8, below its 5; unscaled it would round to 5 and lose the detection
        double[][] power = Fill(5, 5, Math.ScaleB(4.0, -1074));
        power[2][2] = Math.ScaleB(5.0, -1074);
        CfarDetection2D r = Dsp.OsCfar2D(power, (0, 0), (1, 1), 1, 8 / 9.2);
        Assert.Contains((2, 2), r.Detections);
        Assert.Equal(Math.ScaleB(5.0, -1074), r.Thresholds[2][2]); // 4.8 units, rounded on the way out
    }

    [Theory]
    [InlineData(0)]
    [InlineData(9)]
    public void RankOutsideTheFullWindowThrows(int rank)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Dsp.OsCfar2D(Fill(3, 3, 1.0), (0, 0), (1, 1), rank, 0.1));
        Assert.Equal("rank", e.ParamName);
    }

    [Fact]
    public void AllZeroPowerDetectsNothing()
    {
        CfarDetection2D r = Dsp.OsCfar2D(Fill(3, 3, 0.0), (0, 0), (1, 1), 4, 0.1);
        Assert.All(r.Thresholds, row => Assert.All(row, v => Assert.Equal(0.0, v)));
        Assert.Empty(r.Detections);
    }

    public static TheoryData<double[][], int, int, int, int, int, double> BadArguments => new()
    {
        { Fill(3, 3, 1.0), -1, 0, 1, 1, 1, 0.1 },
        { Fill(3, 3, 1.0), 0, -1, 1, 1, 1, 0.1 },
        { Fill(3, 3, 1.0), 0, 0, 0, 0, 1, 0.1 },
        { Fill(3, 3, 1.0), 0, 0, -1, 1, 1, 0.1 },
        { Fill(3, 3, 1.0), 0, 0, 1, 1, 0, 0.1 },
        { Fill(3, 3, 1.0), 0, 0, 1, 1, 9, 0.1 },
        { Fill(3, 3, 1.0), 0, 0, 1, 1, 1, 0.0 },
        { Fill(3, 3, 1.0), 0, 0, 1, 1, 1, 1.0 },
        { Fill(3, 3, 1.0), 0, 0, 1, 1, 1, double.NaN },
        { Fill(2, 3, 1.0), 0, 0, 1, 1, 1, 0.1 },
        { Fill(3, 2, 1.0), 0, 0, 1, 1, 1, 0.1 },
        { [], 0, 0, 1, 1, 1, 0.1 },
        { [[1.0, 1.0, 1.0], [1.0, 1.0, 1.0], [1.0, 1.0]], 0, 0, 1, 1, 1, 0.1 },
        { Fill(3, 3, -1.0), 0, 0, 1, 1, 1, 0.1 },
        { Fill(3, 3, double.PositiveInfinity), 0, 0, 1, 1, 1, 0.1 },
        { Fill(3, 3, 1.0), 0, 0, 0, 1, 2, 1e-320 },
    };

    [Theory]
    [MemberData(nameof(BadArguments))]
    public void BadArgumentsThrow(double[][] power, int gr, int gc, int tr, int tc, int rank, double pfa) =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.OsCfar2D(power, (gr, gc), (tr, tc), rank, pfa));
}
