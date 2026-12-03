using Xunit;

namespace SignalForge.Tests;

/// <summary>Two-dimensional cell-averaging CFAR (ADR 0704).</summary>
public class CaCfar2DTests
{
    private static double[][] Fill(int rows, int cols, double v) =>
        [.. Enumerable.Range(0, rows).Select(_ => Enumerable.Repeat(v, cols).ToArray())];

    private static double[][] Exponential(Random rng, int rows, int cols, double mean) =>
        [.. Enumerable.Range(0, rows).Select(_ => Enumerable.Range(0, cols).Select(_ => -mean * Math.Log(1 - rng.NextDouble())).ToArray())];

    /// <summary>The training cells cell by cell from the definition: inside the window, outside
    /// the guard.</summary>
    private static double[][] Reference(double[][] power, (int Rows, int Columns) guard, (int Rows, int Columns) train, double pfa)
    {
        int rows = power.Length, cols = power[0].Length;
        var output = new double[rows][];
        for (int r = 0; r < rows; r++)
        {
            output[r] = new double[cols];
            for (int c = 0; c < cols; c++)
            {
                double s = 0;
                int n = 0;
                for (int i = 0; i < rows; i++)
                {
                    for (int j = 0; j < cols; j++)
                    {
                        int di = Math.Abs(i - r), dj = Math.Abs(j - c);
                        bool inside = di <= guard.Rows + train.Rows && dj <= guard.Columns + train.Columns;
                        if (inside && !(di <= guard.Rows && dj <= guard.Columns))
                        {
                            s += power[i][j];
                            n++;
                        }
                    }
                }
                output[r][c] = (Math.Pow(pfa, -1.0 / n) - 1) * s;
            }
        }
        return output;
    }

    [Fact]
    public void OneTargetWithPfaTwoToMinusEight()
    {
        // eight training cells round an inner cell; 256^(1/8) - 1 = 1, so its threshold is their sum
        double[][] power = Fill(5, 5, 1.0);
        power[2][2] = 9.0;
        CfarDetection2D r = Dsp.CaCfar2D(power, (0, 0), (1, 1), Math.ScaleB(1.0, -8));
        Assert.Equal(5, r.Thresholds.Length);
        Assert.All(r.Thresholds, row => Assert.Equal(5, row.Length));
        Assert.Equal(8.0, r.Thresholds[2][2], 8e-15);
        Assert.Equal(16.0, r.Thresholds[1][1], 16e-15); // the 9 is one of its eight
        // a corner has three: 2^(8/3) - 1 times 3
        double corner = (Math.Pow(2, 8.0 / 3) - 1) * 3;
        Assert.Equal(corner, r.Thresholds[0][0], corner * 1e-15);
        Assert.Equal([(2, 2)], r.Detections);
    }

    [Fact]
    public void GuardCellsKeepAWideTargetOutOfItsOwnTraining()
    {
        double[][] power = Fill(7, 7, 1.0);
        for (int i = 3; i < 5; i++)
        {
            for (int j = 3; j < 5; j++)
                power[i][j] = 8.0;
        }
        CfarDetection2D without = Dsp.CaCfar2D(power, (0, 0), (1, 1), Math.ScaleB(1.0, -8));
        CfarDetection2D withGuard = Dsp.CaCfar2D(power, (1, 1), (1, 1), Math.ScaleB(1.0, -8));
        Assert.Empty(without.Detections);
        Assert.Equal([(3, 3), (3, 4), (4, 3), (4, 4)], withGuard.Detections);
    }

    [Theory]
    [InlineData(0, 0, 1, 1, 5, 6)]
    [InlineData(1, 0, 1, 2, 6, 7)]
    [InlineData(0, 2, 2, 0, 9, 5)]
    [InlineData(1, 1, 0, 1, 3, 8)]
    [InlineData(2, 1, 1, 1, 7, 5)]
    public void MatchesTheCellByCellDefinition(int gr, int gc, int tr, int tc, int rows, int cols)
    {
        double[][] power = Exponential(new Random(704), rows, cols, 1.0);
        power[1][2] = 50.0;
        CfarDetection2D r = Dsp.CaCfar2D(power, (gr, gc), (tr, tc), 0.05);
        double[][] want = Reference(power, (gr, gc), (tr, tc), 0.05);
        var expected = new List<(int, int)>();
        for (int i = 0; i < rows; i++)
        {
            for (int j = 0; j < cols; j++)
            {
                Assert.Equal(want[i][j], r.Thresholds[i][j], want[i][j] * 1e-14);
                if (power[i][j] > want[i][j])
                    expected.Add((i, j));
            }
        }
        Assert.Equal(expected, r.Detections);
    }

    [Theory]
    [InlineData(1, 2)]
    [InlineData(0, 3)]
    [InlineData(2, 1)]
    public void OneRowIsOneDimensionalCfar(int guard, int train)
    {
        double[] power = Exponential(new Random(7), 1, 20, 1.0)[0];
        power[9] = 30.0;
        CfarDetection2D two = Dsp.CaCfar2D([power], (0, guard), (0, train), 0.02);
        CfarDetection one = Dsp.CaCfar(power, guard, train, 0.02);
        for (int i = 0; i < power.Length; i++)
            Assert.Equal(one.Thresholds[i], two.Thresholds[0][i], one.Thresholds[i] * 1e-15);
        Assert.Equal(one.Detections, two.Detections.Select(d => d.Column));
        Assert.All(two.Detections, d => Assert.Equal(0, d.Row));
    }

    [Fact]
    public void FalseAlarmRateInExponentialNoise()
    {
        // independent exponential noise of any level: P(x > T) = pfa at every cell
        double[][] power = Exponential(new Random(704), 300, 300, 5.0);
        CfarDetection2D r = Dsp.CaCfar2D(power, (1, 1), (2, 2), 0.01);
        Assert.InRange(r.Detections.Length / 90000.0, 0.0085, 0.0115);
    }

    [Theory]
    [InlineData(1021)]
    [InlineData(-1000)]
    [InlineData(-1060)]
    public void ScaledPowerScalesTheThresholds(int shift)
    {
        // past 2^±200 the sums are taken at a power-of-2 scale, so eight cells of 2 or 3 x 2^1021,
        // summing past 2^1024, do not overflow
        double[][] power = Fill(5, 5, 3.0);
        for (int i = 0; i < 5; i += 2)
        {
            for (int j = 1; j < 5; j += 2)
                power[i][j] = 2.0;
        }
        power[2][2] = 4.0;
        double[][] scaledPower = [.. power.Select(row => row.Select(v => Math.ScaleB(v, shift)).ToArray())];
        CfarDetection2D plain = Dsp.CaCfar2D(power, (0, 0), (1, 1), 0.5);
        CfarDetection2D scaled = Dsp.CaCfar2D(scaledPower, (0, 0), (1, 1), 0.5);
        for (int i = 0; i < 5; i++)
            Assert.Equal(plain.Thresholds[i].Select(v => Math.ScaleB(v, shift)), scaled.Thresholds[i]);
        Assert.Equal(plain.Detections, scaled.Detections);
    }

    [Fact]
    public void HugeThresholdOfAScaledDownMapIsFinite()
    {
        // one training cell at the ends of each row: (1/pfa - 1) 1.9 2^-1000 is about 1.8e7, though at
        // the scale the map is taken (its 1.9) the product passes 2^1024; unscaled, it is past the doubles
        const double pfa = 1e-308;
        double v = Math.ScaleB(1.9, -1000);
        CfarDetection2D r = Dsp.CaCfar2D([[v, v, v], [v, v, v]], (0, 0), (0, 1), pfa);
        double end = ((1 / pfa) - 1) * v, middle = 2 * ((1 / Math.Sqrt(pfa)) - 1) * v;
        double[] expected = [end, middle, end];
        for (int i = 0; i < 2; i++)
        {
            for (int j = 0; j < 3; j++)
                Assert.Equal(expected[j], r.Thresholds[i][j], expected[j] * 1e-13);
        }
        Assert.Equal(double.PositiveInfinity, Dsp.CaCfar2D([[1.9, 1.9, 1.9]], (0, 0), (0, 1), pfa).Thresholds[0][0]);
    }

    [Fact]
    public void AllZeroPowerDetectsNothing()
    {
        CfarDetection2D r = Dsp.CaCfar2D(Fill(3, 3, 0.0), (0, 0), (1, 1), 0.1);
        Assert.All(r.Thresholds, row => Assert.All(row, v => Assert.Equal(0.0, v)));
        Assert.Empty(r.Detections);
    }

    public static TheoryData<double[][], int, int, int, int, double> BadArguments => new()
    {
        { Fill(3, 3, 1.0), -1, 0, 1, 1, 0.1 },
        { Fill(3, 3, 1.0), 0, -1, 1, 1, 0.1 },
        { Fill(3, 3, 1.0), 0, 0, 0, 0, 0.1 },
        { Fill(3, 3, 1.0), 0, 0, -1, 1, 0.1 },
        { Fill(3, 3, 1.0), 0, 0, 1, 1, 0.0 },
        { Fill(3, 3, 1.0), 0, 0, 1, 1, 1.0 },
        { Fill(3, 3, 1.0), 0, 0, 1, 1, double.NaN },
        { Fill(2, 3, 1.0), 0, 0, 1, 1, 0.1 },
        { Fill(3, 2, 1.0), 0, 0, 1, 1, 0.1 },
        { Fill(5, 4, 1.0), 1, 1, 1, 1, 0.1 },
        { [], 0, 0, 1, 1, 0.1 },
        { [[1.0, 1.0, 1.0], [1.0, 1.0, 1.0], [1.0, 1.0]], 0, 0, 1, 1, 0.1 },
        { Fill(3, 3, -1.0), 0, 0, 1, 1, 0.1 },
        { Fill(3, 3, double.PositiveInfinity), 0, 0, 1, 1, 0.1 },
        { Fill(3, 3, 1.0), 0, 0, 0, 1, 1e-320 },
    };

    [Theory]
    [MemberData(nameof(BadArguments))]
    public void BadArgumentsThrow(double[][] power, int gr, int gc, int tr, int tc, double pfa) =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.CaCfar2D(power, (gr, gc), (tr, tc), pfa));
}
