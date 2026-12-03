using Xunit;

namespace SignalForge.Tests;

/// <summary>Cell-averaging CFAR (ADR 0697).</summary>
public class CaCfarTests
{
    [Fact]
    public void OneTargetWithPfaOneSixteenth()
    {
        // pfa = 1/16 and four training cells: 16^(1/4) - 1 = 1, so the threshold is the training sum
        CfarDetection r = Dsp.CaCfar([1.0, 1.0, 1.0, 1.0, 9.0, 1.0, 1.0, 1.0, 1.0], 0, 2, 1.0 / 16);
        Assert.Equal(4.0, r.Thresholds[4], 1e-15);
        Assert.Equal(12.0, r.Thresholds[2], 1e-14);
        Assert.Equal([4], r.Detections);
    }

    [Fact]
    public void EndsUseTheCellsInsideTheRecord()
    {
        // cell 0 has only its right side, x[1] and x[2]: N = 2 and 16^(1/2) - 1 = 3
        CfarDetection r = Dsp.CaCfar([1.0, 2.0, 0.5, 1.0, 1.0], 0, 2, 1.0 / 16);
        Assert.Equal(7.5, r.Thresholds[0], 1e-14);
        // cell 1 has x[0] on the left and x[2], x[3] on the right: N = 3
        Assert.Equal((Math.Cbrt(16) - 1) * 2.5, r.Thresholds[1], 1e-14);
    }

    [Fact]
    public void GuardCellsKeepAWideTargetOutOfItsOwnTraining()
    {
        double[] power = [1.0, 1.0, 1.0, 8.0, 8.0, 1.0, 1.0, 1.0];
        Assert.DoesNotContain(3, Dsp.CaCfar(power, 0, 2, 1.0 / 16).Detections);
        Assert.Equal([3, 4], Dsp.CaCfar(power, 1, 2, 1.0 / 16).Detections);
    }

    [Fact]
    public void FalseAlarmRateInExponentialNoise()
    {
        // independent exponential noise of any level: P(x > T) = pfa at every cell
        var rng = new Random(697);
        var power = new double[200_000];
        for (int i = 0; i < power.Length; i++)
            power[i] = -5.0 * Math.Log(1.0 - rng.NextDouble());
        CfarDetection r = Dsp.CaCfar(power, 2, 8, 0.01);
        Assert.InRange((double)r.Detections.Length / power.Length, 0.0085, 0.0115);
    }

    [Theory]
    [InlineData(1020)]
    [InlineData(-1000)]
    [InlineData(-1060)]
    public void ScaledPowerScalesTheThresholds(int shift)
    {
        // past 2^±200 the sums are taken at a power-of-2 scale, so near 2^1023 they do not overflow
        double[] power = [3.0, 2.0, 3.0, 2.0, 12.0, 2.0, 3.0, 2.0, 3.0];
        CfarDetection plain = Dsp.CaCfar(power, 0, 2, 0.5);
        CfarDetection scaled = Dsp.CaCfar([.. power.Select(v => Math.ScaleB(v, shift))], 0, 2, 0.5);
        Assert.Equal([.. plain.Thresholds.Select(v => Math.ScaleB(v, shift))], scaled.Thresholds);
        Assert.Equal(plain.Detections, scaled.Detections);
    }

    [Fact]
    public void SubnormalPowerIsComparedAtScale()
    {
        // in units of 2^-1074, cell 4's threshold (2^(1/4) - 1) 21 = 3.97 would round to 4, its own
        // power, and cell 8's 4.56 to 5; taken at scale, every cell stays above its threshold
        double[] power = [5.0, 5.0, 5.0, 5.0, 4.0, 5.0, 6.0, 5.0, 5.0];
        CfarDetection r = Dsp.CaCfar([.. power.Select(v => Math.ScaleB(v, -1074))], 0, 2, 0.5);
        Assert.Equal(Enumerable.Range(0, 9), r.Detections);
    }

    [Fact]
    public void AllZeroPowerDetectsNothing()
    {
        CfarDetection r = Dsp.CaCfar([0.0, 0.0, 0.0, 0.0, 0.0], 0, 2, 0.1);
        Assert.Equal([0.0, 0.0, 0.0, 0.0, 0.0], r.Thresholds);
        Assert.Empty(r.Detections);
    }

    [Fact]
    public void HugeThresholdOfAScaledDownRecordIsFinite()
    {
        // one training cell at the ends: (1/pfa - 1) 1.9 2^-1000 is about 1.8e7, though at the scale
        // the record is taken (its 1.9) the product passes 2^1024; unscaled, 1.9e308 is past the doubles
        const double pfa = 1e-308;
        double v = Math.ScaleB(1.9, -1000);
        CfarDetection r = Dsp.CaCfar([v, v, v], 0, 1, pfa);
        double end = ((1 / pfa) - 1) * v, middle = 2 * ((1 / Math.Sqrt(pfa)) - 1) * v;
        double[] expected = [end, middle, end];
        for (int i = 0; i < 3; i++)
            Assert.Equal(expected[i], r.Thresholds[i], expected[i] * 1e-13);
        Assert.Equal(double.PositiveInfinity, Dsp.CaCfar([1.9, 1.9, 1.9], 0, 1, pfa).Thresholds[0]);
    }

    [Fact]
    public void TinyPfaGivesHugeThresholdsWhileTheyFit()
    {
        // one training cell at the ends: 1/pfa - 1 = 1e300; two in the middle: 2 (1e150 - 1)
        CfarDetection r = Dsp.CaCfar([1.0, 1.0, 1.0], 0, 1, 1e-300);
        double[] expected = [1e300, 2e150, 1e300];
        for (int i = 0; i < 3; i++)
            Assert.Equal(expected[i], r.Thresholds[i], expected[i] * 1e-13);
    }

    [Fact]
    public void PfaWhoseMultiplierPassesTheDoublesThrows()
    {
        var e = Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.CaCfar([1.0, 1.0, 1.0], 0, 1, 1e-320));
        Assert.Equal("pfa", e.ParamName);
    }

    [Theory]
    [InlineData(-1, 2, 0.1, 5, 1.0)]
    [InlineData(0, 0, 0.1, 5, 1.0)]
    [InlineData(0, 2, 0.0, 5, 1.0)]
    [InlineData(0, 2, 1.0, 5, 1.0)]
    [InlineData(0, 2, double.NaN, 5, 1.0)]
    [InlineData(0, 2, 0.1, 4, 1.0)]
    [InlineData(1, 2, 0.1, 6, 1.0)]
    [InlineData(0, 2, 0.1, 5, -1.0)]
    [InlineData(0, 2, 0.1, 5, double.PositiveInfinity)]
    public void BadArgumentsThrow(int guard, int train, double pfa, int length, double second)
    {
        double[] power = [.. Enumerable.Repeat(1.0, length)];
        power[1] = second;
        Assert.ThrowsAny<ArgumentException>(() => Dsp.CaCfar(power, guard, train, pfa));
    }

    [Theory]
    [InlineData("ca")]
    [InlineData("os")]
    [InlineData("go")]
    [InlineData("so")]
    [InlineData("ca2d")]
    [InlineData("os2d")]
    public void SubnormalTrainingSumScalesBackExactly(string op)
    {
        // cell 0's one training cell is 3 x 2^-1074, so its threshold is (1/pfa - 1) 3 x 2^-1074,
        // near 1.5e-293: the multiplier's mantissa times the sum would be subnormal and round there
        double s = Math.ScaleB(3.0, -1074), pfa = 1e-30;
        double[] x = [0, s, 0, 0, 1];
        double got = op switch
        {
            "ca" => Dsp.CaCfar(x, 0, 1, pfa).Thresholds[0],
            "os" => Dsp.OsCfar(x, 0, 1, 1, pfa).Thresholds[0],
            "go" => Dsp.GoCfar(x, 0, 1, pfa).Thresholds[0],
            "so" => Dsp.SoCfar(x, 0, 1, pfa).Thresholds[0],
            "ca2d" => Dsp.CaCfar2D([x], (0, 0), (0, 1), pfa).Thresholds[0][0],
            _ => Dsp.OsCfar2D([x], (0, 0), (0, 1), 1, pfa).Thresholds[0][0],
        };
        double want = ((1 / pfa) - 1) * s;
        Assert.Equal(want, got, want * 1e-13);
    }
}
