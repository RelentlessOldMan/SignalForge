using Xunit;

namespace SignalForge.Tests;

/// <summary>Ordered-statistic CFAR (ADR 0699).</summary>
public class OsCfarTests
{
    private static void Near(double[] want, double[] got)
    {
        Assert.Equal(want.Length, got.Length);
        for (int i = 0; i < want.Length; i++)
            Assert.Equal(want[i], got[i], 1e-13);
    }

    [Fact]
    public void LargestOfTwoWithPfaOneSixth()
    {
        // N = 2, k = 2: 2 / ((2 + a)(1 + a)) = 1/6, so a = 2; the ends have N = 1, k = 1: a = 5
        CfarDetection r = Dsp.OsCfar([1.0, 1.0, 1.0, 5.0, 1.0, 1.0, 1.0], 0, 1, 2, 1.0 / 6);
        Near([5, 2, 10, 2, 10, 2, 5], r.Thresholds);
        Assert.Equal([3], r.Detections);
    }

    [Fact]
    public void SmallestOfTwoWithPfaOneHalf()
    {
        // N = 2, k = 1: 2 / (2 + a) = 1/2, so a = 2; the ends have N = 1, k = 1: a = 1
        CfarDetection r = Dsp.OsCfar([1.0, 3.0, 1.0, 5.0, 1.0], 0, 1, 1, 0.5);
        Near([3, 2, 6, 2, 5], r.Thresholds);
        Assert.Equal([1, 3], r.Detections);
    }

    [Fact]
    public void MultiplierGivesPfaAtEveryCell()
    {
        // with every training cell 1 the threshold is the multiplier; the rank shrinks at the ends
        const int train = 2, rank = 3;
        const double pfa = 0.05;
        CfarDetection r = Dsp.OsCfar([.. Enumerable.Repeat(1.0, 9)], 0, train, rank, pfa);
        for (int n = 0; n < 9; n++)
        {
            int bigN = Math.Min(n, train) + Math.Min(8 - n, train);
            int k = (rank * bigN + 2 * train - 1) / (2 * train);
            double p = 1;
            for (int i = 0; i < k; i++)
                p *= (bigN - i) / (bigN - i + r.Thresholds[n]);
            Assert.Equal(pfa, p, 1e-15);
        }
    }

    [Fact]
    public void FalseAlarmRateInExponentialNoise()
    {
        var rng = new Random(699);
        var power = new double[100_000];
        for (int i = 0; i < power.Length; i++)
            power[i] = -3.0 * Math.Log(1.0 - rng.NextDouble());
        CfarDetection r = Dsp.OsCfar(power, 2, 8, 12, 0.01);
        Assert.InRange((double)r.Detections.Length / power.Length, 0.0085, 0.0115);
    }

    [Theory]
    [InlineData(1020)]
    [InlineData(-1000)]
    [InlineData(-1060)]
    public void ScaledPowerScalesTheThresholds(int shift)
    {
        double[] power = [3.0, 2.0, 3.0, 2.0, 12.0, 2.0, 3.0, 2.0, 3.0];
        CfarDetection plain = Dsp.OsCfar(power, 0, 2, 3, 0.1);
        CfarDetection scaled = Dsp.OsCfar([.. power.Select(v => Math.ScaleB(v, shift))], 0, 2, 3, 0.1);
        Assert.Equal([.. plain.Thresholds.Select(v => Math.ScaleB(v, shift))], scaled.Thresholds);
        Assert.Equal(plain.Detections, scaled.Detections);
    }

    [Fact]
    public void MultiplierAboveTwoTo1023InAScaledDownRecord()
    {
        // one training cell at the ends: k = 1 and a = 1/pfa - 1 = 1e308, above 2^1023; two in the
        // middle, k = 2: (a + 1)(a + 2) = 2/pfa; the thresholds a 1.9 2^-1000 fit the doubles
        const double pfa = 1e-308;
        double v = Math.ScaleB(1.9, -1000);
        CfarDetection r = Dsp.OsCfar([v, v, v], 0, 1, 2, pfa);
        double end = ((1 / pfa) - 1) * v, middle = ((Math.Sqrt(2) / Math.Sqrt(pfa)) - 1.5) * v; // the root, to 1e-154
        double[] expected = [end, middle, end];
        for (int i = 0; i < 3; i++)
            Assert.Equal(expected[i], r.Thresholds[i], expected[i] * 1e-13);
        Assert.Equal(r.Thresholds, Dsp.OsCfar2D([[v, v, v]], (0, 0), (0, 1), 2, pfa).Thresholds[0]);
    }

    [Fact]
    public void SubnormalPowerIsComparedAtScale()
    {
        // pfa 1/2, N = 2, k = 2: a = (sqrt 17 - 3)/2 = 0.56, so cell 2's threshold in units of
        // 2^-1074 is 3.93, which would round to 4, its own power
        double[] units = [7.0, 7.0, 4.0, 7.0, 7.0];
        double[] power = [.. units.Select(v => Math.ScaleB(v, -1074))];
        Assert.Equal([1, 2, 3], Dsp.OsCfar(power, 0, 1, 2, 0.5).Detections);
    }

    [Theory]
    [InlineData(0)]
    [InlineData(5)]
    public void RankOutsideOneToTwiceTrainThrows(int rank)
    {
        var e = Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.OsCfar([1.0, 1.0, 1.0, 1.0, 1.0], 0, 2, rank, 0.1));
        Assert.Equal("rank", e.ParamName);
    }

    [Theory]
    [InlineData(5, -1, 2, 2, 0.1, 1.0)]
    [InlineData(5, 0, 0, 1, 0.1, 1.0)]
    [InlineData(5, 0, 2, 2, 1.0, 1.0)]
    [InlineData(4, 0, 2, 2, 0.1, 1.0)]
    [InlineData(5, 0, 2, 2, 0.1, -1.0)]
    [InlineData(3, 0, 1, 1, 1e-320, 1.0)]
    public void BadArgumentsThrow(int length, int guard, int train, int rank, double pfa, double second)
    {
        double[] power = [.. Enumerable.Repeat(1.0, length)];
        power[1] = second;
        Assert.ThrowsAny<ArgumentException>(() => Dsp.OsCfar(power, guard, train, rank, pfa));
    }

    [Theory]
    [InlineData(5, 1e-2)]
    [InlineData(5, 1e-3)]
    [InlineData(6, 1e-6)]
    [InlineData(7, 1e-3)]
    public void MultiplierSumIsAddedInOrder(int k, double pfa)
    {
        // exactly: alpha bisected as the conventions say, its log1p terms (Kahan's form, as the
        // library's) added first to last
        static double LogP1(double x)
        {
            double u = 1 + x;
            return u == 1 ? x : Math.Log(u) * x / (u - 1);
        }
        bool Over(double a)
        {
            double total = 0;
            for (int i = 0; i < k; i++)
                total += LogP1(a / (16 - i));
            return total > -Math.Log(pfa);
        }
        double lo = 0, hi = 1;
        while (!Over(hi))
            (lo, hi) = (hi, 2 * hi);
        for (double mid = lo + ((hi - lo) / 2); lo < mid && mid < hi; mid = lo + ((hi - lo) / 2))
            (lo, hi) = Over(mid) ? (lo, mid) : (mid, hi);
        Assert.Equal(hi, Dsp.OsCfar(Enumerable.Repeat(1.0, 33).ToArray(), 0, 8, k, pfa).Thresholds[16]);
    }
}
