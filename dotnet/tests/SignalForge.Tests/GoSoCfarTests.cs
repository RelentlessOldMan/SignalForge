using Xunit;

namespace SignalForge.Tests;

/// <summary>Greatest-of and smallest-of CFAR (ADR 0700).</summary>
public class GoSoCfarTests
{
    private delegate CfarDetection Cfar(ReadOnlySpan<double> power, int guard, int train, double pfa);

    private static Cfar Op(bool greatest) => greatest ? Dsp.GoCfar : Dsp.SoCfar;

    private static void Near(double[] want, double[] got)
    {
        Assert.Equal(want.Length, got.Length);
        for (int i = 0; i < want.Length; i++)
            Assert.Equal(want[i], got[i], 1e-13);
    }

    [Fact]
    public void GreatestOfWithPfaOneSixth()
    {
        // one cell a side: 2 / ((1 + a)(2 + a)) = 1/6, so a = 2; the ends have one side: a = 5
        CfarDetection r = Dsp.GoCfar([1.0, 1.0, 1.0, 5.0, 1.0, 1.0, 1.0], 0, 1, 1.0 / 6);
        Near([5, 2, 10, 2, 10, 2, 5], r.Thresholds);
        Assert.Equal([3], r.Detections);
    }

    [Fact]
    public void SmallestOfWithPfaOneHalf()
    {
        // one cell a side: 2 / (2 + a) = 1/2, so a = 2; the ends have one side: a = 1
        CfarDetection r = Dsp.SoCfar([1.0, 3.0, 1.0, 5.0, 1.0], 0, 1, 0.5);
        Near([3, 2, 6, 2, 5], r.Thresholds);
        Assert.Equal([1, 3], r.Detections);
    }

    [Fact]
    public void TwoCellsASideByHand()
    {
        // p = q = 2: greatest-of 2 (4/(2+a)^2 - 4/(4+a)^2 - 16/(4+a)^3) = 5/144 at a = 4, and
        // smallest-of 2 (4/(4+a)^2 + 16/(4+a)^3) = 3/16 at a = 4
        double[] ones = [1, 1, 1, 1, 1, 1, 1, 1, 1];
        Assert.Equal(4, Dsp.GoCfar(ones, 0, 2, 5.0 / 144).Thresholds[4], 4e-14);
        Assert.Equal(4, Dsp.SoCfar(ones, 0, 2, 3.0 / 16).Thresholds[4], 4e-14);
    }

    // the closed forms, each side's whole probability less the smallest-of terms
    private static (double Go, double So) Probabilities(int p, int q, double a)
    {
        double Terms(int u, int v)
        {
            double sum = 0, c = 1;
            for (int j = 0; j < v; j++)
            {
                if (j > 0)
                    c = c * (u + j - 1) / j;
                sum += c * Math.Pow(u, u) * Math.Pow(v, j) / Math.Pow(u + v + a, u + j);
            }
            return sum;
        }
        double so = Terms(p, q) + Terms(q, p);
        return (Math.Pow(p / (p + a), p) + Math.Pow(q / (q + a), q) - so, so);
    }

    [Theory]
    [InlineData(true)]
    [InlineData(false)]
    public void MultiplierGivesPfaAtEveryCell(bool greatest)
    {
        // with every training cell 1 the threshold is the multiplier; the sides shrink at the ends
        const int train = 3;
        const double pfa = 0.02;
        CfarDetection r = Op(greatest)(Enumerable.Repeat(1.0, 11).ToArray(), 1, train, pfa);
        for (int n = 0; n < 11; n++)
        {
            double alpha = r.Thresholds[n];
            int p = Math.Min(Math.Max(n - 1, 0), train), q = Math.Min(Math.Max(9 - n, 0), train);
            if (p == 0 || q == 0)
            {
                double want = (p + q) * (Math.Pow(pfa, -1.0 / (p + q)) - 1);
                Assert.Equal(want, alpha, want * 1e-14);
            }
            else
            {
                (double go, double so) = Probabilities(p, q, alpha);
                Assert.Equal(pfa, greatest ? go : so, pfa * 1e-12);
            }
        }
    }

    [Theory]
    [InlineData(true)]
    [InlineData(false)]
    public void FalseAlarmRateInExponentialNoise(bool greatest)
    {
        var rng = new Random(700);
        var power = new double[100_000];
        for (int i = 0; i < power.Length; i++)
            power[i] = -3.0 * Math.Log(1.0 - rng.NextDouble());
        CfarDetection r = Op(greatest)(power, 2, 8, 0.01);
        Assert.InRange((double)r.Detections.Length / power.Length, 0.0085, 0.0115);
    }

    [Fact]
    public void GreatestOfHoldsAtAClutterEdgeAndSmallestOfSeesCloseTargets()
    {
        // a step of clutter: smallest-of takes the quiet side and fires on the step, greatest-of
        // does not; two targets four cells apart: greatest-of misses them, smallest-of finds both
        double[] edge = [.. Enumerable.Repeat(1.0, 10), .. Enumerable.Repeat(100.0, 10)];
        Assert.Empty(Dsp.GoCfar(edge, 0, 4, 1e-3).Detections);
        Assert.NotEmpty(Dsp.SoCfar(edge, 0, 4, 1e-3).Detections);
        double[] close = Enumerable.Repeat(1.0, 20).ToArray();
        close[8] = close[12] = 200;
        Assert.Equal([8, 12], Dsp.SoCfar(close, 0, 4, 1e-3).Detections);
        Assert.Empty(Dsp.GoCfar(close, 0, 4, 1e-3).Detections);
    }

    [Theory]
    [InlineData(true, 1016)]
    [InlineData(true, -1000)]
    [InlineData(true, -1060)]
    [InlineData(false, 1016)]
    [InlineData(false, -1000)]
    [InlineData(false, -1060)]
    public void ScaledPowerScalesTheThresholds(bool greatest, int shift)
    {
        double[] power = [3, 2, 3, 2, 12, 2, 3, 2, 3];
        CfarDetection plain = Op(greatest)(power, 0, 2, 0.1);
        CfarDetection scaled = Op(greatest)(power.Select(v => Math.ScaleB(v, shift)).ToArray(), 0, 2, 0.1);
        Assert.Equal(plain.Thresholds.Select(v => Math.ScaleB(v, shift)), scaled.Thresholds);
        Assert.Equal(plain.Detections, scaled.Detections);
    }

    [Fact]
    public void HugeMultipliersInAScaledDownRecord()
    {
        // one cell a side: greatest-of's a solves 2/((1 + a)(2 + a)) = pfa, smallest-of's 2/(2 + a) =
        // pfa, above 2^1023 at pfa 2e-308; the ends, one-sided, take 1/pfa - 1 as cell-averaging
        // CFAR, which times 1.9 passes 2^1024 at the record's scale; the thresholds fit the doubles
        double v = Math.ScaleB(1.9, -1000);
        double pfa = 1e-308;
        CfarDetection r = Dsp.GoCfar([v, v, v], 0, 1, pfa);
        double[] expected = [((1 / pfa) - 1) * v, ((Math.Sqrt(2) / Math.Sqrt(pfa)) - 1.5) * v, ((1 / pfa) - 1) * v];
        for (int i = 0; i < 3; i++)
            Assert.Equal(expected[i], r.Thresholds[i], expected[i] * 1e-13);
        pfa = 2e-308;
        r = Dsp.SoCfar([v, v, v], 0, 1, pfa);
        expected = [((1 / pfa) - 1) * v, ((2 / pfa) - 2) * v, ((1 / pfa) - 1) * v];
        for (int i = 0; i < 3; i++)
            Assert.Equal(expected[i], r.Thresholds[i], expected[i] * 1e-13);
    }

    [Fact]
    public void SubnormalPowerIsComparedAtScale()
    {
        // greatest-of at pfa 1/2: a = (sqrt 17 - 3)/2 = 0.56; smallest-of at pfa 32/41: a = 9/16; so
        // cell 2's threshold in units of 2^-1074 is 3.93 or 3.94, which would round to 4, its power
        double[] units = [7, 7, 4, 7, 7];
        double[] power = [.. units.Select(v => Math.ScaleB(v, -1074))];
        Assert.Equal([1, 2, 3], Dsp.GoCfar(power, 0, 1, 0.5).Detections);
        Assert.Equal([0, 1, 2, 3, 4], Dsp.SoCfar(power, 0, 1, 32.0 / 41).Detections);
    }

    [Theory]
    [InlineData(true, 0.0)]
    [InlineData(false, 0.0)]
    [InlineData(true, 1.0)]
    [InlineData(false, 1.0)]
    [InlineData(true, 1e-320)]
    [InlineData(false, 1e-320)]
    public void PfaOutOfRangeThrows(bool greatest, double pfa)
    {
        var e = Assert.Throws<ArgumentOutOfRangeException>(() => Op(greatest)([1.0, 1.0, 1.0], 0, 1, pfa));
        Assert.Equal("pfa", e.ParamName);
    }

    [Theory]
    [InlineData(true, -1, 2, 5, 1.0)]
    [InlineData(false, -1, 2, 5, 1.0)]
    [InlineData(true, 0, 0, 5, 1.0)]
    [InlineData(false, 0, 0, 5, 1.0)]
    [InlineData(true, 0, 2, 4, 1.0)]
    [InlineData(false, 0, 2, 4, 1.0)]
    [InlineData(true, 0, 2, 5, -1.0)]
    [InlineData(false, 0, 2, 5, -1.0)]
    [InlineData(true, 0, 2, 5, double.NaN)]
    [InlineData(false, 0, 2, 5, double.NaN)]
    public void BadArgumentsThrow(bool greatest, int guard, int train, int length, double second)
    {
        double[] power = [.. Enumerable.Repeat(1.0, length)];
        power[1] = second;
        Assert.ThrowsAny<ArgumentException>(() => Op(greatest)(power, guard, train, 0.1));
    }

    [Theory]
    [InlineData(true)]
    [InlineData(false)]
    public void OneSidedEndsAreCellAveraging(bool greatest)
    {
        // exactly: the end cells, with no training cells on one side, take CaCfar's sum (ADR 0700)
        var rng = new Random(700);
        var power = new double[60];
        for (int i = 0; i < power.Length; i++)
            power[i] = -Math.Log(1.0 - rng.NextDouble());
        CfarDetection r = Op(greatest)(power, 1, 20, 0.01);
        CfarDetection ca = Dsp.CaCfar(power, 1, 20, 0.01);
        Assert.Equal(ca.Thresholds[..2], r.Thresholds[..2]);
        Assert.Equal(ca.Thresholds[^2..], r.Thresholds[^2..]);
    }

    [Theory]
    [InlineData(true)]
    [InlineData(false)]
    public void TwoSidedMeansAreSummedInOrder(bool greatest)
    {
        // exactly: on all ones the middle threshold is alpha itself, so each middle threshold is
        // alpha times the greater or smaller side's sum, added first to last, over its count
        var rng = new Random(700);
        var x = new double[80];
        for (int i = 0; i < x.Length; i++)
            x[i] = -40.0 * Math.Log(1.0 - rng.NextDouble());
        double alpha = Op(greatest)(Enumerable.Repeat(1.0, 80).ToArray(), 0, 16, 1e-3).Thresholds[40];
        double[] got = Op(greatest)(x, 0, 16, 1e-3).Thresholds;
        for (int n = 16; n < 64; n++)
        {
            double left = 0, right = 0;
            for (int i = n - 16; i < n; i++)
                left += x[i];
            for (int i = n + 1; i < n + 17; i++)
                right += x[i];
            double mean = greatest ? Math.Max(left / 16, right / 16) : Math.Min(left / 16, right / 16);
            Assert.Equal(alpha * mean, got[n]);
        }
    }
}
