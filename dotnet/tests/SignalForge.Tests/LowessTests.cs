using Xunit;

namespace SignalForge.Tests;

/// <summary>LOWESS (ADR 0713).</summary>
public class LowessTests
{
    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(7)]
    [InlineData(20)]
    public void ALineComesBack(int span)
    {
        double[] x = [.. Enumerable.Range(0, 20).Select(j => 1.5 - 0.25 * j)];
        double[] y = Dsp.Lowess(x, span);
        for (int j = 0; j < x.Length; j++)
            Assert.True(Math.Abs(y[j] - x[j]) <= 1e-14, $"{j}: {y[j]}");
    }

    [Fact]
    public void PassesShrugOffOutliers()
    {
        var rng = new Random(713);
        double[] truth = [.. Enumerable.Range(0, 200).Select(j => Math.Sin(2 * Math.PI * j / 100))];
        double[] x = [.. truth.Select(v => v + 0.05 * Gaussian(rng))];
        foreach (int j in new[] { 30, 90, 150 })
            x[j] += 5.0;
        double[] robust = Dsp.Lowess(x, 21);
        double[] plain = Dsp.Lowess(x, 21, iterations: 0);
        Assert.True(robust.Zip(truth).Max(p => Math.Abs(p.First - p.Second)) < 0.1);
        Assert.True(plain.Zip(truth).Max(p => Math.Abs(p.First - p.Second)) > 0.3);
    }

    [Theory]
    [InlineData(1000)]
    [InlineData(-1000)]
    public void ScalesExactly(int shift)
    {
        double[] x = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5, 6.0, 1.0, 2.25];
        double[] scaled = Dsp.Lowess([.. x.Select(v => Math.ScaleB(v, shift))], 5);
        Assert.Equal(Dsp.Lowess(x, 5).Select(v => Math.ScaleB(v, shift)), scaled);
    }

    [Fact]
    public void ALoneWeightedSampleGivesItsValue()
    {
        // after the first fit the bisquare zeroes samples 0, 1 and 2, and sample 4 is at the
        // tricube's edge, so only sample 3 weighs in the first window and the fit there is its value
        double[] y = Dsp.Lowess([39.0, -57.0, 2.0, -3.0, -3.0, -3.0, -1.0, -1.0], 5, 1);
        Assert.Equal(-3.0, y[0], 1e-14);
    }

    [Theory]
    [InlineData(4)]
    [InlineData(7)]
    [InlineData(20)]
    public void AParabolaComesBackAtDegreeTwo(int span)
    {
        double[] x = [.. Enumerable.Range(0, 20).Select(j => 0.5 - 0.25 * j + 0.125 * j * j)];
        double[] y = Dsp.Lowess(x, span, degree: 2);
        for (int j = 0; j < x.Length; j++)
            Assert.True(Math.Abs(y[j] - x[j]) <= 1e-12, $"{j}: {y[j]}");
    }

    [Fact]
    public void DegreeZeroIsTheWeightedMean()
    {
        // by hand: at 0 the window 0..2 has h = 2 and weights 1, 343/512, 0 on (0, 3): 343/285
        double[] y = Dsp.Lowess([0.0, 3.0, 0.0, 0.0], 3, 0, 0);
        Assert.Equal(343.0 / 285.0, y[0], 1e-15);
        Assert.Equal([3.0, 0.0, 0.0], y[1..]);
    }

    [Fact]
    public void DegreeTwoThroughThreeWeighingSamples()
    {
        // at 2 only 1, 2 and 3 weigh: the parabola through (-1, 0), (0, 1), (1, 0) gives 1
        Assert.Equal(1.0, Dsp.Lowess([0.0, 0.0, 1.0, 0.0, 0.0], 5, 0, 2)[2], 1e-15);
        Assert.Equal(256.0 / 599.0, Dsp.Lowess([0.0, 0.0, 1.0, 0.0, 0.0], 5, 0)[2], 1e-15);
    }

    [Fact]
    public void DegreeTwoDropsToTheLineWhereTwoSamplesWeigh()
    {
        double[] x = [1.0, -2.0, 0.5, 4.0, -3.0];
        double[] y = Dsp.Lowess(x, 3, 0, 2);
        for (int j = 0; j < x.Length; j++)
            Assert.Equal(x[j], y[j], 1e-15);
    }

    [Theory]
    [InlineData(1000)]
    [InlineData(-1000)]
    public void DegreeTwoScalesExactly(int shift)
    {
        double[] x = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5, 6.0, 1.0, 2.25];
        double[] scaled = Dsp.Lowess([.. x.Select(v => Math.ScaleB(v, shift))], 6, degree: 2);
        Assert.Equal(Dsp.Lowess(x, 6, degree: 2).Select(v => Math.ScaleB(v, shift)), scaled);
    }

    [Theory]
    [InlineData(-1)]
    [InlineData(3)]
    public void RejectsABadDegree(int degree)
    {
        var e = Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.Lowess([1.0, 2.0, 3.0], 2, 3, degree));
        Assert.Equal("degree", e.ParamName);
    }

    [Theory]
    [InlineData(0)]
    [InlineData(1)]
    [InlineData(2)]
    public void TheLargestDoubleComesBack(int degree)
    {
        // every fit of constant data is that constant; at ±M the rotations can round the scaled fit a few ulps either
        // side, and past M is within rounding of M, not beyond the doubles (ADR 0732)
        foreach (double v in new[] { double.MaxValue, -double.MaxValue })
        {
            for (int n = 2; n <= 12; n++)
            {
                for (int span = 2; span <= n; span++)
                {
                    foreach (int its in new[] { 0, 3 })
                        Assert.All(Dsp.Lowess(Enumerable.Repeat(v, n).ToArray(), span, its, degree), y => Assert.Equal(v, y, 1e-14 * double.MaxValue));
                }
            }
        }
    }

    [Theory]
    [InlineData(0)]
    [InlineData(1)]
    [InlineData(2)]
    public void TheLargestDoubleComesBackAtLongSpans(int degree)
    {
        // the rotations' rounding grows with the span: constant M overshoots by about 2⁻⁴⁶ at span 2000 and more
        // beyond, which is still rounding (ADR 0734)
        foreach (int n in new[] { 2000, 3000 })
        {
            foreach (int its in new[] { 0, 3 })
                Assert.All(Dsp.Lowess(Enumerable.Repeat(double.MaxValue, n).ToArray(), n, its, degree), y => Assert.Equal(double.MaxValue, y, 1e-12 * double.MaxValue));
        }
    }

    [Fact]
    public void AFitJustPastTheRoundingThrows()
    {
        // one sample below M and six at M, span 6, degree 2, no pass: the exact parabola at 2 is past M by 1.2e-14 of
        // it at the first value, within rounding, and by 2.0e-14 at the second, beyond the span's rounding
        // (2⁻⁴⁶ + 6 · 2⁻⁵² = 1.55e-14), from the exact generator (ADR 0734)
        static double[] Samples(double first) => [first, .. Enumerable.Repeat(double.MaxValue, 6)];
        Assert.Equal(double.MaxValue, Dsp.Lowess(Samples(1.7976931348620367e308), 6, 0, 2)[2]);
        var e = Assert.Throws<ArgumentException>(() => Dsp.Lowess(Samples(1.7976931348618507e308), 6, 0, 2));
        Assert.Contains("exceeds the largest double", e.Message, StringComparison.Ordinal);
    }

    [Theory]
    [InlineData(1.797693134822399e308, false)]
    [InlineData(1.7976931347601287e308, true)]
    public void TheRoundingGrowsWithTheSpan(double drop, bool past)
    {
        // span 200, degree 1, no pass, 199 samples at M and the 101st lowered: the line at the first is past M by
        // 4.7e-14 of it at the first value and 1.2e-13 at the second, either side of the span's rounding
        // (2⁻⁴⁶ + 200 · 2⁻⁵² = 5.9e-14), from the exact generator (ADR 0734)
        double[] x = [.. Enumerable.Repeat(double.MaxValue, 200)];
        x[100] = drop;
        if (past)
        {
            var e = Assert.Throws<ArgumentException>(() => Dsp.Lowess(x, 200, 0, 1));
            Assert.Contains("exceeds the largest double", e.Message, StringComparison.Ordinal);
        }
        else
        {
            Assert.Equal(double.MaxValue, Dsp.Lowess(x, 200, 0, 1)[0]);
        }
    }

    [Fact]
    public void AFitBeyondTheDoublesThrows()
    {
        // the exact fit at 0 of (1, 1, -1, 1e308/M) times s*M, span 4, no pass, is 1.2395 s M, from the
        // exact generator: 0.9916 M at s = 0.8 comes back, 1.004 M at s = 0.81 throws
        const double big = double.MaxValue;
        double[] Scaled(double s) => [s * big, s * big, -s * big, s * 1e308];
        Assert.Equal(0.9916356357097069 * big, Dsp.Lowess(Scaled(0.8), 4, 0)[0], 1e-14 * big);
        var e = Assert.Throws<ArgumentException>(() => Dsp.Lowess(Scaled(0.81), 4, 0));
        Assert.Equal("samples", e.ParamName);
    }

    [Fact]
    public void RejectsBadArguments()
    {
        Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0], 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.Lowess([1.0, 2.0, 3.0], 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.Lowess([1.0, 2.0, 3.0], 4));
        Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.Lowess([1.0, 2.0, 3.0], 2, -1));
        Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0, double.PositiveInfinity, 3.0], 2));
    }

    [Theory]
    [InlineData(0, 2)]
    [InlineData(1, 3)]
    [InlineData(2, 6)]
    [InlineData(1, 11)]
    [InlineData(2, 11)]
    public void PositionsAtTheIndicesAreTheDefault(int degree, int span)
    {
        // Cleveland's sliding window at 0, 1, ..., N - 1 is the default window, ties to the left (ADR 0733); the
        // rows are scaled differently, so the two agree to rounding
        var rng = new Random(733);
        double[] x = [.. Enumerable.Range(0, 11).Select(_ => Gaussian(rng))];
        x[4] += 6.0;
        double[] p = [.. Enumerable.Range(0, 11).Select(j => (double)j)];
        double[] got = Dsp.Lowess(x, p, span, degree: degree);
        double[] want = Dsp.Lowess(x, span, degree: degree);
        for (int j = 0; j < x.Length; j++)
            Assert.True(Math.Abs(got[j] - want[j]) <= 1e-13, $"{j}: {got[j]} {want[j]}");
    }

    [Fact]
    public void PositionsHandExample()
    {
        // positions (0, 1, 3), samples (0, 3, 0), span 3, no pass: (0, 3, 0); degree 0 at 0 is the weighted mean
        // 3 (26/27)^3 / (1 + (26/27)^3) = 52728/37259
        double[] p = [0.0, 1.0, 3.0];
        double[] got = Dsp.Lowess([0.0, 3.0, 0.0], p, 3, 0);
        Assert.Equal(0.0, got[0], 1e-15);
        Assert.Equal(3.0, got[1], 1e-15);
        Assert.Equal(0.0, got[2], 1e-15);
        Assert.Equal(52728.0 / 37259.0, Dsp.Lowess([0.0, 3.0, 0.0], p, 3, 0, 0)[0], 1e-15);
    }

    [Fact]
    public void TiedPositionsCountOnce()
    {
        // positions (0, 0, 1, 1), span 2: each window is one tied pair, h = 0, and one distinct position fixes
        // only the mean (ADR 0733)
        double[] got = Dsp.Lowess([1.0, 3.0, 5.0, 7.0], [0.0, 0.0, 1.0, 1.0], 2, 0);
        double[] want = [2.0, 2.0, 6.0, 6.0];
        for (int j = 0; j < 4; j++)
            Assert.Equal(want[j], got[j], 1e-15 * want[j]);
    }

    [Theory]
    [InlineData(1, 3)]
    [InlineData(1, 9)]
    [InlineData(2, 5)]
    [InlineData(2, 30)]
    public void APolynomialInThePositionsComesBack(int degree, int span)
    {
        var rng = new Random(span);
        var p = new double[30];
        double at = -20.0;
        for (int j = 0; j < 30; j++)
            p[j] = at += 0.01 + 2.99 * rng.NextDouble();
        double[] x = [.. p.Select(v => 1.5 - 0.25 * v + (degree == 2 ? 0.0625 * v * v : 0.0))];
        double top = x.Max(Math.Abs);
        double[] got = Dsp.Lowess(x, p, span, degree: degree);
        for (int j = 0; j < 30; j++)
            Assert.True(Math.Abs(got[j] - x[j]) <= 1e-12 * top, $"{j}: {got[j]} {x[j]}");
    }

    [Fact]
    public void ClusteredPositionsDoNotUnderflow()
    {
        // offsets of 1e-200 square to 0, so the rows take them relative to the weighing spread (ADR 0733)
        double[] got = Dsp.Lowess([5.0, 7.0, 100.0], [0.0, 1e-200, 0.5], 3, 0);
        Assert.Equal(5.0, got[0], 5e-15);
        Assert.Equal(7.0, got[1], 7e-15);
        double[] y = [1.0, 2.0, 5.0, 10.0, 0.0];
        double[] q = Dsp.Lowess(y, [0.0, 1e-200, 2e-200, 3e-200, 1.0], 4, 0, 2);
        for (int j = 0; j < 4; j++)
            Assert.Equal(y[j], q[j], 1e-14 * y[j]);
    }

    [Fact]
    public void AWeightlessFarPositionDoesNotOverflow()
    {
        // 1e300 weighs 0 at 0 and 1e-300; over the weighing spread 1e-300 it overflows (ADR 0733)
        double[] got = Dsp.Lowess([5.0, 7.0, 100.0], [0.0, 1e-300, 1e300], 3, 0);
        Assert.Equal(5.0, got[0], 1e-14);
        Assert.Equal(7.0, got[1], 1e-14);
        Assert.Equal(100.0, got[2], 1e-13);
    }

    [Fact]
    public void PositionsScaleAndSpanTheDoubles()
    {
        var rng = new Random(7330);
        var p = new double[25];
        double at = 0;
        for (int j = 0; j < 25; j++)
            p[j] = at += 2.0 * rng.NextDouble();
        double[] x = [.. Enumerable.Range(0, 25).Select(_ => Gaussian(rng))];
        double[] baseFit = Dsp.Lowess(x, p, 7, degree: 2);
        foreach (int e in new[] { -1000, 900 })
        {
            double[] got = Dsp.Lowess(x, [.. p.Select(v => Math.ScaleB(v, e))], 7, degree: 2);
            for (int j = 0; j < 25; j++)
                Assert.True(Math.Abs(got[j] - baseFit[j]) <= 1e-13, $"{e} {j}");
        }
        // differences up to 2M are taken at half scale where they would overflow
        double big = double.MaxValue;
        foreach (int span in new[] { 4, 5 })
        {
            double[] line = Dsp.Lowess([1.0, 2.0, 3.0, 4.0, 5.0], [-big, -0.5 * big, 0.0, 0.5 * big, big], span);
            for (int j = 0; j < 5; j++)
                Assert.Equal(j + 1.0, line[j], 1e-14 * (j + 1));
        }
    }

    [Fact]
    public void OnlyAWindowThatOverflowsIsAtHalfScale()
    {
        // halving 5e-324 rounds it to 0, so a window at half scale would join 0 and 5e-324; span 2 at degree 0 weighs
        // one position each, so the fit is each sample (ADR 0733). Exact generator
        Assert.Equal([1, 2, 4, 8], Dsp.Lowess([1, 2, 4, 8], [0, 5e-324, 1e-323, 1.5e-323], 2, degree: 0));
    }

    [Fact]
    public void APivotRoundedToZeroDropsTheDegree()
    {
        // at 0 the weighing positions are (0, 1e-200, 2e-200, 0.5): four, so no interpolation; 1e-200 over 0.5 squares
        // to 0 in the rotations, the degree 2 pivot is 0 and the fit is the line, (2, 2, 2, 0, 5) by the exact
        // generator at degree 1 (ADR 0733)
        double[] got = Dsp.Lowess([1.0, 2.0, 3.0, 0.0, 5.0], [0.0, 1e-200, 2e-200, 0.5, 1.0], 5, 0, 2);
        double[] want = [2.0, 2.0, 2.0, 0.0, 5.0];
        for (int j = 0; j < 5; j++)
            Assert.Equal(want[j], got[j], 1e-15 * Math.Max(1.0, Math.Abs(want[j])));
    }

    [Theory]
    [InlineData(1e-6)]
    [InlineData(1e-12)]
    [InlineData(1e-20)]
    [InlineData(1e-200)]
    public void AnInterpolatingFitIsTheSamples(double gap)
    {
        // at 0 and gap the weighing positions are (0, gap, 0.5): three, so the exact parabola interpolates and the fit
        // at each is its sample, however close 0 and gap are (ADR 0735)
        double[] got = Dsp.Lowess([1.0, 2.0, 0.0, 5.0], [0.0, gap, 0.5, 1.0], 4, 0, 2);
        double[] want = [1.0, 2.0, 0.0, 5.0];
        for (int j = 0; j < 4; j++)
            Assert.Equal(want[j], got[j], 1e-15 * Math.Max(1.0, Math.Abs(want[j])));
    }

    [Theory]
    [InlineData(0)]
    [InlineData(2)]
    public void AnInterpolatingFitIsTheTiedMean(int iterations)
    {
        // at 1 the weighing positions are (1e-9, 0.5, 1), 1e-9 weighing 2.7e-26: the parabola interpolates, so the fit
        // is the mean of the samples at 1, 4.5 (ADR 0735). Exact generator: (2, 2, 2, 0, 4.5, 4.5)
        double[] got = Dsp.Lowess([1.0, 3.0, 2.0, 0.0, 5.0, 4.0], [0.0, 0.0, 1e-9, 0.5, 1.0, 1.0], 6, iterations, 2);
        double[] want = [2.0, 2.0, 2.0, 0.0, 4.5, 4.5];
        for (int j = 0; j < 6; j++)
            Assert.Equal(want[j], got[j], 1e-15 * Math.Max(1.0, Math.Abs(want[j])));
    }

    public static TheoryData<double, double[]> CloseTriples() => new()
    {
        { 1e-8, [1.161577617146777e-17, 0.83333334, 0.33333332666666654, -1.0 / 6, 1.19e-16] },
        { 1e-16, [0.0, 0.8333333333333334, 0.33333333333333326, -1.0 / 6, 0.0] },
        { 1e-100, [0.0, 0.8333333333333334, 0.3333333333333333, -1.0 / 6, 0.0] },
    };

    [Theory]
    [MemberData(nameof(CloseTriples))]
    public void ACloseTripleInALeastSquaresFit(double gap, double[] want)
    {
        // four distinct weighing positions, three of them gap apart: a least squares parabola whose coefficients grow
        // as 1/gap; with the constant column first the back-substitution cancelled them, 0.05 lost at 1e-16 and the
        // degree at 1e-100 (ADR 0737). Exact generator
        double[] got = Dsp.Lowess([0.0, 1.0, 0.0, 0.0, 0.0], [-1.0, 0.0, gap, 2 * gap, 0.5], 5, 0, 2);
        for (int j = 0; j < 5; j++)
            Assert.True(Math.Abs(got[j] - want[j]) <= 4e-16 + 1e-15 * Math.Abs(want[j]), $"[{j}] {got[j]} != {want[j]}");
    }

    public static TheoryData<double[], double[], int, int, int, double[]> FewPositionsWeigh() => new()
    {
        // at 0 and 2 both samples weigh 0 after the pass and only 4 weighs (6 is at the edge): one distinct position, not
        // the sample's own, so the degree 0 fit there
        { [1, 20, 2, 1, 2], [0, 2, 4, 6, 6], 4, 1, 1, [2, 2, 2, 1.5, 1.5] },
        // after the first pass the three at 5 weigh 0 and two distinct positions weigh: the line, a degree 2 fit there
        // being singular
        { [1, 1, -60, 20, 2, 1, 3], [1, 3, 5, 5, 5, 6, 6], 7, 2, 2, [1, 1, 2, 2, 2, 2, 2] },
        // at 1 nothing weighs after the pass: the samples themselves
        { [-1, 60, -2, -2, -1, 3], [1, 1, 2, 2, 3, 5], 4, 1, 0, [-1, 60, -2, -2, -1.5795665802002055, 1.9151072589866693] },
    };

    [Theory]
    [MemberData(nameof(FewPositionsWeigh))]
    public void AFitBelowTheDegreeWhereFewPositionsWeigh(double[] x, double[] p, int span, int iterations, int degree, double[] want)
    {
        // the lower degrees are fitted where the sample's own position weighs 0 and fewer distinct positions than
        // coefficients weigh (ADR 0737). Exact generator
        double[] got = Dsp.Lowess(x, p, span, iterations, degree);
        for (int j = 0; j < want.Length; j++)
            Assert.True(Math.Abs(got[j] - want[j]) <= 1e-15 * Math.Abs(want[j]), $"[{j}] {got[j]} != {want[j]}");
    }

    [Theory]
    [InlineData(2, new[] { 1, -1, 0.5, 0.25 })]
    [InlineData(1, new[] { 0, 0, 0.5, 0.25 })]
    public void AnOffsetThatUnderflowsIsNotTheOwnPosition(int degree, double[] want)
    {
        // at 0 and 5e-324 the weighing positions are (0, 5e-324, 4): v = 5e-324/8 underflows to 0, but three distinct
        // positions weigh, so the exact parabola interpolates and the fit is the sample, not the mean of the two; the
        // line, a least squares fit, is that mean (ADR 0738). Exact generator
        double[] got = Dsp.Lowess([1, -1, 0.5, 0.25], [0, 5e-324, 4, 8], 4, 0, degree);
        for (int j = 0; j < want.Length; j++)
            Assert.True(Math.Abs(got[j] - want[j]) <= 1e-15 * Math.Abs(want[j]), $"[{j}] {got[j]} != {want[j]}");
    }

    public static TheoryData<double[], double[], int, int, int, double[]> DistinctPositions() => new()
    {
        // at 0 the weighing positions are (0, 0, 5e-324, 4): three, so the parabola interpolates and the fit is the mean
        // at 0, 2; four rows would make it least squares, where the underflowing v merges all three samples near 0
        { [1, 3, -1, 0.5, 0.25], [0, 0, 5e-324, 4, 8], 5, 0, 2, [2, 2, -1, 0.5, 0.25] },
        // 60 weighs 0 after a pass; the other samples at 1 still count, so at 1e-323 two positions weigh and the fit is
        // their weighted mean, not the sample
        { [0, 60, -3, 3, -2, -2], [1e-323, 1, 1, 1, 1, 3], 6, 2, 0, [-0.4028745967482742, -0.45346912271282735, -0.45346912271282735, -0.45346912271282735, -0.45346912271282735, -1.2752385499710277] },
    };

    [Theory]
    [MemberData(nameof(DistinctPositions))]
    public void EachDistinctPositionCountsOnce(double[] x, double[] p, int span, int iterations, int degree, double[] want)
    {
        // (ADR 0738) Exact generator
        double[] got = Dsp.Lowess(x, p, span, iterations, degree);
        for (int j = 0; j < want.Length; j++)
            Assert.True(Math.Abs(got[j] - want[j]) <= 1e-15 * Math.Abs(want[j]), $"[{j}] {got[j]} != {want[j]}");
    }

    [Fact]
    public void RejectsBadPositions()
    {
        Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0, 2.0, 3.0], [0.0, 1.0], 2));
        Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0, 2.0, 3.0], [0.0, 2.0, 1.0], 2));
        Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0, 2.0, 3.0], [0.0, double.NaN, 2.0], 2));
        var e = Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0, 2.0, 3.0], [0.0, double.PositiveInfinity, double.PositiveInfinity], 2));
        Assert.Equal("positions", e.ParamName);
        Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0, 2.0, 3.0], [0.0, 1.0, 2.0, 3.0], 2));
        Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0, 2.0, 3.0], [], 2));
        Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0, 2.0, 3.0], [1.0, 0.0, 2.0], 2));
        Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0, 2.0, 3.0], [double.NegativeInfinity, 0.0, 2.0], 2));
    }

    [Fact]
    public void PositionsAreCheckedFiniteBeforeTheirOrder()
    {
        // both languages name the same fault where both are present
        var e = Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0, 2.0, 3.0], [1.0, 0.0, double.NaN], 2));
        Assert.Contains("positions must be finite", e.Message, StringComparison.Ordinal);
    }

    private static double Gaussian(Random rng) =>
        Math.Sqrt(-2.0 * Math.Log(1.0 - rng.NextDouble())) * Math.Cos(2.0 * Math.PI * rng.NextDouble());
}
