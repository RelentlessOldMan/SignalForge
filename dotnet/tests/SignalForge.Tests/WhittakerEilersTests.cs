using Xunit;

namespace SignalForge.Tests;

/// <summary>Whittaker–Eilers smoother (ADRs 0715 and 0739).</summary>
public class WhittakerEilersTests
{
    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(7)]
    [InlineData(10)]
    public void KeepsPolynomialsBelowTheOrder(int order)
    {
        // D_d of a polynomial of degree d − 1 is 0, so integer samples come back exactly
        double[] x = [.. Enumerable.Range(0, 20).Select(k =>
        {
            double v = 0;
            for (int j = 0; j < order; j++)
                v = v * k + (j + 1) * (j % 2 == 0 ? 1 : -1);
            return v;
        })];
        Assert.Equal(x, Dsp.WhittakerEilers(x, 1e6, order));
    }

    private static readonly double[] SmX = [0.3, -0.7, 1.1, 0.4, -0.9, 0.2, 0.8, -0.6, 0.5, 1.3, -0.1];
    private static readonly double[] SmW = [1.0, 0.5, 2.0, 0.25, 1.5, 3.0, 0.75, 1.25, 0.4, 2.5, 0.6];

    [Theory]
    [InlineData(7, 0.5, false)]
    [InlineData(7, 1e3, true)]
    [InlineData(8, 1.0, true)]
    [InlineData(10, 0.5, false)]
    [InlineData(10, 0.5, true)]
    [InlineData(10, 1e3, false)]
    [InlineData(10, 1e12, false)]
    [InlineData(10, 1e12, true)]
    public void OneMoreSampleThanTheOrderIsShermanMorrison(int order, double smoothing, bool weighted)
    {
        // n = d + 1: D_d is one row δ of signed binomials, so (W + λδδᵀ)t = Wx gives
        // t = x − λW⁻¹δ(δᵀx)/(1 + λδᵀW⁻¹δ), a closed form for any order (review of ADR 0739)
        int n = order + 1;
        double[] x = SmX[..n];
        double[] w = weighted ? SmW[..n] : [.. Enumerable.Repeat(1.0, n)];
        double[] delta = new double[n];
        double c = 1;
        for (int k = 0; k < n; k++)
        {
            delta[k] = (order - k) % 2 == 0 ? c : -c;
            c = c * (order - k) / (k + 1);
        }
        double dx = 0, q = 0;
        for (int k = 0; k < n; k++)
        {
            dx += delta[k] * x[k];
            q += delta[k] * delta[k] / w[k];
        }
        q = 1 + (smoothing * q);
        double[] got = weighted ? Dsp.WhittakerEilers(x, smoothing, w, order) : Dsp.WhittakerEilers(x, smoothing, order);
        for (int k = 0; k < n; k++)
            Assert.Equal(x[k] - (smoothing * delta[k] / w[k] * dx / q), got[k], 1e-13);
    }

    [Fact]
    public void CycleHasNoMomentsBelowTheOrder()
    {
        // kᵖD_dᵀ = 0 for p < d, so the cycle is orthogonal to 1, k and k² at order 3
        var rng = new Random(5);
        double[] x = [.. Enumerable.Range(0, 100).Select(_ => rng.NextDouble() - 0.5)];
        double[] t = Dsp.WhittakerEilers(x, 50.0, 3);
        for (int p = 0; p < 3; p++)
        {
            double m = 0;
            for (int k = 0; k < x.Length; k++)
                m += Math.Pow(k / 100.0, p) * (x[k] - t[k]);
            Assert.True(Math.Abs(m) < 1e-11, $"moment {p}: {m}");
        }
    }

    [Fact]
    public void OrderTwoIsHodrickPrescott()
    {
        var rng = new Random(2);
        double[] x = [.. Enumerable.Range(0, 50).Select(_ => rng.NextDouble() - 0.5)];
        foreach (double lam in new[] { 0.25, 1.0, 1600.0 })
            Assert.Equal(Dsp.HodrickPrescott(x, lam), Dsp.WhittakerEilers(x, lam));
    }

    [Theory]
    [InlineData(1000)]
    [InlineData(-1000)]
    [InlineData(-1070)]
    public void ScalesWithTheSamples(int shift)
    {
        double[] x = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5, 3.0];
        double[] plain = Dsp.WhittakerEilers(x, 3.0, 4);
        double[] scaled = Dsp.WhittakerEilers([.. x.Select(v => Math.ScaleB(v, shift))], 3.0, 4);
        Assert.Equal(plain.Select(v => Math.ScaleB(v, shift)).ToArray(), scaled);
    }

    [Fact]
    public void ShortInputsAndNoSmoothingComeBack()
    {
        Assert.Equal([1.0, 4.0, 2.0], Dsp.WhittakerEilers([1.0, 4.0, 2.0], 10.0, 3));
        Assert.Equal([1.0, 4.0, 2.0, 5.0], Dsp.WhittakerEilers([1.0, 4.0, 2.0, 5.0], 0.0, 1));
        Assert.Equal(new double[6], Dsp.WhittakerEilers(new double[6], 9.0, 5));
    }

    [Theory]
    [InlineData(0)]
    [InlineData(11)]
    public void RejectsBadOrder(int order) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.WhittakerEilers([1.0, 2.0, 3.0], 1.0, order));

    [Theory]
    [InlineData(-1.0)]
    [InlineData(double.NaN)]
    [InlineData(double.PositiveInfinity)]
    public void RejectsBadSmoothing(double smoothing) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.WhittakerEilers([1.0, 2.0, 3.0], smoothing, 1));

    [Fact]
    public void RejectsBadSamples()
    {
        Assert.Throws<ArgumentException>(() => Dsp.WhittakerEilers([], 1.0, 1));
        Assert.Throws<ArgumentException>(() => Dsp.WhittakerEilers([1.0, double.NaN, 3.0], 1.0, 1));
    }

    [Fact]
    public void WeightedHandExample()
    {
        // d = 1, λ = 1, the middle sample a gap: tridiag(−1, 2, −1)t = (0, 0, 1), t = (1, 2, 3)/4
        double[] t = Dsp.WhittakerEilers([0.0, 5.0, 1.0], 1.0, [1.0, 0.0, 1.0], 1);
        Assert.Equal([0.25, 0.5, 0.75], t, (p, q) => Math.Abs(p - q) <= 1e-15);
    }

    [Fact]
    public void UnitWeightsMatchTheUnweightedSmoother()
    {
        var rng = new Random(3);
        double[] x = [.. Enumerable.Range(0, 30).Select(_ => rng.NextDouble() - 0.5)];
        double[] ones = [.. Enumerable.Repeat(1.0, 30)];
        Assert.Equal(Dsp.WhittakerEilers(x, 100.0, 3), Dsp.WhittakerEilers(x, 100.0, ones, 3),
            (p, q) => Math.Abs(p - q) <= 1e-12);
    }

    [Fact]
    public void AGapSampleIsIgnored()
    {
        double[] x = [1.0, 3.0, -2.0, 0.5, 2.5, -1.0, 0.25];
        double[] w = [1.0, 1.0, 0.0, 2.0, 1.0, 0.5, 1.0];
        double[] t = Dsp.WhittakerEilers(x, 10.0, w, 2);
        x[2] = 1.75;
        Assert.Equal(t, Dsp.WhittakerEilers(x, 10.0, w, 2));
    }

    [Fact]
    public void ALineFillsTheGaps()
    {
        // to rounding: the direct solve does not cancel D₂ exactly as the cycle form does
        double[] w = [1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 1];
        double[] x = [.. Enumerable.Range(0, 12).Select(k => w[k] == 0 ? 99.0 : 2.0 + 3.0 * k)];
        double[] t = Dsp.WhittakerEilers(x, 100.0, w);
        for (int k = 0; k < 12; k++)
            Assert.Equal(2.0 + 3.0 * k, t[k], 1e-13 * 35);
    }

    [Fact]
    public void WeightedScalesWithTheSamples()
    {
        double[] x = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5];
        double[] w = [1.0, 0.5, 0.0, 2.0, 1.0, 0.0, 1.0];
        double[] t = Dsp.WhittakerEilers(x, 3.0, w, 2);
        foreach (int k in new[] { 1000, -1000 })
        {
            double[] big = Dsp.WhittakerEilers([.. x.Select(v => Math.ScaleB(v, k))], 3.0, w, 2);
            Assert.Equal([.. t.Select(v => Math.ScaleB(v, k))], big);
        }
    }

    [Fact]
    public void WeightedWithoutSmoothingReturnsTheSamples() =>
        Assert.Equal([1.0, 2.0, 4.0], Dsp.WhittakerEilers([1.0, 2.0, 4.0], 0.0, [0.0, 0.0, 0.0]));

    [Fact]
    public void HugeSmoothingAgainstTwoWeightsGivesTheirLine()
    {
        // λ/w = 1e300: the trend is the line through the two weighted samples, 1 + k (ADR 0721)
        double[] t = Dsp.WhittakerEilers([1.0, 2.0, 0.5, 3.0, 2.5, 1.0], 1e300, [1.0, 1.0, 0, 0, 0, 0]);
        for (int k = 0; k < 6; k++)
            Assert.Equal(1.0 + k, t[k], 1e-14 * (1.0 + k));
    }

    [Theory]
    [InlineData(5e-324, 1e10)]
    [InlineData(1e-200, 1.0)]
    [InlineData(1.0, 1e200)]
    public void HugeSmoothingAgainstTheWeightsGivesTheLeastSquaresLine(double w, double smoothing)
    {
        // λ/w at least 1e200, where W + λD_dᵀD_d is singular in doubles but the least-squares form is not: the
        // trend is the least-squares line 5/3 + (2/17.5)(k − 2.5), to far below rounding (ADR 0721)
        double[] t = Dsp.WhittakerEilers([1.0, 2.0, 0.5, 3.0, 2.5, 1.0], smoothing, [w, w, w, w, w, w]);
        for (int k = 0; k < 6; k++)
            Assert.Equal(5.0 / 3 + 2 / 17.5 * (k - 2.5), t[k], 1e-14);
    }

    [Fact]
    public void OrderOneAtHugeSmoothingGivesTheMean()
    {
        // order 1 starts R's rows with −1; against √(w/λ) near 1e-167 the trend is the mean
        double[] w = [5e-324, 5e-324, 5e-324, 5e-324, 5e-324, 5e-324];
        double[] t = Dsp.WhittakerEilers([1.0, 2.0, 0.5, 3.0, 2.5, 1.0], 1e10, w, 1);
        foreach (double v in t)
            Assert.Equal(5.0 / 3, v, 1e-14);
    }

    [Fact]
    public void SubnormalSquareRootRatiosKeepTheirDigits()
    {
        // √(w/λ) near 2⁻¹⁰⁴⁹, below the normal doubles: the trend is the weighted mean 37/21 to far below
        // rounding, where the unscaled solve lost 8 digits (ADR 0724)
        double[] w = [5e-324, 1e-323, 1.5e-323, 2e-323, 2.5e-323, 3e-323];
        double[] t = Dsp.WhittakerEilers([1.0, 2.0, 0.5, 3.0, 2.5, 1.0], double.MaxValue, w, 1);
        foreach (double v in t)
            Assert.Equal(37.0 / 21, v, 1e-15 * 37 / 21);
    }

    [Fact]
    public void WeightedCostIsLinearInTheLength()
    {
        // each row is rotated through at most d + 1 columns of R, so 200000 samples take well under a second; a
        // solve whose rows run on to the last column takes minutes (ADR 0723)
        var rng = new Random(723);
        var x = new double[200000];
        var w = new double[x.Length];
        for (int i = 0; i < x.Length; i++)
        {
            x[i] = rng.NextDouble() - 0.5;
            w[i] = 1.0;
        }
        var watch = System.Diagnostics.Stopwatch.StartNew();
        double[] t = Dsp.WhittakerEilers(x, 100.0, w);
        Assert.True(watch.Elapsed.TotalSeconds < 10, $"{watch.Elapsed.TotalSeconds} s");
        double[] plain = Dsp.WhittakerEilers(x, 100.0);
        for (int i = 0; i < x.Length; i++)
            Assert.Equal(plain[i], t[i], 1e-12);
    }

    [Fact]
    public void AnUnweightedTrendBeyondTheDoublesThrows()
    {
        // at λ = 1e300 the order-3 trend of (0, 0, 0, a, a) is its least-squares quadratic, (a/35)(−2, 1, 9, 22, 40)
        // to far below rounding, which ends at 8a/7: 5% past the largest double it throws, 5% below it does not
        // (ADR 0725)
        double[] lead = [-2.0 / 35, 1.0 / 35, 9.0 / 35, 22.0 / 35, 40.0 / 35];
        double a = double.MaxValue / (40.0 / 35);
        var ex = Assert.ThrowsAny<ArgumentException>(() =>
            Dsp.WhittakerEilers([0.0, 0.0, 0.0, a * 1.05, a * 1.05], 1e300, 3));
        Assert.Contains("exceeds", ex.Message, StringComparison.Ordinal);
        double[] t = Dsp.WhittakerEilers([0.0, 0.0, 0.0, a * 0.95, a * 0.95], 1e300, 3);
        for (int i = 0; i < 5; i++)
            Assert.Equal(lead[i] * (a * 0.95), t[i], double.MaxValue * 1e-13);
    }

    [Fact]
    public void ATrendBeyondTheDoublesThrows()
    {
        // the line through (0, 0) and (1, 1e308) is 2e308 at k = 2, past the largest double
        var ex = Assert.ThrowsAny<ArgumentException>(() =>
            Dsp.WhittakerEilers([0.0, 1e308, 5.0, 5.0], 1e300, [1.0, 1.0, 0, 0]));
        Assert.Contains("exceeds", ex.Message, StringComparison.Ordinal);
    }

    [Fact]
    public void TheLargestSquareRootRatioAllowed()
    {
        // w = 2¹⁰²³ against λ = 2⁻⁹⁷⁸: √(w/λ) = √2·2¹⁰⁰⁰, half the exponents' difference 1000, allowed, and the
        // trend is the samples to within λ/w; λ = 2⁻⁹⁷⁹ makes it 1001, which throws (ADRs 0723, 0724)
        double big = Math.ScaleB(1.0, 1023);
        double[] t = Dsp.WhittakerEilers([1.0, 2.0, 0.5], Math.ScaleB(1.0, -978), [big, big, big], 1);
        Assert.Equal([1.0, 2.0, 0.5], t);
        Assert.ThrowsAny<ArgumentException>(() =>
            Dsp.WhittakerEilers([1.0, 2.0, 0.5], Math.ScaleB(1.0, -979), [big, big, big], 1));
    }

    [Fact]
    public void WeightsTooLargeForTheSmoothingThrow()
    {
        // w/λ about 2²⁰⁹⁷: √(w/λ) above 2¹⁰⁰⁰, where the rotations could overflow
        var ex = Assert.ThrowsAny<ArgumentException>(() =>
            Dsp.WhittakerEilers([1.0, 2.0, 0.5], 5e-324, [1e308, 1e308, 1e308], 1));
        Assert.Contains("too large", ex.Message, StringComparison.Ordinal);
        Assert.Equal("weights", ex.ParamName);
    }

    [Theory]
    [InlineData(new[] { 1.0, 1.0, 1.0 })]
    [InlineData(new[] { 1.0, 1.0, 1.0, 1.0, 1.0 })]
    [InlineData(new[] { 1.0, -1.0, 1.0, 1.0 })]
    [InlineData(new[] { 1.0, double.NaN, 1.0, 1.0 })]
    [InlineData(new[] { 1.0, double.PositiveInfinity, 1.0, 1.0 })]
    [InlineData(new[] { 0.0, 0.0, 0.0, 3.0 })]
    public void RejectsBadWeights(double[] weights) =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilers([1.0, 2.0, 0.0, 3.0], 1.0, weights, 2));
}
