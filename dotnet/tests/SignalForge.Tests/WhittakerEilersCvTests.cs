using System.Diagnostics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Leave-one-out cross-validation of the Whittaker–Eilers smoother (ADR 0726).</summary>
public class WhittakerEilersCvTests
{
    [Fact]
    public void HandExample()
    {
        // x = (0, 1), d = 1, λ = 1: each sample left out is predicted by the other, so the leave-one-out residuals
        // are −1 and 1 and the score is 1
        Assert.Equal(1.0, Dsp.WhittakerEilersCv([0.0, 1.0], 1.0, 1), 1e-15);
    }

    [Fact]
    public void ThreeSamplesOrderOne()
    {
        // x = (0, 3, 0), d = 1, λ = 1. Leaving out the middle, the refit is (0, 0, 0), error 3. Leaving out the
        // first, t0 = t1 and (3 − t1)² + t2² + (t2 − t1)² is least at t1 = 2, t2 = 1, so the error is 0 − 2; the
        // last is the mirror image. The score is √((4 + 9 + 4)/3).
        Assert.Equal(Math.Sqrt(17.0 / 3), Dsp.WhittakerEilersCv([0.0, 3.0, 0.0], 1.0, 1), 1e-15);
    }

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    public void APolynomialBelowTheOrderScoresZero(int d)
    {
        double[] x = new double[12];
        for (int k = 0; k < 12; k++)
            x[k] = Math.Pow(k - 3, d - 1);
        Assert.Equal(0.0, Dsp.WhittakerEilersCv(x, 50.0, d), 1e-12);
    }

    [Fact]
    public void ScalesExactlyWithPowersOfTwo()
    {
        var rng = new Random(3);
        double[] x = new double[30];
        for (int i = 0; i < 30; i++)
            x[i] = rng.NextDouble() - 0.5;
        double b = Dsp.WhittakerEilersCv(x, 20.0, 2);
        foreach (int k in new[] { -1000, -300, 300, 1000 })
        {
            double[] s = x.Select(v => Math.ScaleB(v, k)).ToArray();
            Assert.Equal(Math.ScaleB(b, k), Dsp.WhittakerEilersCv(s, 20.0, 2));
        }
    }

    [Fact]
    public void AllZeroSamplesScoreZero() => Assert.Equal(0.0, Dsp.WhittakerEilersCv([0.0, 0.0, 0.0, 0.0, 0.0], 3.0));

    [Fact]
    public void CostIsLinearInTheLength()
    {
        var rng = new Random(5);
        double[] x = new double[200000];
        for (int i = 0; i < x.Length; i++)
            x[i] = rng.NextDouble();
        var sw = Stopwatch.StartNew();
        Dsp.WhittakerEilersCv(x, 1e4, 3);
        Assert.True(sw.Elapsed.TotalSeconds < 10);
    }

    [Fact]
    public void AScoreBeyondTheDoublesThrows()
    {
        double big = double.MaxValue;
        var ex = Assert.Throws<ArgumentException>(() => Dsp.WhittakerEilersCv([big, -big, big, -big, big, -big], 1e6, 3));
        Assert.Contains("exceeds", ex.Message, StringComparison.Ordinal);
    }

    [Fact]
    public void RejectsBadArguments()
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv([1.0, 2.0, 3.0], 0.0));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv([1.0, 2.0, 3.0], -1.0, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv([1.0, 2.0, 3.0], double.PositiveInfinity, 1));
        var shortEx = Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv([1.0, 2.0], 1.0, 2));
        Assert.Contains("longer than order", shortEx.Message, StringComparison.Ordinal);
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv([], 1.0, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv([1.0, double.NaN, 3.0], 1.0, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv([1.0, 2.0, 3.0], 1.0, 0));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv(new double[12], 1.0, 11));
    }

    [Fact]
    public void WeightedHandExample()
    {
        // x = (0, 3, 0), w = (1, 2, 1), d = 1, λ = 1. Leaving out the middle the refit is 0, error 3. Leaving out the
        // first, t0 = t1 and 2(3 − t1)² + t2² + (t2 − t1)² is least at t2 = t1/2, t1 = 12/5, error −12/5; the last is
        // the mirror image. √((2·144/25 + 2·9)/4) = √738/10 (ADR 0746)
        Assert.Equal(Math.Sqrt(738) / 10, Dsp.WhittakerEilersCv([0.0, 3.0, 0.0], 1.0, [1.0, 2.0, 1.0], 1), 1e-15);
    }

    [Theory]
    [InlineData(1, 1e-3)]
    [InlineData(2, 1.0)]
    [InlineData(3, 50.0)]
    [InlineData(4, 1e6)]
    [InlineData(6, 1e-3)]
    [InlineData(6, 50.0)]
    public void WeightsOfOneGiveTheUnweightedScore(int d, double lam)
    {
        var rng = new Random(746 + d);
        double[] x = new double[20];
        for (int i = 0; i < 20; i++)
            x[i] = rng.NextDouble() - 0.5;
        double want = Dsp.WhittakerEilersCv(x, lam, d);
        double got = Dsp.WhittakerEilersCv(x, lam, Enumerable.Repeat(1.0, 20).ToArray(), d);
        Assert.Equal(want, got, want * 1e-11);
    }

    [Fact]
    public void AGapIsNotScoredAndItsSampleIsUnused()
    {
        // to the bit: the samples' power of 2 comes from those weighted above 0 (ADR 0752)
        for (int seed = 0; seed < 40; seed++)
        {
            var rng = new Random(seed);
            double[] x = new double[12];
            for (int i = 0; i < 12; i++)
                x[i] = rng.NextDouble() - 0.5;
            double[] w = Enumerable.Repeat(1.0, 12).ToArray();
            w[5] = 0;
            double b = Dsp.WhittakerEilersCv(x, 3.0, w, 2);
            x[5] = 1e6;
            Assert.Equal(b, Dsp.WhittakerEilersCv(x, 3.0, w, 2));
        }
    }

    [Fact]
    public void AHugeGapSampleBesideTinySamples()
    {
        // 1e300 at a gap set the scale, the samples near 1e−300 went to 0 and so did the score; with the gap's sample
        // set to 0 instead, nothing else changes (ADR 0752)
        double[] x = [3e-300, -1e-300, 2e-300, 5e-301, 1e300, -2e-300, 1e-300, 4e-300];
        double[] w = [1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0];
        double[] z = [.. x];
        z[4] = 0;
        double want = Dsp.WhittakerEilersCv(z, 3.0, w, 2);
        Assert.True(want > 1e-301);
        Assert.Equal(want, Dsp.WhittakerEilersCv(x, 3.0, w, 2));
    }

    [Theory]
    [InlineData(4, 11)]
    [InlineData(0, 11)]
    [InlineData(4, 20)]
    [InlineData(9, 16)]
    public void GapsAtTheEndsKeepTheDigits(int lo, int hi)
    {
        // gaps before the first weight above 0 and after the last change no scored error, so the score is the
        // trimmed samples' exactly; left in, R's rows over them lost digits, 0.0213 for the exact 0.00272 at samples
        // 4 to 10 of 20 (review of ADR 0746, ADR 0750)
        double[] x = new double[20], w = new double[20];
        for (int k = 0; k < 20; k++)
        {
            bool kept = lo <= k && k < hi;
            x[k] = kept ? Math.Sin(k / 3.0) + (0.3 * Math.Cos(1.7 * k)) : 1e6;
            w[k] = kept ? 1.0 : 0.0;
        }
        double want = Dsp.WhittakerEilersCv(x.AsSpan(lo..hi), 1e10, w.AsSpan(lo..hi), 6);
        Assert.Equal(want, Dsp.WhittakerEilersCv(x, 1e10, w, 6), want * 1e-10);
    }

    [Theory]
    [InlineData(1e-310, 1.0)]
    [InlineData(5e-324, 1.0)]
    [InlineData(5e-324, 1e300)]
    [InlineData(1e-200, 1e300)]
    public void WeightsFarBelowTheSmoothing(double w, double lam)
    {
        // below w/λ = 2^−600 the trend is the weighted polynomial fit to far below rounding, so λ is lowered to 2^600 w;
        // left alone, R's rows 2^515 apart overflowed the recurrence and raised "singular in doubles" (review of ADR
        // 0746, ADR 0751). Equal weights: the limit is the score at weights 1 and λ = 2^700
        double[] x = [1.0, 2.0, 0.5, 3.0, 1.5];
        double want = Dsp.WhittakerEilersCv(x, Math.ScaleB(1.0, 700), [1.0, 1.0, 1.0, 1.0, 1.0], 2);
        Assert.Equal(want, Dsp.WhittakerEilersCv(x, lam, Enumerable.Repeat(w, 5).ToArray(), 2), want * 1e-14);
    }

    [Theory]
    [InlineData(1, 1e20, 1.373028263208827)]
    [InlineData(3, 1e300, 1.5509584497761453)]
    [InlineData(6, double.MaxValue, 2.8077944540650748)]
    public void UnweightedAtThePolynomialLimit(int order, double smoothing, double want)
    {
        // each sample predicted by the least-squares polynomial of degree order − 1 through the rest, solved exactly in
        // rationals (ADR 0754)
        double[] x = [0.3, -1.2, 0.8, 2.1, -0.4, 1.7, -2.2, 0.9, 0.1, -1.5, 1.1, -0.6];
        Assert.Equal(want, Dsp.WhittakerEilersCv(x, smoothing, order), want * 1e-12);
    }

    [Fact]
    public void TheWeightsAreCheckedLast()
    {
        // as in Python: order, smoothing, samples, then weights, so both name the same bad argument first
        double[] x = [1.0, 2.0, 0.5, 3.0];
        double[] shortW = [1.0, 1.0];
        Assert.Equal("order", Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv(x, 1.0, shortW, 11)).ParamName);
        Assert.Equal("smoothing", Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv(x, -1.0, shortW, 2)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.WhittakerEilersCv([1.0, double.NaN, 0.5, 3.0], 1.0, shortW, 2)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv(x, 1.0, [-1.0], 4)).ParamName);
    }

    [Theory]
    [InlineData(2, 6, 1e10, 2.361758465658604)]
    [InlineData(4, 6, 1e6, 1.0418144140830017)]
    [InlineData(4, 4, 1e10, 2.2951968734970887)]
    [InlineData(4, 6, 1e10, 1.0418144140829548)]
    [InlineData(3, 5, 1.0, 0.9147875909735)]
    public void WeightsOverSixteenDecades(int heavy, int order, double lam, double want)
    {
        // every heavy-th weight 1e8, the rest 1e−8: the heavy samples' 1 − h cancelled and so did the other form, up to 5
        // times off (review of ADR 0746); each refit is now solved directly (ADR 0753). Expected values from exact
        // rational refits
        double[] x = [0.3, -1.2, 0.8, 2.1, -0.4, 1.7, -2.2, 0.9, 0.1, -1.5, 1.1, -0.6, 0.5];
        double[] w = new double[13];
        for (int i = 0; i < 13; i++)
            w[i] = i % heavy == 1 ? 1e8 : 1e-8;
        Assert.Equal(want, Dsp.WhittakerEilersCv(x, lam, w, order), want * 1e-12);
    }

    [Fact]
    public void WeightsNearTheLargestDouble()
    {
        // their sum is past the doubles unless each is scaled by the largest's power of 2 first; the score depends on
        // the weights only through w/λ, so 2^−1000 times both gives it again (ADR 0752)
        double[] x = [0.3, -1.2, 0.8, 0.1, -0.4, 1.5, 0.2, -0.7];
        double[] w = [1.7e308, 1.1e308, 1.7e308, 0.9e308, 1.7e308, 1.7e308, 1.3e308, 1.7e308];
        double small = Math.ScaleB(1.0, -1000);
        double want = Dsp.WhittakerEilersCv(x, small, w.Select(v => v * small).ToArray(), 2);
        Assert.Equal(want, Dsp.WhittakerEilersCv(x, 1.0, w, 2), want * 1e-14);
    }

    [Fact]
    public void WeightedScalings()
    {
        var rng = new Random(9);
        double[] x = new double[18], w = new double[18];
        for (int i = 0; i < 18; i++)
        {
            x[i] = rng.NextDouble() - 0.5;
            w[i] = 0.5 + (1.5 * rng.NextDouble());
        }
        double b = Dsp.WhittakerEilersCv(x, 20.0, w, 2);
        // the weights and the smoothing times one factor leave the trend and the score alone
        Assert.Equal(b, Dsp.WhittakerEilersCv(x, 80.0, w.Select(v => 4 * v).ToArray(), 2), b * 1e-14);
        foreach (int k in new[] { -1000, 1000 })
            Assert.Equal(Math.ScaleB(b, k), Dsp.WhittakerEilersCv(x.Select(v => Math.ScaleB(v, k)).ToArray(), 20.0, w, 2));
    }

    [Fact]
    public void ExactlyOneMoreWeightThanTheOrder()
    {
        // x = (1, 9, 4), w = (3, 0, 1), d = 1: each scored sample is predicted by the other, errors −3 and 3, score 3
        Assert.Equal(3.0, Dsp.WhittakerEilersCv([1.0, 9.0, 4.0], 2.0, [3.0, 0.0, 1.0], 1), 3e-15);
    }

    [Theory]
    [InlineData(new[] { 1.0, 1.0, 1.0 })]
    [InlineData(new[] { 1.0, -1.0, 1.0, 1.0 })]
    [InlineData(new[] { 1.0, double.NaN, 1.0, 1.0 })]
    [InlineData(new[] { 1.0, double.PositiveInfinity, 1.0, 1.0 })]
    [InlineData(new[] { 1.0, 0.0, 0.0, 1.0 })]
    [InlineData(new[] { 0.0, 0.0, 0.0, 0.0 })]
    public void WeightedRejectsBadWeights(double[] w)
    {
        var ex = Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv([1.0, 2.0, 0.5, 3.0], 1.0, w, 2));
        Assert.Equal("weights", ex.ParamName);
    }

    [Fact]
    public void OnlyOrderWeightsAboveZeroAreRefusedByTheirRule()
    {
        // without the rule each leave-one-out refit would be short of a weight, and h = 1 would be refused later
        // as a singular system
        var ex = Assert.ThrowsAny<ArgumentException>(() =>
            Dsp.WhittakerEilersCv([1.0, 2.0, 0.5, 3.0], 1.0, [1.0, 0.0, 0.0, 1.0], 2));
        Assert.Contains("more than order", ex.Message, StringComparison.Ordinal);
    }
}
