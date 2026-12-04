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
        double[] x = new double[1000000];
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
        Assert.ThrowsAny<ArgumentException>(() => Dsp.WhittakerEilersCv([1.0, 2.0, 3.0], 1.0, 7));
    }
}
