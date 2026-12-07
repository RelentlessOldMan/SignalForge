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

    [Fact]
    public void RejectsBadArguments()
    {
        Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0], 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.Lowess([1.0, 2.0, 3.0], 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.Lowess([1.0, 2.0, 3.0], 4));
        Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.Lowess([1.0, 2.0, 3.0], 2, -1));
        Assert.Throws<ArgumentException>(() => Dsp.Lowess([1.0, double.PositiveInfinity, 3.0], 2));
    }

    private static double Gaussian(Random rng) =>
        Math.Sqrt(-2.0 * Math.Log(1.0 - rng.NextDouble())) * Math.Cos(2.0 * Math.PI * rng.NextDouble());
}
