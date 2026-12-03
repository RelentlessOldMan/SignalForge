using Xunit;

namespace SignalForge.Tests;

/// <summary>Hodrick–Prescott trend (ADR 0710).</summary>
public class HodrickPrescottTests
{
    [Fact]
    public void KeepsTheSumAndTheLine()
    {
        // 1ᵀD₂ᵀ = 0 and kᵀD₂ᵀ = 0, so the cycle sums to 0 and has no linear part
        var rng = new Random(7);
        double[] x = [.. Enumerable.Range(0, 200).Select(_ => rng.NextDouble() - 0.5)];
        double[] t = Dsp.HodrickPrescott(x, 1600.0);
        double sum = 0, moment = 0;
        for (int k = 0; k < x.Length; k++)
        {
            sum += x[k] - t[k];
            moment += k * (x[k] - t[k]);
        }
        Assert.True(Math.Abs(sum) < 1e-12, $"sum {sum}");
        Assert.True(Math.Abs(moment) < 1e-9, $"moment {moment}");
    }

    [Fact]
    public void ReproducesALine()
    {
        double[] x = [.. Enumerable.Range(0, 9).Select(k => 3.0 * k - 1.0)];
        Assert.Equal(x, Dsp.HodrickPrescott(x, 1e6));
    }

    [Theory]
    [InlineData(1000)]
    [InlineData(-1000)]
    [InlineData(-1070)]
    public void ScalesWithTheSamples(int shift)
    {
        double[] x = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5];
        double[] plain = Dsp.HodrickPrescott(x, 3.0);
        double[] scaled = Dsp.HodrickPrescott([.. x.Select(v => Math.ScaleB(v, shift))], 3.0);
        Assert.Equal(plain.Select(v => Math.ScaleB(v, shift)).ToArray(), scaled);
    }

    [Theory]
    [InlineData(-1.0)]
    [InlineData(double.NaN)]
    [InlineData(double.PositiveInfinity)]
    public void RejectsBadSmoothing(double smoothing) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.HodrickPrescott([1.0, 2.0, 3.0], smoothing));

    [Fact]
    public void RejectsBadSamples()
    {
        Assert.Throws<ArgumentException>(() => Dsp.HodrickPrescott([], 1.0));
        Assert.Throws<ArgumentException>(() => Dsp.HodrickPrescott([1.0, double.NaN, 3.0], 1.0));
    }
}
