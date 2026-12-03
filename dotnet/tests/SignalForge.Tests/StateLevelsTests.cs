using Xunit;

namespace SignalForge.Tests;

/// <summary>State levels by the histogram mode (ADR 0717).</summary>
public class StateLevelsTests
{
    [Fact]
    public void HandExample()
    {
        // bins 0.1 wide: 0, 0.02 and 0.03 in bin 0, 0.97, 0.98, 0.99 and 1 in bin 9
        Assert.Equal(new StateLevels(0.05, 0.95),
            Measurements.StateLevels([0.0, 0.02, 0.03, 0.45, 1.0, 0.97, 0.98, 0.99], bins: 10));
    }

    [Fact]
    public void NoisySquareWave()
    {
        var rng = new Random(1);
        double[] x = [.. Enumerable.Range(0, 10000).Select(n => (n / 2000 % 2) + 0.02 * Gaussian(rng))];
        StateLevels r = Measurements.StateLevels(x);
        double width = (x.Max() - x.Min()) / 100;
        Assert.True(Math.Abs(r.Low) < 2 * width);
        Assert.True(Math.Abs(r.High - 1.0) < 2 * width);
    }

    [Fact]
    public void TiesGoOutward()
    {
        // bins 1/4 wide: 0, 0 in bin 0 and 0.3, 0.3 in bin 1 tie low; 0.6, 0.6 and 1, 1 tie high
        StateLevels r = Measurements.StateLevels([0.0, 0.0, 0.3, 0.3, 0.6, 0.6, 1.0, 1.0], bins: 4);
        Assert.Equal((0.125, 0.875), (r.Low, r.High));
    }

    [Fact]
    public void OddBinsLeaveOutTheMiddle()
    {
        // the three samples at 1.5 are in the middle bin, which is in neither half
        StateLevels r = Measurements.StateLevels([0.0, 1.5, 1.5, 1.5, 3.0], bins: 3);
        Assert.Equal(0.5, r.Low, 1e-15);
        Assert.Equal(2.5, r.High, 1e-15);
    }

    [Fact]
    public void MirrorSwapsTheLevels()
    {
        // away from the bin edges, which are closed below and open above
        double[] x = [0.0, 0.13, 0.15, 0.55, 0.83, 0.85, 0.94, 1.0];
        StateLevels r = Measurements.StateLevels(x, bins: 10);
        StateLevels m = Measurements.StateLevels([.. x.Select(v => -v)], bins: 10);
        Assert.Equal(-r.High, m.Low, 1e-15);
        Assert.Equal(-r.Low, m.High, 1e-15);
    }

    [Fact]
    public void ASpanThatOverflowsIsHalved()
    {
        double big = Math.ScaleB(1.5, 1023);
        StateLevels r = Measurements.StateLevels([-big, -big, 0.25 * big, big], bins: 4);
        Assert.Equal((-0.75 * big, 0.75 * big), (r.Low, r.High));
    }

    [Fact]
    public void MeanHandExample()
    {
        // lower half: 3 samples in bin 0 and 1 in bin 4, mean of 2k + 1 is 12/4, so c = 3/20; upper:
        // 4 samples in bin 9, c = 19/20
        Assert.Equal(new StateLevels(0.15, 0.95), Measurements.StateLevels([0.0, 0.02, 0.03, 0.45, 1.0, 0.97, 0.98, 0.99],
            bins: 10, method: StateLevelMethod.Mean));
    }

    [Fact]
    public void MeanLeavesOutTheMiddleBin()
    {
        // bins 0.2 wide: 0 and 0.1 in bin 0, 0.3 in 1, 0.5 in the middle bin 2, 0.7 in 3, 0.95 and 1
        // in 4: c = (2 + 3)/30 and (7 + 18)/30
        StateLevels r = Measurements.StateLevels([0.0, 0.1, 0.3, 0.5, 0.7, 0.95, 1.0], 5, StateLevelMethod.Mean);
        Assert.Equal(1.0 / 6, r.Low, 1e-15);
        Assert.Equal(5.0 / 6, r.High, 1e-15);
    }

    [Fact]
    public void MeanOfOneBinIsTheMode()
    {
        double[] x = [0.0, 0.02, 0.03, 0.97, 1.0];
        Assert.Equal(Measurements.StateLevels(x, 10), Measurements.StateLevels(x, 10, StateLevelMethod.Mean));
    }

    [Fact]
    public void MeanSpanThatOverflows()
    {
        double big = 1.5 * Math.Pow(2, 1023);
        // bins of width big/2: -big in bin 0 twice and -big/4 in 1, c = 5/24, so -7/12 big; big in
        // bin 3
        StateLevels r = Measurements.StateLevels([-big, -big, -0.25 * big, big], 4, StateLevelMethod.Mean);
        Assert.Equal(-7.0 / 12, r.Low / big, 1e-15);
        Assert.Equal(0.75 * big, r.High);
    }

    [Fact]
    public void TwoSamples() => Assert.Equal(new StateLevels(0.0, 2.0), Measurements.StateLevels([3.0, -1.0], bins: 2));

    [Fact]
    public void RejectsBadArguments()
    {
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StateLevels([1.0, 1.0, 1.0]));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StateLevels([1.0]));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StateLevels([]));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StateLevels([0.0, double.NaN, 1.0]));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StateLevels([0.0, double.PositiveInfinity]));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StateLevels([0.0, 1.0], bins: 1));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StateLevels([0.0, 1.0], bins: -4));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StateLevels([0.0, 1.0], method: (StateLevelMethod)2));
    }

    private static double Gaussian(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());
}
