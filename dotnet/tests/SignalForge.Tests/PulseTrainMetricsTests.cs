using Xunit;

namespace SignalForge.Tests;

/// <summary>Pulse train metrics: edges, period, width and duty cycle (ADR 0718).</summary>
public class PulseTrainMetricsTests
{
    [Fact]
    public void HandExample()
    {
        // mid-level crossings at 1.5 and 5.5 up, 3.5 and 7.5 down
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0, 0, 1, 1, 0, 0, 1, 1, 0, 0], 1.0, 0.0, 1.0);
        Assert.Equal([1.5, 5.5], r.RisingEdges);
        Assert.Equal([3.5, 7.5], r.FallingEdges);
        Assert.Equal((4.0, 2.0, 0.5), (r.Period, r.Width, r.DutyCycle));
    }

    [Fact]
    public void LevelsDefaultToTheStateLevels()
    {
        // levels 0.005 and 0.995 put the mid level at 0.5, as with 0 and 1
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0, 0, 1, 1, 0, 0, 1, 1, 0, 0], 2.0);
        Assert.Equal([0.75, 2.75], r.RisingEdges, (e, g) => Math.Abs(e - g) <= 1e-15);
        Assert.Equal([1.75, 3.75], r.FallingEdges, (e, g) => Math.Abs(e - g) <= 1e-15);
        Assert.Equal(0.5, r.DutyCycle, 1e-15);
    }

    [Fact]
    public void HysteresisIgnoresChatter()
    {
        // crossings at 5/6 and 2.5 before the top, the later one is the edge; 5 + 5/6 and 7 + 1/6
        // down, the later one before the low level is the edge
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0.0, 0.6, 0.4, 0.6, 1.0, 1.0, 0.4, 0.6, 0.0], 1.0,
            0.0, 1.0);
        Assert.Equal([2.5], r.RisingEdges);
        Assert.Equal(7 + 1.0 / 6, Assert.Single(r.FallingEdges), 1e-15);
        Assert.Equal(7 + 1.0 / 6 - 2.5, r.Width, 1e-15);
        Assert.True(double.IsNaN(r.Period));
        Assert.True(double.IsNaN(r.DutyCycle));
    }

    [Fact]
    public void StartingHighSkipsTheFirstFall()
    {
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([1, 1, 0, 0, 1, 1, 0, 0, 1], 1.0, 0.0, 1.0);
        Assert.Equal([1.5, 5.5], r.FallingEdges);
        Assert.Equal([3.5, 7.5], r.RisingEdges);
        Assert.Equal((4.0, 2.0, 0.5), (r.Period, r.Width, r.DutyCycle));
    }

    [Fact]
    public void NegativePulses()
    {
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0, -1, -1, 0, 0, -1, -1, 0], 1.0, 0.0, -1.0);
        Assert.Equal([0.5, 4.5], r.RisingEdges);
        Assert.Equal([2.5, 6.5], r.FallingEdges);
        Assert.Equal(0.5, r.DutyCycle);
    }

    [Fact]
    public void OnTheLowLevelIsNotBelowIt()
    {
        // 0.1 is not below the low level, so the rebound and its fall at 3 + 1/6 are the edge
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0.0, 1.0, 0.1, 0.6, 0.0], 1.0, 0.0, 1.0);
        Assert.Equal(3 + 1.0 / 6, Assert.Single(r.FallingEdges), 1e-15);
    }

    [Fact]
    public void OnTheHighLevelHasReachedIt()
    {
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0.0, 0.9, 0.5, 0.0], 1.0, 0.0, 1.0);
        Assert.Equal(5.0 / 9, Assert.Single(r.RisingEdges), 1e-15);
        Assert.Equal([2.0], r.FallingEdges);
    }

    [Fact]
    public void StartingOnTheMidLevelIsHigh()
    {
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0.5, 1.0, 0.0, 0.0, 1.0, 0.0], 1.0, 0.0, 1.0);
        Assert.Equal([1.5, 4.5], r.FallingEdges);
        Assert.Equal([3.5], r.RisingEdges);
    }

    [Fact]
    public void OneLevelGiven()
    {
        // the other is the state level, 0.005 or 0.995, so the mid level moves off 0.5
        double[] x = [0, 0, 1, 1, 0, 0];
        Assert.Equal(1.4975, Assert.Single(Measurements.PulseTrainMetrics(x, 1.0, baseLevel: 0.0).RisingEdges), 1e-15);
        Assert.Equal(1.5025, Assert.Single(Measurements.PulseTrainMetrics(x, 1.0, topLevel: 1.0).RisingEdges), 1e-15);
    }

    [Fact]
    public void RuntsAreNotPulses()
    {
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0, 0.8, 0, 0.8, 0], 1.0, 0.0, 1.0);
        Assert.Empty(r.RisingEdges);
        Assert.Empty(r.FallingEdges);
        Assert.True(double.IsNaN(r.Period));
        Assert.True(double.IsNaN(r.Width));
    }

    [Fact]
    public void QuarterDutyCycle()
    {
        double[] x = [.. Enumerable.Range(0, 80).Select(n => n % 8 < 6 ? 0.0 : 1.0)];
        PulseTrainMetrics r = Measurements.PulseTrainMetrics(x, 8.0, 0.0, 1.0);
        Assert.Equal(10, r.RisingEdges.Length);
        Assert.Equal(9, r.FallingEdges.Length);
        Assert.Equal((1.0, 0.25, 0.25), (r.Period, r.Width, r.DutyCycle));
    }

    [Fact]
    public void NoisyTrain()
    {
        var rng = new Random(2);
        double[] x = [.. Enumerable.Range(0, 4000).Select(n => (n % 200 is >= 50 and < 100 ? 1.0 : 0.0)
            + 0.03 * Gaussian(rng))];
        PulseTrainMetrics r = Measurements.PulseTrainMetrics(x, 1000.0);
        Assert.Equal(20, r.RisingEdges.Length);
        Assert.Equal(0.2, r.Period, 1e-3);
        Assert.Equal(0.25, r.DutyCycle, 0.01);
    }

    [Fact]
    public void SpanOverflow()
    {
        double big = 1.5 * Math.Pow(2, 1023);
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([-big, big, big, -big, -big, big], 1.0, -big, big);
        Assert.Equal([0.5, 4.5], r.RisingEdges);
        Assert.Equal([2.5], r.FallingEdges);
        Assert.Equal((4.0, 2.0), (r.Period, r.Width));
    }

    [Fact]
    public void FlatRecordWithLevelsGiven() =>
        Assert.Empty(Measurements.PulseTrainMetrics([0.0, 0.0, 0.0], 1.0, 0.0, 1.0).RisingEdges);

    [Fact]
    public void BadArguments()
    {
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseTrainMetrics([0.0], 1.0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseTrainMetrics([0.0, 0.0, 0.0], 1.0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseTrainMetrics([0.0, 0.0, 0.0], 1.0, topLevel: 1.0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseTrainMetrics([0.0, double.NaN, 1.0], 1.0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseTrainMetrics([0.0, double.PositiveInfinity], 1.0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseTrainMetrics([0.0, 1.0], 1.0, 1.0, 1.0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseTrainMetrics([0.0, 1.0], 1.0, double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseTrainMetrics([0.0, 1.0], 1.0, low: 0.0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseTrainMetrics([0.0, 1.0], 1.0, mid: 0.1));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseTrainMetrics([0.0, 1.0], 1.0, high: 1.5));
        foreach (double fs in new[] { 0.0, -1.0, double.PositiveInfinity, double.NaN })
            Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseTrainMetrics([0.0, 1.0], fs));
    }

    private static double Gaussian(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());
}
