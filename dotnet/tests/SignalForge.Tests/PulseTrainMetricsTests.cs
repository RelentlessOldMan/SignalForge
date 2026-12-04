using Xunit;

namespace SignalForge.Tests;

/// <summary>Pulse train metrics: edges, period, width, duty cycle and transition times (ADRs 0718, 0722).</summary>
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

    private static void Close(double[] expected, double[] actual, double rel)
    {
        Assert.Equal(expected.Length, actual.Length);
        for (int i = 0; i < expected.Length; i++)
        {
            if (double.IsNaN(expected[i]))
                Assert.True(double.IsNaN(actual[i]), $"element {i}: {actual[i]} is not NaN");
            else
                Assert.Equal(expected[i], actual[i], rel * Math.Abs(expected[i]));
        }
    }

    [Fact]
    public void RiseAndFallTimesOfTheHandSquareWave()
    {
        // each edge crosses 1/10 one tenth of a sample after it starts and 9/10 nine tenths
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0, 0, 1, 1, 0, 0, 1, 1, 0, 0], 1.0, 0.0, 1.0);
        Close([0.8, 0.8], r.RiseTimes, 1e-15);
        Close([0.8, 0.8], r.FallTimes, 1e-15);
    }

    [Fact]
    public void RiseAndFallTimesOfUnequalRamps()
    {
        // rises from 0 + 2/5 to 2 + 3/5 and from 6 + 4/5 to 9 + 1/5 samples; falls from 4 + 4/15 to 5 + 21/25 and
        // from 10 + 2/15 to 11 + 3/5
        double[] x = [0.0, 0.25, 0.75, 1.0, 1.0, 0.625, 0.0, 0.125, 0.5, 0.875, 1.0, 0.25, 0.0];
        PulseTrainMetrics r = Measurements.PulseTrainMetrics(x, 3.0, 0.0, 1.0);
        Close([2.2 / 3, 2.4 / 3], r.RiseTimes, 1e-14);
        Close([118.0 / 75 / 3, 22.0 / 15 / 3], r.FallTimes, 1e-14);
    }

    [Fact]
    public void TransitionStartsAtTheLastCrossingOfTheNearLevel()
    {
        // the dip to 0.05 goes back below 1/10, so the rise starts at its crossing, 2 + 1/5, and ends at 3 + 6/7; the
        // fall's rebound to 0.6 stays below 9/10, so it starts at 5 + 1/6 and ends at 7 + 5/6
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0.0, 0.3, 0.05, 0.3, 1.0, 1.0, 0.4, 0.6, 0.0], 1.0,
            0.0, 1.0);
        Close([58.0 / 35], r.RiseTimes, 1e-14);
        Close([8.0 / 3], r.FallTimes, 1e-14);
    }

    [Fact]
    public void AnEdgeAlreadyUnderWayAtTheStartHasNoTransitionTime()
    {
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0.6, 0.0, 1.0, 0.0], 1.0, 0.0, 1.0);
        Close([0.8], r.RiseTimes, 1e-15);
        Close([double.NaN, 0.8], r.FallTimes, 1e-15);
        r = Measurements.PulseTrainMetrics([0.3, 1.0, 0.0], 1.0, 0.0, 1.0);
        Close([double.NaN], r.RiseTimes, 1e-15);
        Close([0.8], r.FallTimes, 1e-15);
    }

    [Fact]
    public void SamplesOnTheTransitionLevels()
    {
        // on 1/10 is not below it: the rise left the low region at or before the first sample
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0.1, 1.0, 0.0], 1.0, 0.0, 1.0);
        Close([double.NaN], r.RiseTimes, 1e-15);
        Close([0.8], r.FallTimes, 1e-15);
        // on 9/10 has reached it: the fall leaves it during the next sample, 8/9 of a sample
        r = Measurements.PulseTrainMetrics([0.9, 0.0], 1.0, 0.0, 1.0);
        Assert.Empty(r.RiseTimes);
        Close([8.0 / 9], r.FallTimes, 1e-15);
        // a sample on 1/10 partway up: the rise starts there, at 1, and reaches 9/10 at 1 + 8/9
        r = Measurements.PulseTrainMetrics([0.0, 0.1, 1.0, 0.0], 1.0, 0.0, 1.0);
        Close([8.0 / 9], r.RiseTimes, 1e-15);
        Close([0.8], r.FallTimes, 1e-15);
    }

    [Fact]
    public void TransitionTimesOfAFallingPulse()
    {
        // pulses from 3 down to −1 at 4 Hz, each edge one sample long
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([3.0, 3.0, -1.0, -1.0, 3.0, 3.0], 4.0, 3.0, -1.0);
        Close([0.2], r.RiseTimes, 1e-15);
        Close([0.2], r.FallTimes, 1e-15);
    }

    [Fact]
    public void FlatRecordWithLevelsGiven()
    {
        PulseTrainMetrics r = Measurements.PulseTrainMetrics([0.0, 0.0, 0.0], 1.0, 0.0, 1.0);
        Assert.Empty(r.RisingEdges);
        Assert.Empty(r.RiseTimes);
        Assert.Empty(r.FallTimes);
    }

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
