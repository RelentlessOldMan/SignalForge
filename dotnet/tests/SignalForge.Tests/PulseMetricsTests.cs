using Xunit;

namespace SignalForge.Tests;

/// <summary>Pulse metrics (ADR 0716).</summary>
public class PulseMetricsTests
{
    private static readonly double[] Trapezoid = [0.0, 0.0, 1.0, 2.0, 2.0, 1.0, 0.0, 0.0];

    [Fact]
    public void TrapezoidByHand()
    {
        // s = (0, 0, 1/2, 1, 1, 1/2, 0, 0): leading 10 %, 50 %, 90 % at 1.2, 2, 2.8; after the top at 3, below
        // 90 %, 50 %, 10 % at 4.2, 5, 5.8
        PulseMetrics r = Measurements.PulseMetrics(Trapezoid, 1);
        Assert.Equal(1.6, r.RiseTime, 1e-15);
        Assert.Equal(1.6, r.FallTime, 1e-15);
        Assert.Equal((3.0, 2.0, 5.0), (r.Width, r.LeadingEdge, r.TrailingEdge));
    }

    [Fact]
    public void GaussianPulse()
    {
        // exp(−t²/2σ²): width 2σ√(2 ln 2); 10–90 % in σ(√(2 ln 10) − √(2 ln(10/9)))
        double fs = 10_000, sigma = 0.05;
        double[] x = [.. Enumerable.Range(0, 10_000).Select(n => Math.Exp(-Math.Pow(n / fs - 0.5, 2) / (2 * sigma * sigma)))];
        PulseMetrics r = Measurements.PulseMetrics(x, fs, baseLevel: 0.0, topLevel: 1.0);
        double edge = sigma * (Math.Sqrt(2 * Math.Log(10)) - Math.Sqrt(2 * Math.Log(10.0 / 9)));
        Assert.Equal(2 * sigma * Math.Sqrt(2 * Math.Log(2)), r.Width, 1e-6 * sigma);
        Assert.Equal(edge, r.RiseTime, 1e-5 * edge);
        Assert.Equal(edge, r.FallTime, 1e-5 * edge);
    }

    [Fact]
    public void NegativePulseMirrors()
    {
        PulseMetrics up = Measurements.PulseMetrics(Trapezoid, 4);
        PulseMetrics down = Measurements.PulseMetrics([.. Trapezoid.Select(v => 5.0 - 3.0 * v)], 4);
        Assert.Equal((up.Width, up.LeadingEdge, up.TrailingEdge), (down.Width, down.LeadingEdge, down.TrailingEdge));
        Assert.Equal(up.RiseTime, down.RiseTime, 1e-15);
        Assert.Equal(up.FallTime, down.FallTime, 1e-15);
    }

    [Theory]
    [InlineData(-1000)]
    [InlineData(1000)]
    public void ScalingByAPowerOfTwoIsExact(int p) =>
        Assert.Equal(Measurements.PulseMetrics(Trapezoid, 1),
            Measurements.PulseMetrics([.. Trapezoid.Select(v => Math.ScaleB(v, p))], 1));

    [Fact]
    public void DefaultTopIsTheFarthestSample()
    {
        // −3 is farther from 0 than 2: a negative pulse, s = (0, 1, 0, −2/3, 0)
        PulseMetrics r = Measurements.PulseMetrics([0.0, -3.0, 0.0, 2.0, 0.0], 1);
        Assert.Equal((0.5, 1.0), (r.LeadingEdge, r.Width));
        // a tie goes to the maximum: a positive pulse at 1
        PulseMetrics t = Measurements.PulseMetrics([0.0, 2.0, 0.0, -2.0, 0.0], 1);
        Assert.Equal((0.5, 1.5), (t.LeadingEdge, t.TrailingEdge));
    }

    [Fact]
    public void RuntIsNotMeasured()
    {
        PulseMetrics r = Measurements.PulseMetrics([0.0, 0.6, 0.6, 0.0], 1, topLevel: 1.0);
        Assert.Equal(5.0 / 6, r.LeadingEdge, 1e-15);
        Assert.All([r.RiseTime, r.FallTime, r.Width, r.TrailingEdge], v => Assert.True(double.IsNaN(v)));
    }

    [Fact]
    public void PulseThatNeverEnds()
    {
        PulseMetrics r = Measurements.PulseMetrics([0.0, 1.0, 1.0, 0.7], 1);
        Assert.Equal(0.8, r.RiseTime, 1e-15);
        Assert.All([r.FallTime, r.Width, r.TrailingEdge], v => Assert.True(double.IsNaN(v)));
    }

    [Fact]
    public void StartingAtTheTop()
    {
        PulseMetrics r = Measurements.PulseMetrics([1.0, 1.0, 0.0, 0.0], 1, baseLevel: 0.0);
        Assert.Equal((0.0, 0.0, 1.5), (r.RiseTime, r.LeadingEdge, r.TrailingEdge));
    }

    [Fact]
    public void DifferencesThatOverflowAreHalved()
    {
        double big = Math.ScaleB(1.5, 1023);
        PulseMetrics r = Measurements.PulseMetrics([-big, -big, big, big, -big], 1);
        Assert.Equal((1.5, 3.5, 2.0), (r.LeadingEdge, r.TrailingEdge, r.Width));
    }

    [Fact]
    public void ASegmentWhoseSpanOverflowsIsInterpolated()
    {
        // fractions from 2^1023 to -2^1023 differ by 2^1024: every level is crossed half way along
        double h = Math.ScaleB(1.0, 1023);
        PulseMetrics r = Measurements.PulseMetrics([0.0, 1.0, h, -h], 1, topLevel: 1.0);
        Assert.Equal((2.5, 0.0, 2.0), (r.TrailingEdge, r.FallTime, r.Width));
        r = Measurements.PulseMetrics([0.0, -h, h, 0.0], 1, topLevel: 1.0);
        Assert.Equal((1.5, 0.0, 3.0), (r.LeadingEdge, r.RiseTime, r.TrailingEdge));
    }

    [Fact]
    public void ExcursionBeyondTheDoubleRangeThrows() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics([1e-320, 1e300, 2e-320], 1, topLevel: 2e-320));

    [Fact]
    public void RejectsBadArguments()
    {
        double[] x = [0.0, 1.0, 0.0];
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics([1.0], 1));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics([0.0, double.NaN, 0.0], 1));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics(x, 0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics(x, double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics([1.0, 1.0, 1.0], 1));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics(x, 1, topLevel: 0.0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics(x, 1, baseLevel: double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics(x, 1, topLevel: double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics(x, 1, low: 0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics(x, 1, low: 0.5));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics(x, 1, mid: 0.9));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics(x, 1, high: 1.5));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.PulseMetrics(x, 1, high: double.NaN));
    }
}
