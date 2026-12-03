using Xunit;

namespace SignalForge.Tests;

/// <summary>Step response (ADR 0714).</summary>
public class StepResponseTests
{
    private static readonly double[] Ringing = [0.0, 0.3, 0.9, 1.2, 0.95, 1.05, 1.0];

    [Fact]
    public void FirstOrderLag()
    {
        // 1 − exp(−t/τ) sampled finely: rise τ ln 9, settling τ ln 50, no overshoot
        double fs = 100_000, tau = 0.01;
        double[] x = [.. Enumerable.Range(0, 20_000).Select(n => 1.0 - Math.Exp(-n / fs / tau))];
        StepResponse r = Measurements.StepResponse(x, fs, final: 1.0);
        Assert.Equal(tau * Math.Log(9), r.RiseTime, 1e-6 * tau);
        Assert.Equal(tau * Math.Log(50), r.SettlingTime, 1e-6 * tau);
        Assert.Equal(0.0, r.Overshoot);
        Assert.Equal(0.0, r.Undershoot);
    }

    [Fact]
    public void MirrorAndOffsetGiveTheSameMetrics()
    {
        StepResponse up = Measurements.StepResponse(Ringing, 10);
        StepResponse down = Measurements.StepResponse([.. Ringing.Select(v => 5.0 - 2.0 * v)], 10);
        Assert.Equal(up.RiseTime, down.RiseTime, 1e-14);
        Assert.Equal(up.SettlingTime, down.SettlingTime, 1e-14);
        Assert.Equal(up.Overshoot, down.Overshoot, 1e-14);
        Assert.Equal(5.0 - 2.0 * 1.2, down.Peak);
        Assert.Equal(0.3, down.PeakTime);
    }

    [Theory]
    [InlineData(-1000)]
    [InlineData(1000)]
    public void ScalingByAPowerOfTwoIsExact(int p)
    {
        StepResponse a = Measurements.StepResponse(Ringing, 10);
        StepResponse b = Measurements.StepResponse([.. Ringing.Select(v => Math.ScaleB(v, p))], 10);
        Assert.Equal((a.RiseTime, a.SettlingTime, a.Overshoot), (b.RiseTime, b.SettlingTime, b.Overshoot));
        Assert.Equal(Math.ScaleB(a.Peak, p), b.Peak);
    }

    [Fact]
    public void UnreachedLevelsAreNaN()
    {
        StepResponse r = Measurements.StepResponse([0.0, 0.2, 0.4], 1, final: 1.0);
        Assert.True(double.IsNaN(r.RiseTime));
        Assert.True(double.IsNaN(r.SettlingTime));
    }

    [Fact]
    public void ExcursionBeyondTheDoubleRangeThrows()
    {
        // 1e300 is 1e620 steps from 1e−320: the fraction is not a double
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse([1e-320, 1e300, 2e-320], 1));
    }

    [Fact]
    public void ASegmentWhoseSpanOverflowsIsInterpolated()
    {
        // fractions -1.5 2^1023 then 2^1023: the band edge 1 - 2^1023 is a fifth of the way along
        double h = Math.ScaleB(1.0, 1023);
        Assert.Equal(1.2, Measurements.StepResponse([0.0, -1.5 * h, h, 1.0], 1, settlingBand: h).SettlingTime, 1e-15);
        Assert.Equal(0.0, Measurements.StepResponse([0.0, -1.5 * h, h, 1.0], 1).RiseTime);
    }

    [Fact]
    public void DifferencesThatOverflowAreHalved()
    {
        double big = Math.ScaleB(1.5, 1023);
        StepResponse r = Measurements.StepResponse([-big, -big, 0.0, big, 1.25 * big, big], 1);
        Assert.Equal((0.125, 1.25 * big, 4.0), (r.Overshoot, r.Peak, r.PeakTime));
        Assert.Equal(1.6, r.RiseTime, 1e-15);
    }

    [Fact]
    public void RejectsBadArguments()
    {
        double[] x = [0.0, 1.0];
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse([1.0], 1));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse([0.0, double.PositiveInfinity], 1));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse([1.0, 1.0], 1));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse(x, 0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse(x, double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse(x, 1, final: 0.0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse(x, 1, initial: double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse(x, 1, final: double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse(x, 1, settlingBand: 0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse(x, 1, settlingBand: double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse(x, 1, riseLow: 0));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse(x, 1, riseLow: 0.5, riseHigh: 0.5));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse(x, 1, riseHigh: 1.01));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.StepResponse(x, 1, riseHigh: double.NaN));
    }
}
