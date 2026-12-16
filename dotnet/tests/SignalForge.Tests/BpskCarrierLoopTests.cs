using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Decision-directed BPSK carrier tracking against its definition and the loop model
/// (conventions: Synchronization, Tracking loops; ADR 0923).</summary>
public class BpskCarrierLoopTests
{
    private static (Complex[] Z, double[] Theta) Rotated(int nsym, double theta0, double omega, double amp = 1)
    {
        Complex[] points = Modulation.BpskMap(Waveforms.Prbs(15, nsym));
        double[] theta = [.. Enumerable.Range(0, nsym).Select(k => theta0 + omega * k)];
        return ([.. points.Select((p, k) => amp * p * Complex.FromPolarCoordinates(1, theta[k]))], theta);
    }

    [Theory]
    [InlineData(1.0, 0.1)]
    [InlineData(2.0, 0.05)]
    public void ProportionalLagIsExact(double amp, double kp)
    {
        const double omega = 0.01;
        var (z, theta) = Rotated(1000, 0.4, omega, amp);
        CarrierRecovery r = Sync.BpskCarrierTracking(z, kp, 0);
        double want = Math.Asin(omega / (amp * kp));
        for (int k = 500; k < z.Length; k++)
            Assert.True(Math.Abs(theta[k] - r.Phases[k] - want) < 1e-9, $"k {k}");
    }

    [Fact]
    public void IntegratorRemovesTheLag()
    {
        const double omega = 0.01;
        var (kp, ki) = Sync.PiLoopGains(0.02, 1 / Math.Sqrt(2), 1);
        var (z, theta) = Rotated(3000, 0.4, omega);
        CarrierRecovery r = Sync.BpskCarrierTracking(z, kp, ki);
        for (int k = 2000; k < z.Length - 1; k++)
        {
            Assert.True(Math.Abs(theta[k] - r.Phases[k]) < 1e-9, $"k {k}");
            Assert.True(Math.Abs(r.Phases[k + 1] - r.Phases[k] - omega) < 1e-11);
        }
    }

    [Fact]
    public void DetectorIsAmplitudeTimesSine()
    {
        var (z, theta) = Rotated(200, 0.7, 0, 1.5);
        CarrierRecovery r = Sync.BpskCarrierTracking(z, 0.05, 0);
        for (int k = 0; k < z.Length; k++)
            Assert.True(Math.Abs(r.Errors[k] - 1.5 * Math.Sin(theta[k] - r.Phases[k])) < 1e-14, $"k {k}");
    }

    [Fact]
    public void LocksAMultipleOfPiAway()
    {
        var (z, _) = Rotated(400, Math.PI - 0.3, 0);
        CarrierRecovery r = Sync.BpskCarrierTracking(z, 0.2, 0);
        Assert.True(Math.Abs(r.Phases[^1] + 0.3) < 1e-12);
    }

    [Fact]
    public void SignOfRealPartDecides()
    {
        CarrierRecovery r = Sync.BpskCarrierTracking([new Complex(0, 0.5), new Complex(0, -0.5), new Complex(-1, 0.25)], 0, 0);
        Assert.Equal([0.5, -0.5, -0.25], r.Errors);
    }

    [Fact]
    public void Empty()
    {
        CarrierRecovery r = Sync.BpskCarrierTracking([], 0.1, 0.01);
        Assert.Empty(r.Symbols);
        Assert.Empty(r.Phases);
        Assert.Empty(r.Errors);
    }

    [Fact]
    public void BadArguments()
    {
        Complex[] z = [1, -1];
        Assert.ThrowsAny<ArgumentException>(() => Sync.BpskCarrierTracking(z, -0.1, 0.01));
        Assert.ThrowsAny<ArgumentException>(() => Sync.BpskCarrierTracking(z, 0.1, -0.1));
        Assert.ThrowsAny<ArgumentException>(() => Sync.BpskCarrierTracking(z, double.NaN, 0.01));
        Assert.ThrowsAny<ArgumentException>(() => Sync.BpskCarrierTracking(z, 0.1, double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Sync.BpskCarrierTracking(z, 0.1, 0.01, double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Sync.BpskCarrierTracking([1, double.NaN], 0.1, 0.01));
    }
}
