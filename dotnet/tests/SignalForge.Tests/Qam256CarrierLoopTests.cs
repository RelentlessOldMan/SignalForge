using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>256-QAM carrier loop (conventions: Synchronization, Tracking loops; ADR 0787).</summary>
public sealed class Qam256CarrierLoopTests
{
    private static readonly double R170 = Math.Sqrt(170.0);

    private static (byte[] Bits, Complex[] Z, double[] Theta) Rotated(int nsym, double theta0, double omega)
    {
        byte[] bits = Waveforms.Prbs(15, 8 * nsym);
        Complex[] a = Modulation.Qam256Map(bits);
        double[] theta = [.. Enumerable.Range(0, nsym).Select(k => theta0 + omega * k)];
        return (bits, [.. a.Select((s, k) => s * Complex.FromPolarCoordinates(1, theta[k]))], theta);
    }

    [Fact]
    public void OneSymbolByHand()
    {
        // (15+15j)/√170 turned 0.03 decides itself (0.1 would move it past a neighbour's edge):
        // e = |s|² sin(0.03), then φ = kp·e + ki·e
        Complex z = new Complex(15, 15) / R170 * Complex.FromPolarCoordinates(1, 0.03);
        CarrierRecovery r = Sync.Qam256CarrierTracking([z, z], 0.5, 0.1);
        double e = 450.0 / 170 * Math.Sin(0.03);
        Assert.True(Math.Abs(r.Errors[0] - e) < 1e-15);
        Assert.True(Math.Abs(r.Phases[1] - 0.6 * e) < 1e-15);
    }

    [Fact]
    public void DecisionsAreTheMappedHardDecisions()
    {
        // with the loop held still, e = d.re·im − d.im·re for d = Qam256Map(Qam256DemapHard(z))
        var rng = new Random(4);
        Complex[] z = [.. Enumerable.Range(0, 4000).Select(_ => new Complex(rng.NextDouble() * 2.8 - 1.4, rng.NextDouble() * 2.8 - 1.4))];
        // ties off the axes, where the error reads both decisions
        (double, double)[] ties = [(0, 0), (0, 5), (8, 3), (4, 5), (2, 7), (-3, 6), (-12, 10), (14, -1), (1, -8)];
        for (int k = 0; k < ties.Length; k++)
            z[k] = new Complex(ties[k].Item1 / R170, ties[k].Item2 / R170);
        CarrierRecovery r = Sync.Qam256CarrierTracking(z, 0, 0);
        Complex[] d = Modulation.Qam256Map(Modulation.Qam256DemapHard(z));
        for (int k = 0; k < z.Length; k++)
        {
            Assert.Equal(d[k].Real * z[k].Imaginary - d[k].Imaginary * z[k].Real, r.Errors[k]);
            Assert.Equal(z[k], r.Symbols[k]);
        }
    }

    [Fact]
    public void AnInnerPointDecidesItself()
    {
        // (3+5j)/√170 turned 0.02: e = |s|² sin(0.02) with |s|² = 34/170
        Complex z = new Complex(3, 5) / R170 * Complex.FromPolarCoordinates(1, 0.02);
        Assert.True(Math.Abs(Sync.Qam256CarrierTracking([z], 0, 0).Errors[0] - 34.0 / 170 * Math.Sin(0.02)) < 1e-15);
    }

    [Fact]
    public void IntegratorRemovesTheLag()
    {
        const double omega = 0.002;
        var (kp, ki) = Sync.PiLoopGains(0.01, 1 / Math.Sqrt(2), 1);
        var (_, z, theta) = Rotated(6000, 0.03, omega);
        CarrierRecovery r = Sync.Qam256CarrierTracking(z, kp, ki);
        for (int k = 4000; k < 6000; k++)
        {
            Assert.Equal(0, theta[k] - r.Phases[k], 1e-8);
            if (k > 4000)
                Assert.Equal(omega, r.Phases[k] - r.Phases[k - 1], 1e-8);
        }
    }

    [Fact]
    public void TracksThroughNoiseWithoutErrors()
    {
        // at Es/N0 34 dB 256-QAM has a symbol error rate near 1e-7 with perfect phase
        var (bits, z, _) = Rotated(4000, 0.02, 0.0005);
        Complex[] y = Channel.Awgn(z, 34, 1, 7);
        var (kp, ki) = Sync.PiLoopGains(0.005, 1 / Math.Sqrt(2), 1);
        Complex[] s = Sync.Qam256CarrierTracking(y, kp, ki).Symbols[500..];
        Assert.Equal(0, Metrics.BitErrors(bits.AsSpan(8 * 500), Modulation.Qam256DemapHard(s)).Errors);
    }

    [Fact]
    public void LocksToAMultipleOfPiOver2()
    {
        var (_, z, _) = Rotated(600, Math.PI / 2 + 0.03, 0);
        CarrierRecovery r = Sync.Qam256CarrierTracking(z, 0.1, 0);
        Assert.Equal(0.03, r.Phases[^1], 1e-9);
        // turned a quarter, the symbols are still 256-QAM points
        Complex[] tail = r.Symbols[^100..];
        Complex[] d = Modulation.Qam256Map(Modulation.Qam256DemapHard(tail));
        for (int k = 0; k < tail.Length; k++)
            Assert.True((d[k] - tail[k]).Magnitude < 1e-9);
    }

    [Fact]
    public void TheSlopeIsTheAmplitude()
    {
        // e = A·|s|²·sin θ while every point decides itself, so the mean over the constellation is
        // A·sin θ: A = 1.02 and θ = 0.01 move no point past an edge
        byte[] bits = [.. Enumerable.Range(0, 256).SelectMany(m => Enumerable.Range(0, 8).Select(j => (byte)((m >> (7 - j)) & 1)))];
        Complex[] s = [.. Modulation.Qam256Map(bits).Select(p => 1.02 * p * Complex.FromPolarCoordinates(1, 0.01))];
        Assert.True(Math.Abs(Sync.Qam256CarrierTracking(s, 0, 0).Errors.Average() - 1.02 * Math.Sin(0.01)) < 1e-14);
    }

    [Fact]
    public void BadArgumentsThrow()
    {
        Complex[] ok = [1, Complex.ImaginaryOne];
        Assert.ThrowsAny<ArgumentException>(() => Sync.Qam256CarrierTracking(ok, -0.1, 0.01));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Qam256CarrierTracking(ok, 0.1, double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Qam256CarrierTracking(ok, 0.1, 0.01, double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Qam256CarrierTracking([1, new Complex(double.NaN, 0)], 0.1, 0.01));
    }
}
