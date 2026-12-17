using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>4-PAM and 8-PAM carrier loops against the loop model (conventions: Synchronization,
/// Tracking loops; ADR 0940).</summary>
public class PamCarrierLoopTests
{
    private static (byte[] Bits, Complex[] Z, double[] Theta) Rotated(bool pam8, int nsym, double theta0, double omega)
    {
        byte[] bits = Waveforms.Prbs(15, (pam8 ? 3 : 2) * nsym);
        Complex[] a = pam8 ? Modulation.Pam8Map(bits) : Modulation.Pam4Map(bits);
        double[] theta = [.. Enumerable.Range(0, nsym).Select(k => theta0 + omega * k)];
        return (bits, [.. a.Select((s, k) => s * Complex.FromPolarCoordinates(1, theta[k]))], theta);
    }

    private static CarrierRecovery Run(bool pam8, Complex[] z, double kp, double ki, double phase = 0) =>
        pam8 ? Sync.Pam8CarrierTracking(z, kp, ki, phase) : Sync.Pam4CarrierTracking(z, kp, ki, phase);

    // Each symbol decides its own level, so e = |s|²·sin(θ − φ) exactly.
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void DetectorIsEnergyTimesSine(bool pam8)
    {
        var (_, z, theta) = Rotated(pam8, 300, 0.12, 0);
        CarrierRecovery r = Run(pam8, z, 0.05, 0);
        for (int k = 0; k < z.Length; k++)
            Assert.Equal(z[k].Magnitude * z[k].Magnitude * Math.Sin(theta[k] - r.Phases[k]), r.Errors[k], 1e-14);
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void IntegratorRemovesTheLag(bool pam8)
    {
        const double omega = 0.004;
        var (kp, ki) = Sync.PiLoopGains(0.02, 1 / Math.Sqrt(2), 1);
        var (_, z, theta) = Rotated(pam8, 4000, 0.1, omega);
        CarrierRecovery r = Run(pam8, z, kp, ki);
        for (int k = 3000; k < 4000; k++)
        {
            Assert.Equal(0, theta[k] - r.Phases[k], 1e-8);
            if (k > 3000)
                Assert.Equal(omega, r.Phases[k] - r.Phases[k - 1], 1e-8);
        }
    }

    // At Es/N0 28 dB the 8-PAM half spacing 1/√21 is 7.7 noise deviations per part.
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void TracksThroughNoiseWithoutErrors(bool pam8)
    {
        int k = pam8 ? 3 : 2;
        var (bits, z, _) = Rotated(pam8, 3000, 0.1, 0.002);
        Complex[] y = Channel.Awgn(z, 28, 1, 7);
        var (kp, ki) = Sync.PiLoopGains(0.02, 1 / Math.Sqrt(2), 1);
        Complex[] s = Run(pam8, y, kp, ki).Symbols[300..];
        byte[] got = pam8 ? Modulation.Pam8DemapHard(s) : Modulation.Pam4DemapHard(s);
        Assert.Equal(0, Metrics.BitErrors(bits.AsSpan(k * 300), got).Errors);
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void LocksAMultipleOfPiAway(bool pam8)
    {
        var (_, z, _) = Rotated(pam8, 600, Math.PI - 0.08, 0);
        Assert.Equal(-0.08, Run(pam8, z, 0.1, 0).Phases[^1], 1e-9);
    }

    // 0 decides the inner positive level; 2/√5, T4 and T6 decide the level outside them, and T2 the level
    // inside it (4 + (−1)(3), as Pam8DemapHard); 0.44, just past T2 = 0.4364, decides 3.
    [Fact]
    public void LevelsFollowTheHardDemapper()
    {
        double r5 = Math.Sqrt(5), r21 = Math.Sqrt(21);
        Assert.Equal([1 / r5, 3 / r5], Sync.Pam4CarrierTracking([Complex.ImaginaryOne, new Complex(2 / r5, 1)], 0, 0).Errors);
        Complex[] z = [Complex.ImaginaryOne, new(2 / r21, 1), new(4 / r21, 1), new(6 / r21, 1), new(-6 / r21, 1), new(0.44, 1)];
        double[] want = [1 / r21, 1 / r21, 5 / r21, 7 / r21, -7 / r21, 3 / r21];
        double[] got = Sync.Pam8CarrierTracking(z, 0, 0).Errors;
        for (int i = 0; i < want.Length; i++)
            Assert.Equal(want[i], got[i], 1e-15);
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void Empty(bool pam8)
    {
        CarrierRecovery r = Run(pam8, [], 0.1, 0.01);
        Assert.Empty(r.Symbols);
        Assert.Empty(r.Phases);
        Assert.Empty(r.Errors);
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void BadArgumentsThrow(bool pam8)
    {
        Complex[] ok = [0.5, -0.5];
        Assert.ThrowsAny<ArgumentException>(() => Run(pam8, ok, -0.1, 0.01));
        Assert.ThrowsAny<ArgumentException>(() => Run(pam8, ok, 0.1, double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Run(pam8, ok, 0.1, 0.01, double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Run(pam8, [1, new Complex(double.NaN, 0)], 0.1, 0.01));
    }
}
