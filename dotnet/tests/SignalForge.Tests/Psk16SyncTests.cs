using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Psk16PhaseOffset, Psk16BlockPhases and Psk16CarrierTracking (conventions: Synchronization;
/// ADR 0784).</summary>
public class Psk16SyncTests
{
    private static Complex[] Symbols(int n, int seed = 3)
    {
        var rng = new Random(seed);
        byte[] bits = [.. Enumerable.Range(0, 4 * n).Select(_ => (byte)rng.Next(2))];
        return Modulation.Psk16Map(bits);
    }

    private static Complex[] Rotate(Complex[] z, Func<int, double> phase) =>
        [.. z.Select((v, k) => v * Complex.FromPolarCoordinates(1, phase(k)))];

    [Theory]
    [InlineData(-0.19)]
    [InlineData(-0.1)]
    [InlineData(0.0)]
    [InlineData(0.05)]
    [InlineData(0.19)]
    public void PhaseInsideRangeIsExact(double phi) =>
        Assert.Equal(phi, Sync.Psk16PhaseOffset(Rotate(Symbols(60), _ => phi)), 1e-12);

    [Fact]
    public void PhaseIsModuloPiOver8()
    {
        Complex[] z = Symbols(60);
        for (int m = -8; m <= 8; m++)
            Assert.Equal(0.1, Sync.Psk16PhaseOffset(Rotate(z, _ => 0.1 + m * Math.PI / 8)), 1e-12);
    }

    [Fact]
    public void PhaseRangeEdges()
    {
        Complex[] z = Symbols(60);
        // π/16 is in the range and −π/16 is not; a hair beyond either wraps
        Assert.Equal(-Math.PI / 16 + 1e-6, Sync.Psk16PhaseOffset(Rotate(z, _ => Math.PI / 16 + 1e-6)), 1e-12);
        Assert.Equal(Math.PI / 16 - 1e-6, Sync.Psk16PhaseOffset(Rotate(z, _ => -Math.PI / 16 - 1e-6)), 1e-12);
    }

    [Fact]
    public void ScaleDoesNotMatter()
    {
        Complex[] z = Rotate(Symbols(20), _ => 0.15);
        foreach (double s in new[] { 1e-200, 1e-3, 1e150 })
            Assert.Equal(0.15, Sync.Psk16PhaseOffset([.. z.Select(v => v * s)]), 1e-12);
    }

    [Fact]
    public void Psk8PointsArePsk16Points() =>
        Assert.Equal(0.07, Sync.Psk16PhaseOffset(Rotate(Modulation.Psk8Map(Waveforms.Prbs(9, 3 * 40)), _ => 0.07)), 1e-12);

    [Fact]
    public void BlockPhasesFollowARampPastPiOver16()
    {
        const int n = 400, b = 20;
        const double w = 0.002; // 0.04 rad per block, under π/16
        double[] ph = Sync.Psk16BlockPhases(Rotate(Symbols(n), k => 0.1 + w * k), b);
        for (int i = 0; i < ph.Length; i++)
            Assert.Equal(0.1 + w * (i * b + Math.Min(i * b + b, n) - 1) / 2.0, ph[i], 1e-9);
        Assert.True(ph[^1] > 0.8);
    }

    [Fact]
    public void ShortLastBlock() => Assert.Equal(3, Sync.Psk16BlockPhases(Symbols(45), 20).Length);

    [Fact]
    public void RejectsBadPhaseArguments()
    {
        Assert.ThrowsAny<ArgumentException>(() => Sync.Psk16BlockPhases(Symbols(10), 0));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Psk16BlockPhases(Symbols(10), -1));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Psk16PhaseOffset([]));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Psk16PhaseOffset([Complex.One, new Complex(double.NaN, 0)]));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Psk16BlockPhases([], 2));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Psk16BlockPhases([Complex.One, new Complex(0, double.NaN)], 2));
    }

    private static (byte[] Bits, Complex[] Z, double[] Theta) Rotated(int nsym, double theta0, double omega)
    {
        byte[] bits = Waveforms.Prbs(15, 4 * nsym);
        double[] theta = [.. Enumerable.Range(0, nsym).Select(k => theta0 + omega * k)];
        return (bits, Rotate(Modulation.Psk16Map(bits), k => theta[k]), theta);
    }

    [Fact]
    public void DetectorIsZeroOnTheConstellation()
    {
        var (_, z, _) = Rotated(64, 0, 0);
        CarrierRecovery r = Sync.Psk16CarrierTracking(z, 0.1, 0.01);
        Assert.All(r.Errors, e => Assert.Equal(0, e, 1e-15));
        Assert.All(r.Phases, p => Assert.Equal(0, p, 1e-14));
    }

    [Theory]
    [InlineData(-0.19)]
    [InlineData(-0.05)]
    [InlineData(0.1)]
    [InlineData(0.19)]
    public void DetectorIsTheSineOfThePhaseError(double theta)
    {
        var (_, z, _) = Rotated(32, theta, 0);
        CarrierRecovery r = Sync.Psk16CarrierTracking([.. z.Select(v => 2.5 * v)], 0, 0);
        Assert.All(r.Errors, e => Assert.Equal(2.5 * Math.Sin(theta), e, 1e-14));
    }

    [Fact]
    public void ProportionalLagIsExact()
    {
        const double omega = 0.005, kp = 0.1;
        var (_, z, theta) = Rotated(1000, 0.05, omega);
        CarrierRecovery r = Sync.Psk16CarrierTracking(z, kp, 0);
        // e = sin(θ − φ) for unit symbols, so the step kp·e = ω at the lag
        for (int k = 500; k < 1000; k++)
            Assert.Equal(Math.Asin(omega / kp), theta[k] - r.Phases[k], 1e-9);
    }

    [Fact]
    public void IntegratorRemovesTheLag()
    {
        const double omega = 0.002;
        var (kp, ki) = Sync.PiLoopGains(0.02, 1 / Math.Sqrt(2), 1);
        var (_, z, theta) = Rotated(4000, 0.05, omega);
        CarrierRecovery r = Sync.Psk16CarrierTracking(z, kp, ki);
        for (int k = 3000; k < 4000; k++)
            Assert.Equal(0, theta[k] - r.Phases[k], 1e-8);
        for (int k = 3000; k < 3999; k++)
            Assert.Equal(1, (r.Phases[k + 1] - r.Phases[k]) / omega, 1e-6);
    }

    [Fact]
    public void TracksThroughNoiseWithoutErrors()
    {
        // at Es/N0 30 dB the symbol error rate is below 1e-17 with perfect phase
        var (bits, z, _) = Rotated(3000, 0.08, 0.002);
        Complex[] y = Channel.Awgn(z, 30, 1, 7);
        var (kp, ki) = Sync.PiLoopGains(0.02, 1 / Math.Sqrt(2), 1);
        CarrierRecovery r = Sync.Psk16CarrierTracking(y, kp, ki);
        byte[] got = Modulation.Psk16DemapHard(r.Symbols.AsSpan(300));
        Assert.Equal(0, Metrics.BitErrors(bits.AsSpan(4 * 300), got).Errors);
    }

    [Fact]
    public void LocksToAMultipleOfPiOver8()
    {
        var (_, z, _) = Rotated(400, Math.PI / 8 + 0.05, 0);
        Assert.Equal(0.05, Sync.Psk16CarrierTracking(z, 0.1, 0).Phases[^1], 1e-9);
    }

    [Fact]
    public void RejectsBadLoopArguments()
    {
        Complex[] z = [Complex.One, Complex.ImaginaryOne];
        Assert.ThrowsAny<ArgumentException>(() => Sync.Psk16CarrierTracking(z, -0.1, 0.01));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Psk16CarrierTracking(z, 0.1, double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Psk16CarrierTracking(z, 0.1, 0.01, double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Sync.Psk16CarrierTracking([Complex.One, new Complex(double.NaN, 0)], 0.1, 0.01));
    }
}
