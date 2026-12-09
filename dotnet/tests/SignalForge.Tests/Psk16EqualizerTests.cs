using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>16-PSK decisions in the LMS, RLS and decision-feedback equalizers, and the π/8 step of
/// the pilots' slip correction (conventions: Synchronization, LMS equalizer, Decision-feedback
/// equalizer; ADR 0785).</summary>
public sealed class Psk16EqualizerTests
{
    private static Complex[] Psk16(int seed, int n)
    {
        var rng = new Random(seed);
        var bits = new byte[4 * n];
        for (int i = 0; i < bits.Length; i++)
            bits[i] = (byte)rng.Next(2);
        return Modulation.Psk16Map(bits);
    }

    // an exact turn from symbol `at` on: a multiple of π/8 that 16-PSK decides with no error
    private static Complex[] Jump(Complex[] a, int at, double turn) =>
        [.. a.Select((z, k) => k >= at ? z * Complex.FromPolarCoordinates(1, turn) : z)];

    private static Complex[] Every(Complex[] a, int first, int step) =>
        [.. Enumerable.Range(0, (a.Length - first + step - 1) / step).Select(j => a[first + j * step])];

    private static Complex[] Echo(Complex[] a, Complex g) =>
        [.. a.Select((z, k) => k > 0 ? z + g * a[k - 1] : z)];

    private static bool Close(Complex[] y, Complex[] a, int from, int to, double tol)
    {
        for (int k = from; k < to; k++)
            if ((y[k] - a[k]).Magnitude > tol)
                return false;
        return true;
    }

    private static int SymbolErrors(Complex[] y, Complex[] a, int from)
    {
        byte[] got = Modulation.Psk16DemapHard(y.AsSpan(from)), want = Modulation.Psk16DemapHard(a.AsSpan(from));
        int errors = 0;
        for (int k = 0; k < got.Length; k += 4)
            if (!got.AsSpan(k, 4).SequenceEqual(want.AsSpan(k, 4)))
                errors++;
        return errors;
    }

    [Fact]
    public void DecisionsFollowTheDemapper()
    {
        Complex[] a = Psk16(3, 80);
        Complex[] y = [.. a.Select(z => z * new Complex(1, 0.01))]; // near the points, so each decides its own
        Complex[] lms = Sync.LmsEqualizer(y, [], 1, 0, decision: "psk16").Errors;
        Complex[] dfe = Sync.DfeEqualizer(y, [], 1, 0, 0, decision: "psk16").Errors;
        for (int k = 0; k < a.Length; k++)
        {
            Assert.True((lms[k] - (a[k] - y[k])).Magnitude < 1e-15);
            Assert.True((dfe[k] - (a[k] - y[k])).Magnitude < 1e-15);
        }
    }

    [Fact]
    public void DecisionsAreTheMappedHardDecisions()
    {
        // off the points: the reference is Psk16Map(Psk16DemapHard(y)) for every output
        Complex[] y = [.. Enumerable.Range(0, 201).Select(k => Complex.FromPolarCoordinates(0.7, -Math.PI + 2 * Math.PI * k / 200))];
        Complex[] e = Sync.LmsEqualizer(y, [], 1, 0, decision: "psk16").Errors;
        Complex[] d = Modulation.Psk16Map(Modulation.Psk16DemapHard(y));
        for (int k = 0; k < y.Length; k++)
            Assert.Equal(d[k] - y[k], e[k]);
    }

    [Fact]
    public void RlsFollowsTheDfe()
    {
        Complex[] a = Psk16(4, 120), x = Echo(a, new Complex(0.2, -0.1));
        DfeEqualization d = Sync.DfeEqualizer(x, a.AsSpan(0, 40), 5, 0, 0.5, center: 1, decision: "psk16", forgetting: 0.99);
        Equalization r = Sync.RlsEqualizer(x, a.AsSpan(0, 40), 5, 0.99, center: 1, decision: "psk16");
        Assert.True(Close(r.Symbols, d.Symbols, 0, a.Length, 1e-12));
        Assert.Equal(0, SymbolErrors(r.Symbols, a, 40));
    }

    [Fact]
    public void PilotsUndoAPiOver8Slip()
    {
        Complex[] a = Psk16(5, 60), x = Jump(a, 10, Math.PI / 8), pilots = Every(a, 14, 5);
        DfeEqualization plain = Sync.DfeEqualizer(x, a.AsSpan(0, 10), 1, 0, 0, decision: "psk16", phaseLoopGains: (0, 0));
        Assert.True(Close(plain.Symbols, x, 10, 60, 1e-15)); // unseen
        Assert.All(plain.Errors.Skip(10), e => Assert.True(e.Magnitude < 1e-15));
        DfeEqualization r = Sync.DfeEqualizer(x, a.AsSpan(0, 10), 1, 0, 0, decision: "psk16", phaseLoopGains: (0, 0),
            pilots: pilots, pilotInterval: 5);
        // window 2: corrected after the second pilot, output 19
        Assert.True(Close(r.Symbols, x, 0, 20, 1e-15));
        Assert.True(Close(r.Symbols, a, 20, 60, 1e-14));
        DfeEqualization r1 = Sync.DfeEqualizer(x, a.AsSpan(0, 10), 1, 0, 0, decision: "psk16", phaseLoopGains: (0, 0),
            pilots: pilots, pilotInterval: 5, slipWindow: 1);
        Assert.True(Close(r1.Symbols, a, 15, 60, 1e-14));
    }

    [Theory]
    [InlineData(-3)]
    [InlineData(2)]
    [InlineData(5)]
    public void PilotsUndoLargerSlipsInStepsOfPiOver8(int m)
    {
        Complex[] a = Psk16(6, 40), x = Jump(a, 8, m * Math.PI / 8);
        DfeEqualization r = Sync.DfeEqualizer(x, a.AsSpan(0, 8), 1, 0, 0, decision: "psk16", phaseLoopGains: (0, 0),
            pilots: Every(a, 10, 3), pilotInterval: 3, slipWindow: 1);
        Assert.True(Close(r.Symbols, a, 11, 40, 1e-14));
    }

    [Fact]
    public void PhaseLoopTracksThroughAnEcho()
    {
        // Es/N0 32 dB, an echo and a slow rotation: no symbol errors once trained
        Complex[] a = Psk16(7, 3000);
        Complex[] x = [.. Echo(a, new Complex(0.25, 0.1)).Select((z, k) => z * Complex.FromPolarCoordinates(1, 0.002 * k))];
        Complex[] y = Channel.Awgn(x, 32, 1, 9);
        DfeEqualization r = Sync.DfeEqualizer(y, a.AsSpan(0, 200), 5, 1, 0.05, center: 1, decision: "psk16",
            phaseLoopGains: (0.02, 0.0002));
        Assert.Equal(0, SymbolErrors(r.Symbols, a, 200));
        // the 8-PSK decision on the same symbols goes wrong
        DfeEqualization r8 = Sync.DfeEqualizer(y, a.AsSpan(0, 200), 5, 1, 0.05, center: 1, decision: "psk8",
            phaseLoopGains: (0.02, 0.0002));
        Assert.True(SymbolErrors(r8.Symbols, a, 200) > 28);
    }
}
