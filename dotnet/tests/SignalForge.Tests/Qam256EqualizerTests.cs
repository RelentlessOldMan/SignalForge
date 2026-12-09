using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>256-QAM decisions in the LMS, RLS and decision-feedback equalizers (conventions:
/// Synchronization, LMS equalizer, Decision-feedback equalizer; ADR 0788).</summary>
public sealed class Qam256EqualizerTests
{
    private static Complex[] Qam256(int seed, int n)
    {
        var rng = new Random(seed);
        var bits = new byte[8 * n];
        for (int i = 0; i < bits.Length; i++)
            bits[i] = (byte)rng.Next(2);
        return Modulation.Qam256Map(bits);
    }

    private static Complex[] Echo(Complex[] a, Complex g) =>
        [.. a.Select((z, k) => k > 0 ? z + g * a[k - 1] : z)];

    private static int SymbolErrors(Complex[] y, Complex[] a, int from)
    {
        byte[] got = Modulation.Qam256DemapHard(y.AsSpan(from)), want = Modulation.Qam256DemapHard(a.AsSpan(from));
        int errors = 0;
        for (int k = 0; k < got.Length; k += 8)
            if (!got.AsSpan(k, 8).SequenceEqual(want.AsSpan(k, 8)))
                errors++;
        return errors;
    }

    [Fact]
    public void DecisionsFollowTheDemapper()
    {
        Complex[] a = Qam256(3, 300);
        Complex[] y = [.. a.Select(z => z * new Complex(1, 0.002))]; // near the points, so each decides its own
        Complex[] lms = Sync.LmsEqualizer(y, [], 1, 0, decision: "qam256").Errors;
        Complex[] dfe = Sync.DfeEqualizer(y, [], 1, 0, 0, decision: "qam256").Errors;
        for (int k = 0; k < a.Length; k++)
        {
            Assert.True((lms[k] - (a[k] - y[k])).Magnitude < 1e-15);
            Assert.True((dfe[k] - (a[k] - y[k])).Magnitude < 1e-15);
        }
    }

    [Fact]
    public void DecisionsAreTheMappedHardDecisions()
    {
        // off the points, ties included: the reference is Qam256Map(Qam256DemapHard(y))
        var rng = new Random(5);
        Complex[] y = [.. Enumerable.Range(0, 2000).Select(_ => new Complex(rng.NextDouble() * 2.8 - 1.4, rng.NextDouble() * 2.8 - 1.4))];
        double r170 = Math.Sqrt(170);
        (double, double)[] ties = [(0, 0), (0, 5), (8, 3), (4, 5), (-2, 7), (3, -14)];
        for (int k = 0; k < ties.Length; k++)
            y[k] = new Complex(ties[k].Item1 / r170, ties[k].Item2 / r170);
        Complex[] e = Sync.LmsEqualizer(y, [], 1, 0, decision: "qam256").Errors;
        Complex[] d = Modulation.Qam256Map(Modulation.Qam256DemapHard(y));
        for (int k = 0; k < y.Length; k++)
            Assert.Equal(d[k] - y[k], e[k]);
    }

    [Fact]
    public void RlsFollowsTheDfe()
    {
        Complex[] a = Qam256(4, 200), x = Echo(a, new Complex(0.2, -0.1));
        DfeEqualization d = Sync.DfeEqualizer(x, a.AsSpan(0, 60), 5, 0, 0.5, center: 1, decision: "qam256", forgetting: 0.99);
        Equalization r = Sync.RlsEqualizer(x, a.AsSpan(0, 60), 5, 0.99, center: 1, decision: "qam256");
        for (int k = 0; k < a.Length; k++)
            Assert.True((r.Symbols[k] - d.Symbols[k]).Magnitude < 1e-12);
        Assert.Equal(0, SymbolErrors(r.Symbols, a, 60));
    }

    [Fact]
    public void PilotsUndoAQuarterTurn()
    {
        Complex[] a = Qam256(5, 60);
        Complex[] x = [.. a.Select((z, k) => k >= 10 ? z * Complex.ImaginaryOne : z)]; // exact: a quarter turn from symbol 10 on
        DfeEqualization plain = Sync.DfeEqualizer(x, a.AsSpan(0, 10), 1, 0, 0, decision: "qam256", phaseLoopGains: (0, 0));
        for (int k = 10; k < 60; k++)
            Assert.True((plain.Symbols[k] - x[k]).Magnitude < 1e-15); // unseen
        Complex[] pilots = [.. Enumerable.Range(0, 10).Select(j => a[14 + 5 * j])];
        DfeEqualization r = Sync.DfeEqualizer(x, a.AsSpan(0, 10), 1, 0, 0, decision: "qam256", phaseLoopGains: (0, 0),
            pilots: pilots, pilotInterval: 5, slipWindow: 1);
        for (int k = 15; k < 60; k++)
            Assert.True((r.Symbols[k] - a[k]).Magnitude < 1e-14);
    }

    [Fact]
    public void PhaseLoopTracksThroughAnEcho()
    {
        // Es/N0 40 dB, an echo and a rotation of 0.002 rad a symbol: no symbol errors once trained
        Complex[] a = Qam256(7, 3000);
        Complex[] x = [.. Echo(a, new Complex(0.25, 0.1)).Select((z, k) => z * Complex.FromPolarCoordinates(1, 0.002 * k))];
        Complex[] y = Channel.Awgn(x, 40, 1, 9);
        DfeEqualization r = Sync.DfeEqualizer(y, a.AsSpan(0, 300), 5, 1, 0.05, center: 1, decision: "qam256",
            phaseLoopGains: (0.02, 0.0002));
        Assert.Equal(0, SymbolErrors(r.Symbols, a, 300));
        // the 64-QAM decision on the same symbols goes wrong, and so do the taps alone
        DfeEqualization r64 = Sync.DfeEqualizer(y, a.AsSpan(0, 300), 5, 1, 0.05, center: 1, decision: "qam64",
            phaseLoopGains: (0.02, 0.0002));
        Assert.True(SymbolErrors(r64.Symbols, a, 300) > 30);
        DfeEqualization r0 = Sync.DfeEqualizer(y, a.AsSpan(0, 300), 5, 1, 0.05, center: 1, decision: "qam256");
        Assert.True(SymbolErrors(r0.Symbols, a, 300) > 1000);
    }

    [Theory]
    [InlineData("QAM256")]
    [InlineData("qam128")]
    [InlineData("qam256 ")]
    public void BadDecisionNames(string bad) =>
        Assert.ThrowsAny<ArgumentException>(() => Sync.LmsEqualizer([1, Complex.ImaginaryOne], [], 1, 0, decision: bad));
}
