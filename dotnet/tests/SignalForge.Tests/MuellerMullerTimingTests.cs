using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Mueller and Muller timing recovery against its definition and a shaped link
/// (conventions: Synchronization, Tracking loops; ADR 0924).</summary>
public class MuellerMullerTimingTests
{
    private const int Sps = 4;

    private static (Complex[] Rx, int First, Complex[] Symbols) Link(int nsym, double delay, bool qpsk)
    {
        var bits = Waveforms.Prbs(15, (qpsk ? 2 : 1) * nsym);
        Complex[] sym = qpsk ? Modulation.QpskMap(bits) : Modulation.BpskMap(bits);
        double[] h = Dsp.RrcTaps(0.35, Sps, 10);
        Complex[] tx = [.. Dsp.PulseShape(sym, h, Sps), .. new Complex[64]];
        return (Dsp.Convolve(Channel.FractionalDelay(tx, delay), h), h.Length - 1, sym);
    }

    [Fact]
    public void OnGridByHand()
    {
        Complex[] ramp = [.. Enumerable.Range(0, 14).Select(n => new Complex(n - 6, 3 - n / 2.0))];
        TimingRecovery r = Sync.MuellerMullerTiming(ramp, 4, 0, 0, 1);
        Assert.Equal([1.0, 5, 9, 13], r.Positions);
        Assert.Equal([0.0, 6, 3, -6], r.Errors);
    }

    [Fact]
    public void AZeroPartDecidesPlusOne() =>
        Assert.Equal([0.0, -1], Sync.MuellerMullerTiming([Complex.ImaginaryOne, 0, 2], 2, 0, 0).Errors);

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void PositiveWhenLate(bool qpsk)
    {
        var (rx, first, _) = Link(1500, 0, qpsk);
        double late = Sync.MuellerMullerTiming(rx, Sps, 0, 0, first + 0.3).Errors[1..1400].Average();
        double early = Sync.MuellerMullerTiming(rx, Sps, 0, 0, first - 0.3).Errors[1..1400].Average();
        double on = Sync.MuellerMullerTiming(rx, Sps, 0, 0, first).Errors[1..1400].Average();
        Assert.True(late > 0.1 && early < -0.1, $"{late} {early}");
        Assert.True(Math.Abs(on) < 0.02 * late, $"{on}");
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void ClosedLoopFindsTheDelay(bool qpsk)
    {
        var (rx, first, sym) = Link(3000, 2.3, qpsk);
        var (clean, _, _) = Link(1500, 0, qpsk);
        double late = Sync.MuellerMullerTiming(clean, Sps, 0, 0, first + 0.1).Errors[1..1400].Average();
        double early = Sync.MuellerMullerTiming(clean, Sps, 0, 0, first - 0.1).Errors[1..1400].Average();
        var (kp, ki) = Sync.PiLoopGains(0.01, 1 / Math.Sqrt(2), (late - early) / 0.2);
        TimingRecovery r = Sync.MuellerMullerTiming(rx, Sps, kp, ki, first + 1.0);
        double want = (first + 2.3) % Sps;
        for (int k = 1500; k < 2900; k++)
            Assert.True(Math.Abs(r.Positions[k] % Sps - want) < 0.02, $"k {k}");
        int k0 = (int)Math.Round((r.Positions[2000] - first - 2.3) / Sps);
        for (int k = 0; k < 900; k++)
        {
            Assert.Equal(Math.Sign(sym[k0 + k].Real), Math.Sign(r.Symbols[2000 + k].Real));
            if (qpsk)
                Assert.Equal(Math.Sign(sym[k0 + k].Imaginary), Math.Sign(r.Symbols[2000 + k].Imaginary));
        }
    }

    [Fact]
    public void ReadsOnePointPerSymbol()
    {
        var y = new Complex[64];
        for (int n = 0; n < 64; n += 8)
            y[n] = n % 16 == 0 ? 1 : -1;
        TimingRecovery a = Sync.MuellerMullerTiming(y, 8, 0, 0, halfWidth: 2);
        for (int n = 4; n < 64; n += 8)
            y[n] = 5;
        TimingRecovery b = Sync.MuellerMullerTiming(y, 8, 0, 0, halfWidth: 2);
        Assert.Equal(a.Errors, b.Errors);
        Assert.Contains(Sync.GardnerTiming(y, 8, 0, 0, halfWidth: 2).Errors, e => e != 0);
    }

    [Fact]
    public void EmptyAndPastTheEnd()
    {
        Assert.Empty(Sync.MuellerMullerTiming([], 4, 0.1, 0.01).Symbols);
        Assert.Empty(Sync.MuellerMullerTiming([1, 2, 3], 2, 0.1, 0, 2.5).Positions);
    }

    [Fact]
    public void BadArguments()
    {
        Complex[] y = [1, 2];
        Assert.ThrowsAny<ArgumentException>(() => Sync.MuellerMullerTiming(y, 1, 0.1, 0));
        Assert.ThrowsAny<ArgumentException>(() => Sync.MuellerMullerTiming(y, 2, -0.1, 0));
        Assert.ThrowsAny<ArgumentException>(() => Sync.MuellerMullerTiming(y, 2, 0.1, double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Sync.MuellerMullerTiming(y, 2, 0.1, 0, -1));
        Assert.ThrowsAny<ArgumentException>(() => Sync.MuellerMullerTiming(y, 2, 0.1, 0, halfWidth: 0));
        Assert.ThrowsAny<ArgumentException>(() => Sync.MuellerMullerTiming([1, double.PositiveInfinity], 2, 0.1, 0));
    }
}
