using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Early-late gate timing recovery against its definition and a shaped link
/// (conventions: Synchronization, Tracking loops; ADR 0925).</summary>
public class EarlyLateTimingTests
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
        TimingRecovery r = Sync.EarlyLateTiming(ramp, 4, 0, 0, 2);
        Assert.Equal([2.0, 6, 10], r.Positions);
        Assert.Equal([20.0, 0, -20], r.Errors);
    }

    [Fact]
    public void OutsideIsZero() =>
        Assert.Equal([-6.0, 8], Sync.EarlyLateTiming([3, 1, 2, 5, 4], 4, 0, 0).Errors);

    [Fact]
    public void OddSamplesPerSymbolReadsBetweenSamples()
    {
        Complex[] y = [.. Enumerable.Range(0, 40).Select(n => new Complex(Math.Cos(0.3 * n), 0.5 * Math.Sin(0.7 * n)))];
        TimingRecovery r = Sync.EarlyLateTiming(y, 3, 0, 0, 6);
        Complex[] half = Channel.FractionalDelay(y, 0.5, 8);
        for (int k = 0; k < 10; k++)
        {
            int t = 6 + 3 * k;
            double want = (Complex.Conjugate(y[t]) * (half[t - 1] - half[t + 2])).Real;
            Assert.True(Math.Abs(r.Errors[k] - want) < 1e-12, $"k {k}");
        }
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void PositiveWhenLate(bool qpsk)
    {
        var (rx, first, _) = Link(1500, 0, qpsk);
        double late = Sync.EarlyLateTiming(rx, Sps, 0, 0, first + 0.3).Errors[1..1400].Average();
        double early = Sync.EarlyLateTiming(rx, Sps, 0, 0, first - 0.3).Errors[1..1400].Average();
        double on = Sync.EarlyLateTiming(rx, Sps, 0, 0, first).Errors[1..1400].Average();
        Assert.True(late > 0.03 && early < -0.03, $"{late} {early}");
        Assert.True(Math.Abs(on) < 0.02 * late, $"{on}");
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void ClosedLoopFindsTheDelay(bool qpsk)
    {
        var (rx, first, sym) = Link(3000, 2.3, qpsk);
        var (clean, _, _) = Link(1500, 0, qpsk);
        double late = Sync.EarlyLateTiming(clean, Sps, 0, 0, first + 0.1).Errors[1..1400].Average();
        double early = Sync.EarlyLateTiming(clean, Sps, 0, 0, first - 0.1).Errors[1..1400].Average();
        var (kp, ki) = Sync.PiLoopGains(0.003, 1 / Math.Sqrt(2), (late - early) / 0.2);
        TimingRecovery r = Sync.EarlyLateTiming(rx, Sps, kp, ki, first + 1.0);
        double want = (first + 2.3) % Sps;
        double[] off = [.. r.Positions[1500..2900].Select(p => p % Sps - want)];
        double mean = off.Average();
        Assert.True(Math.Abs(mean) < 0.1, $"{mean}");
        Assert.True(Math.Sqrt(off.Average(o => (o - mean) * (o - mean))) < 0.05);
        int k0 = (int)Math.Round((r.Positions[2000] - first - 2.3) / Sps);
        for (int k = 0; k < 900; k++)
        {
            Assert.Equal(Math.Sign(sym[k0 + k].Real), Math.Sign(r.Symbols[2000 + k].Real));
            if (qpsk)
                Assert.Equal(Math.Sign(sym[k0 + k].Imaginary), Math.Sign(r.Symbols[2000 + k].Imaginary));
        }
    }

    [Fact]
    public void ReadsHalfASymbolEitherSide()
    {
        var y = new Complex[64];
        for (int n = 0; n < 64; n += 8)
            y[n] = 1;
        Assert.All(Sync.EarlyLateTiming(y, 8, 0, 0, halfWidth: 2).Errors, e => Assert.Equal(0.0, e));
        for (int n = 4; n < 64; n += 8)
            y[n] = 5;
        double[] b = Sync.EarlyLateTiming(y, 8, 0, 0, halfWidth: 2).Errors;
        Assert.Equal(-5.0, b[0]);
        Assert.All(b[1..], e => Assert.Equal(0.0, e));
    }

    [Fact]
    public void EmptyAndPastTheEnd()
    {
        Assert.Empty(Sync.EarlyLateTiming([], 4, 0.1, 0.01).Symbols);
        Assert.Empty(Sync.EarlyLateTiming([1, 2, 3], 2, 0.1, 0, 2.5).Positions);
    }

    [Fact]
    public void BadArguments()
    {
        Complex[] y = [1, 2];
        Assert.ThrowsAny<ArgumentException>(() => Sync.EarlyLateTiming(y, 1, 0.1, 0));
        Assert.ThrowsAny<ArgumentException>(() => Sync.EarlyLateTiming(y, 2, -0.1, 0));
        Assert.ThrowsAny<ArgumentException>(() => Sync.EarlyLateTiming(y, 2, 0.1, double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Sync.EarlyLateTiming(y, 2, 0.1, 0, -1));
        Assert.ThrowsAny<ArgumentException>(() => Sync.EarlyLateTiming(y, 2, 0.1, 0, halfWidth: 0));
        Assert.ThrowsAny<ArgumentException>(() => Sync.EarlyLateTiming([1, double.PositiveInfinity], 2, 0.1, 0));
    }
}
