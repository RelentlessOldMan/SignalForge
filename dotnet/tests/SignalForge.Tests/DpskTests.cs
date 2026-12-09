using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Differential BPSK and QPSK: exact symbols, round trips under any constant phase and scale,
/// and the detector against the plain product on random samples (conventions: Differential PSK;
/// ADR 0770).</summary>
public class DpskTests
{
    private static readonly int[] GrayStep = [0, 1, 3, 2];
    private static readonly byte[][] StepPair = [[0, 0], [0, 1], [1, 1], [1, 0]];

    private static Complex Turn(int p) => (p % 4) switch
    {
        0 => new(1, 0),
        1 => new(0, 1),
        2 => new(-1, 0),
        _ => new(0, -1),
    };

    private static Complex[] Times(Complex[] s, Func<int, Complex> f) =>
        [.. s.Select((v, n) => v * f(n))];

    [Fact]
    public void ModulatorsAreExactQuarterTurns()
    {
        byte[] bits = Waveforms.Prbs(9, 510);
        Complex[] s = Modulation.DbpskModulate(bits);
        Assert.Equal(511, s.Length);
        int p = 0;
        for (int n = 0; n < s.Length; n++)
        {
            if (n > 0)
                p += 2 * bits[n - 1];
            Assert.Equal(Turn(p), s[n]);
            Assert.False(double.IsNegative(s[n].Imaginary));
        }
        Complex[] q = Modulation.DqpskModulate(bits);
        Assert.Equal(256, q.Length);
        p = 0;
        for (int n = 0; n < q.Length; n++)
        {
            if (n > 0)
                p += GrayStep[(2 * bits[2 * n - 2]) + bits[2 * n - 1]];
            Assert.Equal(Turn(p), q[n]);
            Assert.False(q[n].Real == 0 && double.IsNegative(q[n].Real));
            Assert.False(q[n].Imaginary == 0 && double.IsNegative(q[n].Imaginary));
        }
        Assert.Equal([Complex.One], Modulation.DbpskModulate([]));
        Assert.Equal([Complex.One], Modulation.DqpskModulate([]));
    }

    [Theory]
    [InlineData(1.0)]
    [InlineData(8.289046e-323)]
    [InlineData(1e301)]
    [InlineData(3e-310)]
    [InlineData(7e300)]
    public void RoundTripUnderAnyPhaseAndScale(double scale)
    {
        byte[] bits = Waveforms.Prbs(11, 2046);
        var rng = new Random(6);
        for (int t = 0; t < 5; t++)
        {
            Complex turn = Complex.FromPolarCoordinates(scale, (rng.NextDouble() * 2 - 1) * Math.PI);
            Assert.Equal(bits, Modulation.DbpskDemodulate(Times(Modulation.DbpskModulate(bits), _ => turn)));
            Assert.Equal(bits, Modulation.DqpskDemodulate(Times(Modulation.DqpskModulate(bits), _ => turn)));
        }
    }

    [Fact]
    public void OnlyThePhaseChangeCounts()
    {
        // a slow phase drift and per-symbol amplitudes over 2^±500 leave the decisions alone
        byte[] bits = Waveforms.Prbs(9, 510);
        var rng = new Random(7);
        Complex Drift(int n) => Complex.FromPolarCoordinates(Math.ScaleB(1.0, rng.Next(-500, 500)), 0.3 * n);
        Assert.Equal(bits, Modulation.DbpskDemodulate(Times(Modulation.DbpskModulate(bits), Drift)));
        Assert.Equal(bits, Modulation.DqpskDemodulate(Times(Modulation.DqpskModulate(bits), Drift)));
    }

    [Fact]
    public void DetectorAgainstThePlainProduct()
    {
        var rng = new Random(8);
        var y = new Complex[4001];
        for (int n = 0; n < y.Length; n++)
            y[n] = new(rng.NextDouble() * 2 - 1, rng.NextDouble() * 2 - 1);
        byte[] b = Modulation.DbpskDemodulate(y);
        byte[] q = Modulation.DqpskDemodulate(y);
        for (int n = 1; n < y.Length; n++)
        {
            Complex z = y[n] * Complex.Conjugate(y[n - 1]);
            Assert.Equal(z.Real < 0 ? 1 : 0, b[n - 1]);
            int k = (((int)Math.Round(z.Phase / (Math.PI / 2))) + 4) % 4;
            Assert.Equal(StepPair[k], q[(2 * n - 2)..(2 * n)]);
        }
        Assert.Empty(Modulation.DbpskDemodulate([new(1, 1)]));
        Assert.Empty(Modulation.DqpskDemodulate([new(1, 1)]));
    }

    [Fact]
    public void TiesAndZeros()
    {
        Assert.Equal(new byte[6], Modulation.DqpskDemodulate([1, new(1, 1), new(0, 2), new(-2, 2)]));
        Assert.Equal(new byte[2], Modulation.DqpskDemodulate([1, new(1, -1)]));
        Assert.Equal(new byte[4], Modulation.DqpskDemodulate([Complex.ImaginaryOne, new(-0.0, -0.0), -1]));
        Assert.Equal(new byte[2], Modulation.DbpskDemodulate([-1, new(-0.0, 0.0), Complex.ImaginaryOne]));
    }

    [Fact]
    public void DbpskBerTheoryLimitsAndFsk()
    {
        Assert.Equal(0.5, Metrics.DbpskBerTheory(double.NegativeInfinity));
        Assert.Equal(0.0, Metrics.DbpskBerTheory(double.PositiveInfinity));
        Assert.Equal(0.0, Metrics.DbpskBerTheory(5000));
        for (double db = -10; db < 13.5; db += 0.5)
            Assert.True(Metrics.DbpskBerTheory(db) > Metrics.DbpskBerTheory(db + 0.5), $"at {db} dB");
        foreach (double db in new[] { -6.0, 0.0, 7.0, 12.0 })
        {
            // binary noncoherent FSK needs twice the Eb/N0, and lies above coherent BPSK
            double fsk = Metrics.FskBerTheory(db + 10 * Math.Log10(2), 2);
            Assert.Equal(1, Metrics.DbpskBerTheory(db) / fsk, 1e-12);
            Assert.True(Metrics.DbpskBerTheory(db) > Metrics.QpskBerTheory(db));
        }
        Assert.ThrowsAny<ArgumentException>(() => Metrics.DbpskBerTheory(double.NaN));
    }

    [Fact]
    public void DbpskBerMonteCarlo()
    {
        const double ebN0Db = 5;
        byte[] bits = Waveforms.Prbs(23, 250_000);
        Complex[] rx = Channel.Awgn(Modulation.DbpskModulate(bits), ebN0Db, 1, 9, 1.0);
        double rate = Metrics.BitErrors(bits, Modulation.DbpskDemodulate(rx)).Rate;
        // about 5300 errors, though they come in pairs: 3 sigma is under 6 %
        Assert.Equal(1, rate / Metrics.DbpskBerTheory(ebN0Db), 0.08);
    }

    [Fact]
    public void BadArgumentsThrow()
    {
        Assert.Throws<ArgumentException>(() => Modulation.DbpskModulate([0, 2]));
        Assert.Throws<ArgumentException>(() => Modulation.DqpskModulate([0, 1, 1]));
        Assert.Throws<ArgumentException>(() => Modulation.DqpskModulate([0, 3]));
        Assert.Throws<ArgumentException>(() => Modulation.DbpskDemodulate([]));
        Assert.Throws<ArgumentException>(() => Modulation.DqpskDemodulate([]));
        Assert.Throws<ArgumentException>(() => Modulation.DbpskDemodulate([1, new(0, double.NaN)]));
        Assert.Throws<ArgumentException>(() => Modulation.DqpskDemodulate([1, new(double.PositiveInfinity, 0)]));
    }
}
