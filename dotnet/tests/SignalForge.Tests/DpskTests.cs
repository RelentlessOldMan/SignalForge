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
    public void DqpskBerTheoryLimitsAndDbpsk()
    {
        Assert.Equal(0.5, Metrics.DqpskBerTheory(double.NegativeInfinity), 1e-15);
        Assert.Equal(0.0, Metrics.DqpskBerTheory(double.PositiveInfinity));
        Assert.Equal(0.0, Metrics.DqpskBerTheory(5000));
        for (double db = -10; db < 19.5; db += 0.5)
            Assert.True(Metrics.DqpskBerTheory(db) > Metrics.DqpskBerTheory(db + 0.5), $"at {db} dB");
        foreach (double db in new[] { 3.0, 6.0, 10.0, 13.0 })
        {
            // about 2.3 dB behind DBPSK at high Eb/N0, so above it but below it 3 dB later
            Assert.True(Metrics.DbpskBerTheory(db) < Metrics.DqpskBerTheory(db));
            Assert.True(Metrics.DqpskBerTheory(db) < Metrics.DbpskBerTheory(db - 3));
        }
        Assert.ThrowsAny<ArgumentException>(() => Metrics.DqpskBerTheory(double.NaN));
    }

    [Fact]
    public void D8pskTheoryLimitsAndOrder()
    {
        Assert.Equal(7.0 / 8, Metrics.D8pskSerTheory(double.NegativeInfinity));
        Assert.Equal(0.5, Metrics.D8pskBerTheory(double.NegativeInfinity));
        Assert.Equal(0.0, Metrics.D8pskSerTheory(double.PositiveInfinity));
        Assert.Equal(0.0, Metrics.D8pskBerTheory(double.PositiveInfinity));
        Assert.Equal(0.0, Metrics.D8pskBerTheory(5000));
        for (double db = -10; db < 19.5; db += 0.5)
            Assert.True(Metrics.D8pskBerTheory(db) > Metrics.D8pskBerTheory(db + 0.5), $"at {db} dB");
        foreach (double db in new[] { 4.0, 8.0, 12.0, 15.0 })
        {
            // about 3 dB behind coherent 8-PSK at high Eb/N0, so above it but below it 4 dB later
            Assert.True(Metrics.Psk8BerTheory(db) < Metrics.D8pskBerTheory(db));
            Assert.True(Metrics.D8pskBerTheory(db) < Metrics.Psk8BerTheory(db - 4));
            Assert.True(Metrics.DqpskBerTheory(db) < Metrics.D8pskBerTheory(db));
            Assert.True(Metrics.D8pskSerTheory(db) / 3 <= Metrics.D8pskBerTheory(db));
            Assert.True(Metrics.D8pskBerTheory(db) < Metrics.D8pskSerTheory(db));
        }
        // high Eb/N0: only the next step counts, one bit of three
        Assert.Equal(1.0, 3 * Metrics.D8pskBerTheory(18) / Metrics.D8pskSerTheory(18), 1e-6);
        Assert.ThrowsAny<ArgumentException>(() => Metrics.D8pskBerTheory(double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Metrics.D8pskSerTheory(double.NaN));
    }

    [Fact]
    public void D8pskBerAndSerMonteCarlo()
    {
        const double ebN0Db = 10;
        byte[] bits = Waveforms.Prbs(23, 600_000);
        Complex[] rx = Channel.Awgn(Modulation.D8pskModulate(bits), ebN0Db + 10 * Math.Log10(3), 1, 12, 1.0);
        byte[] got = Modulation.D8pskDemodulate(rx);
        int n = bits.Length / 3;
        double ser = Enumerable.Range(0, n).Count(s => got[3 * s] != bits[3 * s] || got[3 * s + 1] != bits[3 * s + 1] || got[3 * s + 2] != bits[3 * s + 2]) / (double)n;
        // about 6700 bit errors and as many symbol errors, though they come in pairs
        Assert.Equal(1, Metrics.BitErrors(bits, got).Rate / Metrics.D8pskBerTheory(ebN0Db), 0.08);
        Assert.Equal(1, ser / Metrics.D8pskSerTheory(ebN0Db), 0.08);
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void DqpskBerMonteCarlo(bool pi4)
    {
        const double ebN0Db = 6;
        byte[] bits = Waveforms.Prbs(23, 250_000);
        Complex[] tx = pi4 ? Modulation.Pi4DqpskModulate(bits) : Modulation.DqpskModulate(bits);
        Complex[] rx = Channel.Awgn(tx, ebN0Db + 10 * Math.Log10(2), 1, 11, 1.0);
        byte[] got = pi4 ? Modulation.Pi4DqpskDemodulate(rx) : Modulation.DqpskDemodulate(rx);
        // about 4300 errors, though they come in pairs and bursts
        Assert.Equal(1, Metrics.BitErrors(bits, got).Rate / Metrics.DqpskBerTheory(ebN0Db), 0.08);
    }

    [Fact]
    public void Pi4DqpskSymbolsAlternateAxesAndDiagonals()
    {
        byte[] bits = Waveforms.Prbs(9, 510);
        Complex[] s = Modulation.Pi4DqpskModulate(bits);
        Assert.Equal(256, s.Length);
        double h = Math.Sqrt(0.5);
        Complex[] table = [new(1, 0), new(h, h), new(0, 1), new(-h, h), new(-1, 0), new(-h, -h), new(0, -1), new(h, -h)];
        int[] step = [1, 3, 7, 5];
        int p = 0;
        for (int n = 0; n < s.Length; n++)
        {
            if (n > 0)
                p = (p + step[(2 * bits[2 * n - 2]) + bits[2 * n - 1]]) % 8;
            Assert.Equal(table[p], s[n]);
            Assert.Equal(n % 2, p % 2);
            Assert.False(s[n].Real == 0 && double.IsNegative(s[n].Real));
            Assert.False(s[n].Imaginary == 0 && double.IsNegative(s[n].Imaginary));
        }
    }

    [Theory]
    [InlineData(1.0)]
    [InlineData(8.289046e-323)]
    [InlineData(7e300)]
    public void Pi4DqpskRoundTripDriftAndPlainProduct(double scale)
    {
        byte[] bits = Waveforms.Prbs(11, 2046);
        Complex[] s = Modulation.Pi4DqpskModulate(bits);
        var rng = new Random(10);
        for (int t = 0; t < 3; t++)
        {
            Complex turn = Complex.FromPolarCoordinates(scale, (rng.NextDouble() * 2 - 1) * Math.PI);
            Assert.Equal(bits, Modulation.Pi4DqpskDemodulate(Times(s, _ => turn)));
        }
        Complex Drift(int n) => Complex.FromPolarCoordinates(Math.ScaleB(1.0, rng.Next(-500, 500)), 0.5 * n);
        Assert.Equal(bits, Modulation.Pi4DqpskDemodulate(Times(s, Drift)));
        var y = new Complex[1001];
        for (int n = 0; n < y.Length; n++)
            y[n] = new(rng.NextDouble() * 2 - 1, rng.NextDouble() * 2 - 1);
        byte[] got = Modulation.Pi4DqpskDemodulate(y);
        for (int n = 1; n < y.Length; n++)
        {
            Complex z = y[n] * Complex.Conjugate(y[n - 1]);
            Assert.Equal(z.Imaginary < 0 ? 1 : 0, got[2 * n - 2]);
            Assert.Equal(z.Real < 0 ? 1 : 0, got[2 * n - 1]);
        }
    }

    [Fact]
    public void D8pskSymbolsFollowGraySteps()
    {
        byte[] bits = Waveforms.Prbs(9, 510);
        Complex[] s = Modulation.D8pskModulate(bits);
        Assert.Equal(171, s.Length);
        double h = Math.Sqrt(0.5);
        Complex[] table = [new(1, 0), new(h, h), new(0, 1), new(-h, h), new(-1, 0), new(-h, -h), new(0, -1), new(h, -h)];
        int[] labelStep = [0, 1, 3, 2, 7, 6, 4, 5];
        int p = 0;
        for (int n = 0; n < s.Length; n++)
        {
            if (n > 0)
                p = (p + labelStep[(4 * bits[3 * n - 3]) + (2 * bits[3 * n - 2]) + bits[3 * n - 1]]) % 8;
            Assert.Equal(table[p], s[n]);
            Assert.False(s[n].Real == 0 && double.IsNegative(s[n].Real));
            Assert.False(s[n].Imaginary == 0 && double.IsNegative(s[n].Imaginary));
        }
    }

    [Theory]
    [InlineData(1.0)]
    [InlineData(8.289046e-323)]
    [InlineData(7e300)]
    public void D8pskRoundTripDriftAndPsk8Decision(double scale)
    {
        byte[] bits = Waveforms.Prbs(11, 2046);
        Complex[] s = Modulation.D8pskModulate(bits);
        var rng = new Random(12);
        for (int t = 0; t < 3; t++)
        {
            Complex turn = Complex.FromPolarCoordinates(scale, (rng.NextDouble() * 2 - 1) * Math.PI);
            Assert.Equal(bits, Modulation.D8pskDemodulate(Times(s, _ => turn)));
        }
        Complex Drift(int n) => Complex.FromPolarCoordinates(Math.ScaleB(1.0, rng.Next(-500, 500)), 0.2 * n);
        Assert.Equal(bits, Modulation.D8pskDemodulate(Times(s, Drift)));
        // the step is the 8-PSK decision on the plain product, away from the sector boundaries
        var y = new Complex[1001];
        for (int n = 0; n < y.Length; n++)
            y[n] = new(rng.NextDouble() * 2 - 1, rng.NextDouble() * 2 - 1);
        var z = new Complex[y.Length - 1];
        for (int n = 1; n < y.Length; n++)
            z[n - 1] = y[n] * Complex.Conjugate(y[n - 1]);
        Assert.Equal(Modulation.Psk8DemapHard(z), Modulation.D8pskDemodulate(y));
    }

    [Fact]
    public void D8pskNoiseFreeDecisionsSurviveSmallNoise()
    {
        byte[] bits = Waveforms.Prbs(15, 30_000);
        Complex[] rx = Channel.Awgn(Modulation.D8pskModulate(bits), 30, 1, 13, 1.0);
        Assert.Equal(0, Metrics.BitErrors(bits, Modulation.D8pskDemodulate(rx)).Errors);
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
        Assert.Throws<ArgumentException>(() => Modulation.Pi4DqpskModulate([1]));
        Assert.Throws<ArgumentException>(() => Modulation.Pi4DqpskModulate([0, 2]));
        Assert.Throws<ArgumentException>(() => Modulation.Pi4DqpskDemodulate([]));
        Assert.Throws<ArgumentException>(() => Modulation.Pi4DqpskDemodulate([1, new(double.NaN, 0)]));
        Assert.Throws<ArgumentException>(() => Modulation.D8pskModulate([1, 0]));
        Assert.Throws<ArgumentException>(() => Modulation.D8pskModulate([0, 2, 0]));
        Assert.Throws<ArgumentException>(() => Modulation.D8pskModulate([0, 0, 2]));
        Assert.Throws<ArgumentException>(() => Modulation.D8pskDemodulate([]));
        Assert.Throws<ArgumentException>(() => Modulation.D8pskDemodulate([1, new(0, double.PositiveInfinity)]));
    }
}
