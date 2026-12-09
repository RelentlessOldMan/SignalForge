using Xunit;

namespace SignalForge.Tests;

/// <summary>16-PSK error-rate theory: limits, order, the nearest-neighbour approximation at high SNR, and
/// Monte-Carlo runs through Psk16Map, AWGN and Psk16DemapHard (conventions: EVM and BER; ADR 0783).</summary>
public class Psk16TheoryTests
{
    [Theory]
    [InlineData(true, 0.5)]
    [InlineData(false, 15.0 / 16)]
    public void Limits(bool ber, double guess)
    {
        Func<double, double> f = ber ? Metrics.Psk16BerTheory : Metrics.Psk16SerTheory;
        Assert.Equal(guess, f(double.NegativeInfinity), 1e-15);
        Assert.Equal(0.0, f(double.PositiveInfinity));
        Assert.Equal(0.0, f(5000));
        for (double db = -10; db < 23.5; db += 0.5)
            Assert.True(f(db) > f(db + 0.5), $"{(ber ? "BER" : "SER")} at {db} dB");
        Assert.ThrowsAny<ArgumentException>(() => f(double.NaN));
    }

    [Fact]
    public void BoundsAndOrder()
    {
        for (double db = -10; db < 24; db += 2)
        {
            double ps = Metrics.Psk16SerTheory(db), pb = Metrics.Psk16BerTheory(db);
            // one to four wrong bits in each wrong symbol
            Assert.InRange(pb, ps / 4, ps);
            // denser than 8-PSK at the same Eb/N0
            Assert.True(ps > Metrics.Psk8SerTheory(db), $"SER at {db} dB");
            Assert.True(pb > Metrics.Psk8BerTheory(db), $"BER at {db} dB");
        }
    }

    // erfc(x) = 2·Q(x√2), through the public QPSK curve ½·erfc(√(Eb/N0)) at Eb/N0 = x².
    private static double Erfc(double x) => 2 * Metrics.QpskBerTheory(10 * Math.Log10(x * x));

    [Theory]
    [InlineData(16.0)]
    [InlineData(20.0)]
    public void HighSnrApproximation(double db)
    {
        double near = Erfc(Math.Sqrt(4 * Math.Pow(10, db / 10)) * Math.Sin(Math.PI / 16));
        Assert.Equal(1, Metrics.Psk16SerTheory(db) / near, 1e-3);
        Assert.Equal(1, Metrics.Psk16BerTheory(db) / (near / 4), 1e-3);
    }

    [Theory]
    [InlineData(2.0, 50_000, 0.03)]
    [InlineData(12.0, 150_000, 0.06)]
    public void MonteCarlo(double ebN0Db, int symbols, double rel)
    {
        byte[] bits = Waveforms.Prbs(23, 4 * symbols);
        var rx = Channel.Awgn(Modulation.Psk16Map(bits), ebN0Db + 10 * Math.Log10(4), 1, 12, 1.0);
        byte[] got = Modulation.Psk16DemapHard(rx);
        int bitErrors = 0, symbolErrors = 0;
        for (int s = 0; s < symbols; s++)
        {
            int wrong = 0;
            for (int i = 4 * s; i < 4 * s + 4; i++)
                wrong += got[i] != bits[i] ? 1 : 0;
            bitErrors += wrong;
            symbolErrors += wrong > 0 ? 1 : 0;
        }
        // at 2 dB about 26000 bit errors, the second sector a tenth of them; at 12 dB about 4200
        Assert.Equal(1, bitErrors / (4.0 * symbols) / Metrics.Psk16BerTheory(ebN0Db), rel);
        Assert.Equal(1, symbolErrors / (double)symbols / Metrics.Psk16SerTheory(ebN0Db), rel);
    }
}
