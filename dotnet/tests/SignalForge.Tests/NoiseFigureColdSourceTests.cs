using Xunit;

namespace SignalForge.Tests;

/// <summary>Noise figure by the cold-source (gain) method (conventions: Noise figure, Cold source;
/// ADR 0792).</summary>
public class NoiseFigureColdSourceTests
{
    private const double K = 1.380649e-23; // Boltzmann's constant, exact in the SI

    public static TheoryData<double, double, double, double> Devices()
    {
        var d = new TheoryData<double, double, double, double>();
        foreach (double te in new[] { 0.0, 35, 290, 1500, 12000 })
            foreach (double ts in new[] { 0.0, 77, 290, 300 })
                foreach (var (g, bw) in new[] { (20.0, 1e6), (-3.0, 4e3), (63.5, 2.5e7) })
                    d.Add(te, ts, g, bw);
        return d;
    }

    [Theory]
    [MemberData(nameof(Devices))]
    public void MeasuresASimulatedDevice(double te, double ts, double gainDb, double bw)
    {
        // a device adding te kelvin: the output noise is k B G (source + te)
        double p = K * bw * Math.Pow(10, gainDb / 10) * (ts + te);
        if (p == 0) // a 0 K source into a noiseless device has no output power to measure
        {
            Assert.ThrowsAny<ArgumentException>(() => Measurements.NoiseFigureColdSource(p, gainDb, bw, ts));
            return;
        }
        ColdSourceNoiseFigure r = Measurements.NoiseFigureColdSource(p, gainDb, bw, ts);
        Assert.True(Math.Abs(r.NoiseTemperature - te) <= 1e-9 * (ts + te), $"{r.NoiseTemperature} vs {te}");
        Assert.True(Math.Abs(r.NoiseFactor - (1 + te / 290)) <= 1e-11 * (1 + te / 290) + 1e-12);
        Assert.Equal(10 * Math.Log10(r.NoiseFactor), r.NoiseFigureDb);
    }

    [Fact]
    public void TheTextbookCase()
    {
        // −174 dBm/Hz is k T0; an amplifier of 30 dB gain and 3 dB noise figure over 1 MHz puts out
        // k T0 B G F, about −81 dBm
        double f = Math.Pow(10, 0.3);
        double p = K * 290 * 1e6 * 1000 * f;
        ColdSourceNoiseFigure r = Measurements.NoiseFigureColdSource(p, 30, 1e6);
        Assert.True(Math.Abs(r.NoiseFigureDb - 3) <= 1e-12);
        Assert.True(Math.Abs(r.NoiseTemperature - 290 * (f - 1)) <= 1e-12 * 290 * (f - 1));
        Assert.Equal(-80.98, 10 * Math.Log10(p / 1e-3), 2);
    }

    [Fact]
    public void TheDefaultSourceIsT0() =>
        Assert.Equal(Measurements.NoiseFigureColdSource(1e-12, 40, 1e5, 290), Measurements.NoiseFigureColdSource(1e-12, 40, 1e5));

    [Fact]
    public void MatchesTheYFactorMethod()
    {
        // the same device seen hot (ENR 15 dB) and cold: both methods give its noise figure
        const double te = 438, gainDb = 25, bw = 2e6;
        double g = K * bw * Math.Pow(10, gainDb / 10);
        double th = 290 * (1 + Math.Pow(10, 1.5));
        NoiseFigure y = Measurements.NoiseFigureYFactor(g * (th + te), g * (290 + te), 15);
        ColdSourceNoiseFigure c = Measurements.NoiseFigureColdSource(g * (290 + te), gainDb, bw);
        Assert.True(Math.Abs(c.NoiseFactor - y.NoiseFactor) <= 1e-12 * y.NoiseFactor);
    }

    [Fact]
    public void BelowOneIsReturned()
    {
        // less output than k Ts B G alone: a negative noise temperature, F between 0 and 1
        ColdSourceNoiseFigure r = Measurements.NoiseFigureColdSource(K * 1e6 * 100 * 145, 20, 1e6);
        Assert.True(Math.Abs(r.NoiseTemperature + 145) <= 1e-12 * 145);
        Assert.True(Math.Abs(r.NoiseFactor - 0.5) <= 1e-12);
    }

    [Theory]
    [InlineData(0.0, 20.0, 1e6, 290.0)]
    [InlineData(-1e-12, 20.0, 1e6, 290.0)]
    [InlineData(double.PositiveInfinity, 20.0, 1e6, 290.0)]
    [InlineData(double.NaN, 20.0, 1e6, 290.0)]
    [InlineData(1e-12, double.PositiveInfinity, 1e6, 290.0)]
    [InlineData(1e-12, double.NaN, 1e6, 290.0)]
    [InlineData(1e-12, 4000.0, 1e6, 290.0)] // G = 10^400 overflows
    [InlineData(1e-12, 20.0, 0.0, 290.0)]
    [InlineData(1e-12, 20.0, -1e6, 290.0)]
    [InlineData(1e-12, 20.0, double.PositiveInfinity, 290.0)]
    [InlineData(1e-12, 3000.0, 1e300, 290.0)] // k B G overflows
    [InlineData(1e-12, 20.0, 1e6, -1.0)]
    [InlineData(1e-12, 20.0, 1e6, double.NaN)]
    [InlineData(1e-12, 20.0, 1e6, double.PositiveInfinity)]
    [InlineData(4.00388e-13, 20.0, 1e6, 1000.0)] // k B G 290: F < 0
    [InlineData(1e-12, -4000.0, 1e6, 290.0)] // G underflows to 0
    public void Rejects(double p, double g, double bw, double ts) =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.NoiseFigureColdSource(p, g, bw, ts));
}
