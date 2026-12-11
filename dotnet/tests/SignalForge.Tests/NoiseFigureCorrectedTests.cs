using Xunit;

namespace SignalForge.Tests;

/// <summary>Second-stage correction of the Y-factor noise figure (conventions: Noise figure,
/// Second-stage correction; ADR 0793).</summary>
public class NoiseFigureCorrectedTests
{
    private const double K = 1.380649e-23, T0 = 290;

    // the receiver puts out kbg2 (T_in + t2); the device in front makes T_in = g1 (T_source + t1)
    private static (double, double, double, double) Measure(double t1, double g1, double t2, double enrDb, double tc = T0)
    {
        const double kbg2 = K * 1e6 * 1e4;
        double th = T0 * (1 + Math.Pow(10, enrDb / 10));
        return (kbg2 * (g1 * (th + t1) + t2), kbg2 * (g1 * (tc + t1) + t2), kbg2 * (th + t2), kbg2 * (tc + t2));
    }

    public static TheoryData<double, double, double, double, double> Chains()
    {
        var d = new TheoryData<double, double, double, double, double>();
        foreach (double t1 in new[] { 0.0, 35, 290, 1500 })
            foreach (double g1Db in new[] { 0.0, 10, 25 })
                foreach (double t2 in new[] { 100.0, 1000, 8000 })
                    foreach (var (enr, tc) in new[] { (15.0, 290.0), (5.0, 77.0), (25.0, 300.0) })
                        d.Add(t1, g1Db, t2, enr, tc);
        return d;
    }

    [Theory]
    [MemberData(nameof(Chains))]
    public void MeasuresASimulatedChain(double t1, double g1Db, double t2, double enrDb, double tc)
    {
        double g1 = Math.Pow(10, g1Db / 10);
        var (h, c, rh, rc) = Measure(t1, g1, t2, enrDb, tc);
        CorrectedNoiseFigure r = Measurements.NoiseFigureYFactorCorrected(h, c, rh, rc, enrDb, tc);
        Assert.True(Math.Abs(r.NoiseTemperature - t1) <= 1e-8 * (t1 + t2 + 300), $"{r.NoiseTemperature} vs {t1}");
        Assert.True(Math.Abs(r.NoiseFactor - (1 + t1 / T0)) <= 1e-8 * (1 + (t1 + t2) / T0));
        Assert.True(Math.Abs(r.GainDb - g1Db) <= 1e-12);
        Assert.True(Math.Abs(r.ReceiverNoiseFactor - (1 + t2 / T0)) <= 1e-11 * (1 + t2 / T0));
        // Friis: the chain's noise factor is F1 + (F2 - 1)/G1
        double friis = 1 + t1 / T0 + t2 / T0 / g1;
        Assert.True(Math.Abs(r.SystemNoiseFactor - friis) <= 1e-11 * friis);
        Assert.Equal(10 * Math.Log10(r.NoiseFactor), r.NoiseFigureDb);
    }

    [Fact]
    public void PartsAreTheYFactorMeasurements()
    {
        const double h = 7, c = 1.5, rh = 3, rc = 0.4;
        CorrectedNoiseFigure r = Measurements.NoiseFigureYFactorCorrected(h, c, rh, rc, 14, 250);
        NoiseFigure s = Measurements.NoiseFigureYFactor(h, c, 14, 250), q = Measurements.NoiseFigureYFactor(rh, rc, 14, 250);
        Assert.Equal(s.NoiseFactor, r.SystemNoiseFactor);
        Assert.Equal(q.NoiseFactor, r.ReceiverNoiseFactor);
        double g = (h - c) / (rh - rc);
        Assert.Equal(10 * Math.Log10(g), r.GainDb);
        double want = s.NoiseTemperature - q.NoiseTemperature / g;
        Assert.True(Math.Abs(r.NoiseTemperature - want) <= 1e-15 * Math.Abs(want));
    }

    [Fact]
    public void TheCorrectionMattersAtLowGain()
    {
        // a 3 dB amplifier with 100 K in front of a 2000 K receiver: uncorrected 5.5 dB too high
        var (h, c, rh, rc) = Measure(100, 2, 2000, 15);
        CorrectedNoiseFigure r = Measurements.NoiseFigureYFactorCorrected(h, c, rh, rc, 15);
        Assert.True(Math.Abs(r.NoiseTemperature - 100) <= 1e-9 * 100);
        Assert.Equal(5.52, 10 * Math.Log10(r.SystemNoiseFactor) - r.NoiseFigureDb, 2);
    }

    [Fact]
    public void BelowOneIsReturned()
    {
        // the chain shows less noise than the receiver's calibration explains: T1 < 0
        var (h, c, rh, rc) = Measure(-100, 10, 500, 15);
        CorrectedNoiseFigure r = Measurements.NoiseFigureYFactorCorrected(h, c, rh, rc, 15);
        Assert.True(Math.Abs(r.NoiseTemperature + 100) <= 1e-9 * 100);
        Assert.InRange(r.NoiseFactor, double.Epsilon, 1);
    }

    [Theory]
    [InlineData(0, 1.5, "hotPower")]
    [InlineData(1, 0.0, "coldPower")]
    [InlineData(0, double.PositiveInfinity, "hotPower")]
    [InlineData(1, double.NaN, "coldPower")]
    [InlineData(2, 0.4, "receiverHotPower")]
    [InlineData(2, double.NaN, "receiverHotPower")]
    [InlineData(3, 0.0, "receiverColdPower")]
    [InlineData(3, -1.0, "receiverColdPower")]
    [InlineData(4, double.PositiveInfinity, "enrDb")]
    [InlineData(5, 0.0, "coldTemperature")]
    [InlineData(5, double.NaN, "coldTemperature")]
    public void RejectsArguments(int i, double bad, string name)
    {
        double[] a = [7, 1.5, 3, 0.4, 14, 290];
        a[i] = bad;
        var e = Assert.ThrowsAny<ArgumentException>(() => Measurements.NoiseFigureYFactorCorrected(a[0], a[1], a[2], a[3], a[4], a[5]));
        Assert.Equal(name, e.ParamName);
    }

    [Theory]
    [InlineData(2.0, 1.0, 3.0, 1.0, 0.0, 580.0)] // the system's F = -1
    [InlineData(3.0, 1.0, 20.0, 1.0, 10.0, 580.0)] // F12 = (10 - 3)/2, the receiver's F = -10/19
    [InlineData(1e300, 1e-300, 2e-300, 1e-300, 15.0, 290.0)] // Y12 overflows
    [InlineData(1e300, 1e299, 2e-300, 1e-300, 15.0, 290.0)] // Y12 = 10, Y2 = 2, G1 = 9e599 overflows
    [InlineData(1.5, 0.5, 2.0, 1.0, 10.0, 290.0)] // F12 = 5, F2 = 10, G1 = 1: F1 = 5 - 9 = -4
    [InlineData(48.0, 8.0, 96.0, 16.0, 10.0, 290.0)] // F12 = 2, F2 = 2, G1 = 1/2: F1 = 2 - 2 = 0
    [InlineData(7.0, 1.5, 3.0, 0.4, 4000.0, 290.0)] // ENR = 10^400 overflows
    public void RejectsMeasurements(double h, double c, double rh, double rc, double enrDb, double tc) =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.NoiseFigureYFactorCorrected(h, c, rh, rc, enrDb, tc));

    [Theory]
    [InlineData(2.0, 1.0, 3.0, 1.0, 0.0, 580.0, "hotPower", "the hot and cold powers give")]
    [InlineData(3.0, 1.0, 20.0, 1.0, 10.0, 580.0, "receiverHotPower", "the receiver's hot and cold powers give")]
    [InlineData(3.0, 1.0, double.NaN, 0.0, 10.0, 290.0, "receiverColdPower", "must be finite and positive")]
    [InlineData(1e300, 1e299, 2e-300, 1e-300, 15.0, 290.0, "hotPower", "the device's gain")]
    [InlineData(1.5, 0.5, 2.0, 1.0, 10.0, 290.0, "hotPower", "the measurements give no finite positive")]
    public void NamesTheFailingPair(double h, double c, double rh, double rc, double enrDb, double tc, string name, string start)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Measurements.NoiseFigureYFactorCorrected(h, c, rh, rc, enrDb, tc));
        Assert.Equal(name, e.ParamName);
        Assert.StartsWith(start, e.Message, StringComparison.Ordinal);
    }
}
