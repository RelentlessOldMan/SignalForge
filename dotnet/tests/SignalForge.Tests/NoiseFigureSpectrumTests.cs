using Xunit;

namespace SignalForge.Tests;

/// <summary>The Y-factor noise figure in every bin of two spectra (conventions: Noise figure,
/// Spectrum; ADR 0794).</summary>
public class NoiseFigureSpectrumTests
{
    private const double T0 = 290;

    [Fact]
    public void EachBinIsTheScalarCall()
    {
        var rng = new Random(3);
        double[] cold = new double[40], hot = new double[40], enr = new double[40];
        for (int i = 0; i < 40; i++)
        {
            cold[i] = 0.5 + 1.5 * rng.NextDouble();
            hot[i] = cold[i] * (1.5 + 28.5 * rng.NextDouble());
            enr[i] = 5 + 20 * rng.NextDouble();
        }
        NoiseFigureSpectrum perBin = Measurements.NoiseFigureYFactorSpectrum(hot, cold, enr, 250);
        NoiseFigureSpectrum one = Measurements.NoiseFigureYFactorSpectrum(hot, cold, 15.0, 250);
        for (int i = 0; i < 40; i++)
        {
            foreach (var (r, e) in new[] { (perBin, enr[i]), (one, 15.0) })
            {
                NoiseFigure s = Measurements.NoiseFigureYFactor(hot[i], cold[i], e, 250);
                Assert.Equal(s.YFactor, r.YFactor[i]);
                Assert.Equal(s.NoiseFactor, r.NoiseFactor[i]);
                Assert.Equal(s.NoiseFigureDb, r.NoiseFigureDb[i]);
                Assert.Equal(s.NoiseTemperature, r.NoiseTemperature[i]);
            }
        }
    }

    [Fact]
    public void ADeviceWhoseNoiseRisesWithFrequency()
    {
        // T_e from 50 K to 500 K across the band, read through an ENR table that falls 2 dB
        const int n = 64;
        double[] te = new double[n], hot = new double[n], cold = new double[n], enr = new double[n];
        for (int i = 0; i < n; i++)
        {
            te[i] = 50 + 450.0 * i / (n - 1);
            enr[i] = 15.5 - 2.0 * i / (n - 1);
            double th = T0 * (1 + Math.Pow(10, enr[i] / 10));
            double gain = 1e-12 * (1 + 0.5 * Math.Sin(3.0 * i / (n - 1))); // cancels in each Y
            hot[i] = gain * (th + te[i]);
            cold[i] = gain * (T0 + te[i]);
        }
        NoiseFigureSpectrum r = Measurements.NoiseFigureYFactorSpectrum(hot, cold, enr);
        for (int i = 0; i < n; i++)
        {
            Assert.True(Math.Abs(r.NoiseTemperature[i] - te[i]) <= 1e-9 * 3500, $"bin {i}: {r.NoiseTemperature[i]} vs {te[i]}");
            Assert.True(Math.Abs(r.NoiseFactor[i] - (1 + te[i] / T0)) <= 1e-12 * (1 + te[i] / T0));
        }
        Assert.True(r.NoiseFigureDb[0] < r.NoiseFigureDb[n - 1]);
    }

    [Fact]
    public void OneBin() =>
        Assert.Equal(15 - 10 * Math.Log10(9), Measurements.NoiseFigureYFactorSpectrum([10.0], [1.0], [15.0]).NoiseFigureDb[0], 14);

    [Fact]
    public void ResultsAreOnePerBin()
    {
        NoiseFigureSpectrum r = Measurements.NoiseFigureYFactorSpectrum([10.0, 6], [1.0, 2], 10.0);
        Assert.Equal([10 / 9.0, 5.0], r.NoiseFactor);
        Assert.Equal([10.0, 3.0], r.YFactor);
        Assert.Equal(2, r.NoiseFigureDb.Length);
        Assert.Equal(2, r.NoiseTemperature.Length);
    }

    [Fact]
    public void ReturnsABinBelowOne()
    {
        // ENR 1 (0 dB), Y = 12: F = 1/11
        NoiseFigureSpectrum r = Measurements.NoiseFigureYFactorSpectrum([12.0, 3], [1.0, 1], [0.0, 15]);
        Assert.True(Math.Abs(r.NoiseFactor[0] - 1 / 11.0) <= 1e-15);
    }

    public static TheoryData<double[], double[], double[], string, string?> Bad() => new()
    {
        { [], [], [], "hotPsd", null },
        { [2.0, 3], [1.0], [15.0, 15], "coldPsd", null },
        { [2.0], [1.0, 1], [15.0], "coldPsd", null },
        { [2.0, 3], [1.0, 1], [15.0, 15, 15], "enrDb", null },
        { [2.0, 3], [1.0, 1], [15.0], "enrDb", null },
        { [2.0, 1], [1.0, 1], [15.0, 15], "hotPsd", "bin 1" }, // Y = 1
        { [2.0, 3], [1.0, 0], [15.0, 15], "coldPsd", "bin 1" },
        { [2.0, double.NaN], [1.0, 1], [15.0, 15], "hotPsd", "bin 1" },
        { [2.0, 3], [1.0, 1], [15.0, double.PositiveInfinity], "enrDb", "bin 1" },
        { [2.0, 3], [1.0, 1], [4000.0, 15], "enrDb", "bin 0" }, // ENR = 10^400 overflows
    };

    [Theory]
    [MemberData(nameof(Bad))]
    public void Rejects(double[] hot, double[] cold, double[] enr, string name, string? bin)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Measurements.NoiseFigureYFactorSpectrum(hot, cold, enr));
        Assert.Equal(name, e.ParamName);
        if (bin is not null)
            Assert.StartsWith(bin + ":", e.Message, StringComparison.Ordinal);
    }

    [Fact]
    public void RejectsABinWithNoPositiveNoiseFactor()
    {
        var e = Assert.ThrowsAny<ArgumentException>(() =>
            Measurements.NoiseFigureYFactorSpectrum([3.0, 3, 2], [1.0, 1, 1], [15.0, 15, 0], 580));
        Assert.StartsWith("bin 2:", e.Message, StringComparison.Ordinal);
    }

    [Theory]
    [InlineData(0.0)]
    [InlineData(-1.0)]
    [InlineData(double.NaN)]
    public void RejectsTheColdTemperature(double tc)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Measurements.NoiseFigureYFactorSpectrum([2.0], [1.0], 15.0, tc));
        Assert.Equal("coldTemperature", e.ParamName);
        Assert.DoesNotContain("bin", e.Message, StringComparison.Ordinal);
    }

    [Theory]
    [InlineData(new[] { 2.0, double.NaN }, new[] { 1.0, 0 }, 15.0, "coldPsd", "bin 1: must be finite and positive")]
    [InlineData(new[] { 2.0, 1 }, new[] { 1.0, 1 }, 15.0, "hotPsd", "bin 1: must be finite and greater than coldPsd")]
    [InlineData(new[] { 2.0, 3 }, new[] { 1.0, 1 }, 4000.0, "enrDb", "bin 0: is too large")]
    [InlineData(new[] { 2.0, 3 }, new[] { 1.0, 1 }, 0.0, "hotPsd", "bin 0: the hot and cold powers give no finite")]
    public void ABinErrorNamesTheSpectra(double[] hot, double[] cold, double enrDb, string name, string start)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() =>
            Measurements.NoiseFigureYFactorSpectrum(hot, cold, [enrDb, enrDb], 580));
        Assert.Equal(name, e.ParamName);
        Assert.StartsWith(start, e.Message, StringComparison.Ordinal);
        Assert.Equal(2, e.Message.Split("(Parameter '").Length); // the parameter named once
    }
    [Fact]
    public void RejectsAnEnrOfMinusInfinity()
    {
        // ADR 0890: ENR = 0 at -inf dB, and with a cold source below 290 K, F would come out finite
        var e = Assert.ThrowsAny<ArgumentException>(
            () => Measurements.NoiseFigureYFactorSpectrum([2.0, 3], [1.0, 1], [15.0, double.NegativeInfinity], 77));
        Assert.Equal("enrDb", e.ParamName);
        Assert.StartsWith("bin 1:", e.Message, StringComparison.Ordinal);
    }
}
