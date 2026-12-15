using System.Numerics;

namespace SignalForge.Tests;

public class ToneMetricsTests
{
    private static double[] Cosines(int n, double dc, params (double Bin, double Amplitude)[] tones) =>
        [.. Enumerable.Range(0, n).Select(i => dc + tones.Sum(t => t.Amplitude * Math.Cos(2 * Math.PI * t.Bin * i / n)))];

    [Fact]
    public void GroupPowersAddUpToTheSpectrum()
    {
        double[] x = Cosines(256, 0.2, (17.3, 1.0), (34.6, 0.01));
        var m = Measurements.ToneMetrics(x, 256);
        var d = Spectral.WelchPsd(x, 256, window: WindowType.BlackmanHarris);
        double total = m.SignalPower + m.HarmonicPower + m.NoisePower + m.DcPower;
        Assert.Equal(d.Psd.Sum() * d.BinWidth, total, 1e-12);
    }

    [Fact]
    public void AnOffBinToneReadsItsPowerAndFrequency()
    {
        double fs = 48000, f = 100.3 * fs / 1024;
        var m = Measurements.ToneMetrics(Waveforms.RealTone(fs, 1024, f, 0.5), fs);
        Assert.Equal(0.125, m.SignalPower, 0.125e-6);
        Assert.Equal(f, m.FundamentalFrequency, 0.01 * fs / 1024);
    }

    [Fact]
    public void WhiteNoiseSetsTheSnr()
    {
        var rng = new Random(7);
        const double sigma = 0.01;
        double[] x = Cosines(8192, 0, (1000.5, 1.0));
        for (int i = 0; i < x.Length; i++)  // Box-Muller
            x[i] += sigma * Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());
        var m = Measurements.ToneMetrics(x, 8192, numHarmonics: 0);
        Assert.Equal(10 * Math.Log10(0.5 / (sigma * sigma)), m.SnrDb, 0.5);
        Assert.Equal(double.NegativeInfinity, m.ThdDb);
        Assert.Equal(m.SnrDb, m.SinadDb);
    }

    [Theory]
    [InlineData(0.0, 1)]
    [InlineData(8.6, 3)]
    [InlineData(20.0, 7)]
    public void TheDefaultKaiserWidthIsTheMainLobe(double beta, int width)
    {
        double[] x = Cosines(128, 0, (30, 1.0), (47, 1e-3));
        Assert.Equal(Measurements.ToneMetrics(x, 128, WindowType.Kaiser, beta, width),
            Measurements.ToneMetrics(x, 128, WindowType.Kaiser, beta));
    }

    [Fact]
    public void ComplexInputIsTwoSided()
    {
        Complex[] x = [.. Waveforms.Tone(64, 64, -12, 0.5).Zip(Waveforms.Tone(64, 64, 20, 0.01), (a, b) => a + b)];
        var m = Measurements.ToneMetrics(x, 64, WindowType.Hann, numHarmonics: 1);
        Assert.Equal(-12.0, m.FundamentalFrequency, 1e-12);
        Assert.Equal(0.25, m.SignalPower, 1e-12);
        Assert.Equal(0.0, m.HarmonicPower, 1e-20);
        Assert.Equal(1e-4, m.NoisePower, 1e-16);
    }

    [Fact]
    public void BadArguments()
    {
        double[] x = [.. Enumerable.Range(0, 32).Select(i => Math.Cos(1.2 * i))];
        Assert.ThrowsAny<ArgumentException>(() => Measurements.ToneMetrics(x, 32, width: -1));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.ToneMetrics(x, 32, numHarmonics: -1));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.ToneMetrics(x, 32, fundamental: double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.ToneMetrics(x, 32, WindowType.Hann, beta: 2));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.ToneMetrics(x, 32, WindowType.Kaiser));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.ToneMetrics(x.AsSpan(0, 1), 32));
    }

    [Fact]
    public void SfdrTakesTheStrongestSpurAndNeverDc()
    {
        double[] x = Cosines(1024, 0.5, (100, 1.0), (200, 0.03), (371.4, 0.001));
        var s = Measurements.Sfdr(x, 1024, numSpurs: 2);
        Assert.Equal(100.0, s.CarrierFrequency, 1e-9);
        Assert.Equal(200.0, s.SpurFrequencies[0], 1e-9);
        Assert.Equal(-20 * Math.Log10(0.03), s.SfdrDb, 1e-9);
        Assert.Equal(371.4, s.SpurFrequencies[1], 0.01);
        Assert.Equal(20 * Math.Log10(0.001), s.SpurDbc[1], 1e-3);
        var t = Measurements.ToneMetrics(x, 1024);
        Assert.Equal(t.SignalPower, s.CarrierPower);
        Assert.Throws<ArgumentOutOfRangeException>(() => Measurements.Sfdr(x, 1024, numSpurs: 0));
    }

    [Fact]
    public void RoundingLevelBinsAreNeitherSignalNorSpurs()
    {
        Assert.Throws<ArgumentException>(() => Measurements.ToneMetrics(Enumerable.Repeat(1.0, 64).ToArray(), 64));
        var s = Measurements.Sfdr(Cosines(64, 0, (5, 1)), 64, window: WindowType.Rectangular, numSpurs: 3);
        Assert.Empty(s.SpurPowers);
        Assert.Equal(double.PositiveInfinity, s.SfdrDb);
    }

    [Fact]
    public void HugeSamplesAndHugeWidthsAreHandled()
    {
        double[] x = [.. Enumerable.Range(0, 64).Select(i => Math.Cos(i * 1.2))];
        Assert.Throws<ArgumentException>(() => Measurements.ToneMetrics([.. x.Select(v => 1e160 * v)], 64));
        Assert.Throws<ArgumentException>(() => Measurements.ToneMetrics(x, 64, width: int.MaxValue));
        Assert.Throws<ArgumentException>(() => Measurements.Sfdr(x, 64, width: int.MaxValue - 1));
    }

    private static double ScaledTone(int k) =>
        Math.Sin(2 * Math.PI * 100.3 * k / 1024) + 0.01 * Math.Sin(2 * Math.PI * 200.6 * k / 1024)
        + 1e-4 * Math.Sin(0.7 * k * k) + 0.001;

    private static Complex ScaledToneComplex(int k) =>
        Complex.Exp(new Complex(0, 2 * Math.PI * 100.3 * k / 1024)) + 0.01 * Complex.Exp(new Complex(0, 2 * Math.PI * 200.6 * k / 1024))
        + 1e-4 * Complex.Exp(new Complex(0, 0.7 * k * k)) + 0.001;

    [Theory]
    [InlineData(-500)]
    [InlineData(-520)]
    [InlineData(-540)]
    [InlineData(-560)]
    [InlineData(300)]
    public void TinyAndLargeSamplesScaleExactly(int e)
    {
        // ADR 0818: samples near 2^-520 gave subnormal bin powers (the SNR 78.0 dB for 76.9), near
        // 2^-540 no power at all; every power scales by 2^(2e) exactly, and each dB value to rounding
        double[] x = [.. Enumerable.Range(0, 1024).Select(ScaledTone)];
        double[] xs = [.. x.Select(v => Math.ScaleB(v, e))];
        Complex[] z = [.. Enumerable.Range(0, 1024).Select(ScaledToneComplex)];
        Complex[] zs = [.. z.Select(v => new Complex(Math.ScaleB(v.Real, e), Math.ScaleB(v.Imaginary, e)))];
        foreach (var (want, got) in new[]
        {
            (Measurements.ToneMetrics(x, 1.0), Measurements.ToneMetrics(xs, 1.0)),
            (Measurements.ToneMetrics(z, 1.0), Measurements.ToneMetrics(zs, 1.0)),
        })
        {
            Assert.Equal(want.FundamentalFrequency, got.FundamentalFrequency);
            Assert.Equal(Math.ScaleB(want.SignalPower, 2 * e), got.SignalPower);
            Assert.Equal(Math.ScaleB(want.HarmonicPower, 2 * e), got.HarmonicPower);
            Assert.Equal(Math.ScaleB(want.NoisePower, 2 * e), got.NoisePower);
            Assert.Equal(Math.ScaleB(want.DcPower, 2 * e), got.DcPower);
            Assert.Equal(want.SnrDb, got.SnrDb, 1e-12);
            Assert.Equal(want.SinadDb, got.SinadDb, 1e-12);
            Assert.Equal(want.ThdDb, got.ThdDb, 1e-12);
            Assert.Equal(want.Enob, got.Enob, 1e-12);
        }
        foreach (var (want, got) in new[]
        {
            (Measurements.Sfdr(x, 1.0, numSpurs: 2), Measurements.Sfdr(xs, 1.0, numSpurs: 2)),
            (Measurements.Sfdr(z, 1.0, numSpurs: 2), Measurements.Sfdr(zs, 1.0, numSpurs: 2)),
        })
        {
            Assert.Equal(Math.ScaleB(want.CarrierPower, 2 * e), got.CarrierPower);
            Assert.Equal([.. want.SpurPowers.Select(v => Math.ScaleB(v, 2 * e))], got.SpurPowers);
            Assert.Equal(want.SpurFrequencies, got.SpurFrequencies);
            Assert.Equal(want.SfdrDb, got.SfdrDb, 1e-12);
            for (int i = 0; i < want.SpurDbc.Length; i++)
                Assert.Equal(want.SpurDbc[i], got.SpurDbc[i], 1e-12);
        }
    }

    [Fact]
    public void TinyImaginarySamplesScaleExactly()
    {
        // ADR 0818: the samples are scaled by their largest real or imaginary part, so a purely
        // imaginary signal near 2^-540 keeps its powers too
        Complex[] z = [.. Enumerable.Range(0, 1024).Select(k => new Complex(0, ScaledTone(k)))];
        var want = Measurements.ToneMetrics(z, 1.0);
        var got = Measurements.ToneMetrics([.. z.Select(v => new Complex(0, Math.ScaleB(v.Imaginary, -540)))], 1.0);
        Assert.Equal(Math.ScaleB(want.SignalPower, -1080), got.SignalPower);
        Assert.Equal(Math.ScaleB(want.NoisePower, -1080), got.NoisePower);
        Assert.Equal(want.SnrDb, got.SnrDb, 1e-12);
    }

    [Fact]
    public void ErrorsNameThePublicParameter()
    {
        // ADR 0839: the error named a helper's parameter, not the public method's
        double[] x = Enumerable.Repeat(1e300, 64).ToArray();
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Measurements.ToneMetrics(x, 64)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Measurements.Sfdr(x, 64)).ParamName);
    }
}
