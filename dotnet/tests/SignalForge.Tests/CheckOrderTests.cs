using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Modulation checks its arguments in the same order in both languages, so a call with two bad
/// arguments names the same one: the scalars before the samples, a bit's value before the bit count
/// (ADR 0985); the channels check a seed last, as Python does (ADR 0988).</summary>
public class CheckOrderTests
{
    public static TheoryData<string> Demappers => ["Bpsk", "Pam4", "Pam8", "Qpsk", "Psk8", "Psk16", "Qam16", "Qam64", "Qam256"];

    [Theory]
    [MemberData(nameof(Demappers))]
    public void NoiseVarianceIsCheckedBeforeTheSymbols(string name)
    {
        var f = typeof(Modulation).GetMethod(name + "DemapLlr")!.CreateDelegate<Func<ReadOnlySpan<Complex>, double, double[]>>();
        var e = Assert.ThrowsAny<ArgumentException>(() => f([new Complex(double.NaN, 0)], -1.0));
        Assert.Equal("noiseVariance", e.ParamName);
    }

    [Fact]
    public void AnalogScalesAreCheckedBeforeTheMessage()
    {
        Assert.Equal("modulationIndex", Assert.ThrowsAny<ArgumentException>(() => Modulation.AmModulate([double.NaN], -1.0)).ParamName);
        Assert.Equal("sampleRate", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmModulate([double.NaN], 1.0, -1.0)).ParamName);
        Assert.Equal("deviation", Assert.ThrowsAny<ArgumentException>(() => Modulation.PmModulate([double.NaN], -1.0)).ParamName);
    }

    [Fact]
    public void BitValuesAreCheckedBeforeTheBitCount()
    {
        Assert.Contains("bits must be 0 or 1", Assert.ThrowsAny<ArgumentException>(() => Modulation.Psk8Map([2])).Message, StringComparison.Ordinal);
        Assert.Contains("bits must be 0 or 1", Assert.ThrowsAny<ArgumentException>(() => Modulation.FskModulate([2, 0], 4, 8, Math.Pow(2, 60))).Message, StringComparison.Ordinal);
    }

    /// <summary>The int-seed channels check the seed where Python reads it: after the arguments the
    /// first draw needs, before the rest (ADR 0988).</summary>
    [Fact]
    public void ChannelSeedsAreCheckedWherePythonChecksThem()
    {
        Complex[] x = [Complex.One, Complex.One];
        static string? Name(Action f) => Assert.ThrowsAny<ArgumentException>(f).ParamName;
        Assert.Equal("signalPower", Name(() => Channel.Awgn(x, 10, 1, -1, -1.0)));
        Assert.Equal("seed", Name(() => Channel.Awgn(x, -1e10, 1, -1)));
        Assert.Equal("linewidthHz", Name(() => Channel.PhaseNoise(x, -1, 8, -1)));
        Assert.Equal("linewidthHz", Name(() => Channel.PhaseNoise(x, 1, double.Epsilon, -1)));
        Assert.Equal("blockLength", Name(() => Channel.RicianFading(x, 1, 0, -1)));
        Assert.Equal("seed", Name(() => Channel.RicianFading(x, double.PositiveInfinity, 1, -1)));
        Assert.Equal("numSinusoids", Name(() => Channel.DopplerFading(x, 1, 8, -1, 0)));
        Assert.Equal("seed", Name(() => Channel.DopplerFading(x, -1, 8, -1)));
        Assert.Equal("numSinusoids", Name(() => Channel.RicianDopplerFading(x, 1, 8, 1, -1, 0, 0)));
        Assert.Equal("seed", Name(() => Channel.RicianDopplerFading(x, -1, 8, 1, -1)));
        Assert.Equal("numSinusoids", Name(() => Channel.DopplerMultipath(x, [0], [1.0], 1, 8, -1, 0)));
        Assert.Equal("seed", Name(() => Channel.DopplerMultipath(x, [0], [1.0], -1, 8, -1)));
        Assert.Equal("noisePower", Name(() => Channel.ClassANoise(x, -1, 0.1, 0.1, -1)));
        Assert.Equal("halfWidth", Name(() => Channel.ClockJitter(x, 0.1, -1, 0)));
    }

    /// <summary>The amplifiers check each parameter in full, in the order of the parameters (ADR 0989).</summary>
    [Fact]
    public void AmplifiersCheckEachParameterInTurn()
    {
        Complex[] x = [Complex.One, Complex.One];
        const double nan = double.NaN;
        static string? Name(Action f) => Assert.ThrowsAny<ArgumentException>(f).ParamName;
        Assert.Equal("alphaA", Name(() => Channel.SalehAmplifier(x, 0, 1, 1, nan)));
        Assert.Equal("betaA", Name(() => Channel.SalehAmplifier(x, 1, -1, nan, 1)));
        Assert.Equal("alphaPhi", Name(() => Channel.SalehAmplifier(x, 1, 1, nan, -1)));
        Assert.Equal("gain", Name(() => Channel.RappAmplifier(x, 0, 1, nan)));
        Assert.Equal("gain", Name(() => Channel.RappAmplifier(x, 0, nan, 1)));
        Assert.Equal("saturation", Name(() => Channel.RappAmplifier(x, 1, 0, nan)));
        Assert.Equal("x1", Name(() => Channel.GhorbaniAmplifier(x, 0, 1, 1, 1, 1, 1, 1, nan)));
        Assert.Equal("x3", Name(() => Channel.GhorbaniAmplifier(x, 1, 1, -1, nan, 1, 1, 1, 1)));
        Assert.Equal("x4", Name(() => Channel.GhorbaniAmplifier(x, 1, 1, 1, nan, 1, 0, 1, 1)));
        Assert.Equal("y1", Name(() => Channel.GhorbaniAmplifier(x, 1, 1, 1, 1, nan, 0, 1, 1)));
        Assert.Equal("y3", Name(() => Channel.GhorbaniAmplifier(x, 1, 1, 1, 1, 1, 1, -1, nan)));
    }

    /// <summary>Every delay before every gain; each ppm, then each count, in full (ADR 0990).</summary>
    [Fact]
    public void MultipathClockDriftAndFitCheckInTurn()
    {
        Complex[] x = [Complex.One, Complex.One, Complex.One, Complex.One];
        static string? Name(Action f) => Assert.ThrowsAny<ArgumentException>(f).ParamName;
        Assert.Equal("delays", Name(() => Channel.Multipath(x, [0, -1], [new Complex(double.NaN, 0), Complex.One])));
        Assert.Equal("ppmStart", Name(() => Channel.ClockDrift(x, 2e5, double.NaN)));
        Assert.Equal("orders", Name(() => Channel.MemoryPolynomialFit(x, x, 0, -1)));
        Assert.Equal("orders", Name(() => Channel.MemoryPolynomialFit(x, x, 0, 1)));
        Assert.Equal("delays", Name(() => Channel.MemoryPolynomialFit(x, x, 1, 0)));
    }

    /// <summary>The scale before the value; each frequency in full, min before max (ADR 1001).</summary>
    [Fact]
    public void UnitsCheckEachArgumentInTurn()
    {
        const double nan = double.NaN;
        static string? Name(Action f) => Assert.ThrowsAny<ArgumentException>(f).ParamName;
        Assert.Equal("scale", Name(() => Units.HzToMel(nan, (MelScale)(-1))));
        Assert.Equal("scale", Name(() => Units.MelToHz(-1, (MelScale)(-1))));
        Assert.Equal("minFrequency", Name(() => Units.ErbSpace(nan, nan, 3)));
        Assert.Equal("minFrequency", Name(() => Units.ErbSpace(-1, 1, 3)));
        Assert.Equal("maxFrequency", Name(() => Units.ErbSpace(2, 1, 3)));
        Assert.Equal("maxFrequency", Name(() => Units.ErbSpace(1, double.PositiveInfinity, 3)));
        Assert.Equal("minFrequency", Name(() => Units.OctaveBands(3, 0, nan)));
        Assert.Equal("minFrequency", Name(() => Units.OctaveBands(3, nan, 1)));
        Assert.Equal("maxFrequency", Name(() => Units.OctaveBands(3, 2, 1)));
        Assert.Equal("maxFrequency", Name(() => Units.OctaveBands(3, 1, nan)));
    }
}
