using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Modulation checks its arguments in the same order in both languages, so a call with two bad
/// arguments names the same one: the scalars before the samples, a bit's value before the bit count
/// (ADR 0985).</summary>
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
}
