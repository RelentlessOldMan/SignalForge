using Xunit;

namespace SignalForge.Tests;

/// <summary>8- and 16-FSK in the link (conventions: QPSK link, FSK; ADR 0790).</summary>
public sealed class LinkFskOrderTests
{
    [Theory]
    [InlineData("fsk8", 8, 8, 0)]
    [InlineData("fsk8", 8, 8, 7)]
    [InlineData("fsk8", 8, 11, 11)]
    [InlineData("fsk8", 8, 16, 37)]
    [InlineData("fsk16", 16, 16, 0)]
    [InlineData("fsk16", 16, 16, 7)]
    [InlineData("fsk16", 16, 19, 11)]
    [InlineData("fsk16", 16, 32, 37)]
    public void NoiselessFindsTheDelay(string modulation, int m, int sps, int delay)
    {
        QpskLinkReport r = Link.QpskLink(new QpskLinkConfig
        {
            NumSymbols = 300,
            Modulation = modulation,
            SamplesPerSymbol = sps,
            DelaySamples = delay,
        });
        Assert.Equal(delay % sps, r.TimingOffset);
        Assert.Equal(delay / sps, r.FrameStart);
        Assert.Equal(0, r.BitErrors.Errors);
        Assert.Equal(300 * (m == 8 ? 3 : 4), r.BitErrors.Compared);
        Assert.Null(r.BerTheory);
    }

    [Theory]
    [InlineData("fsk8", 20.0, 1.0, 0.0)]
    [InlineData("fsk8", -35.0, -2.5, 0.0)]
    [InlineData("fsk8", 0.0, 0.0, 60.0)]
    [InlineData("fsk8", 10.0, 3.0, -60.0)]
    [InlineData("fsk16", 20.0, 1.0, 0.0)]
    [InlineData("fsk16", -35.0, -2.5, 0.0)]
    [InlineData("fsk16", 0.0, 0.0, 60.0)]
    [InlineData("fsk16", 10.0, 3.0, -60.0)]
    public void NoiselessWithOffsetsHasNoErrors(string modulation, double df, double phase, double ppm)
    {
        QpskLinkReport r = Link.QpskLink(new QpskLinkConfig
        {
            NumSymbols = 500,
            Modulation = modulation,
            SamplesPerSymbol = 16,
            FrequencyOffsetHz = df,
            Phase = phase,
            ClockOffsetPpm = ppm,
            DelaySamples = 6,
        });
        Assert.Equal(0, r.BitErrors.Errors);
        Assert.InRange(r.FrameStart * 16 + r.TimingOffset, 6, 7);
    }

    [Theory]
    [InlineData("fsk8", 8, 5.0)]
    [InlineData("fsk16", 16, 4.0)]
    public void BerNearTheory(string modulation, int m, double eb)
    {
        QpskLinkReport r = Link.QpskLink(new QpskLinkConfig
        {
            NumSymbols = 20000,
            EbN0Db = eb,
            Modulation = modulation,
            SamplesPerSymbol = m,
            DelaySamples = 3,
            FrequencyOffsetHz = 8,
            Seed = 5,
        });
        Assert.Equal(Metrics.FskBerTheory(eb, m), r.BerTheory);
        double expected = r.BerTheory!.Value * r.BitErrors.Compared; // 8-FSK about 773, 16-FSK about 1300
        Assert.InRange(r.BitErrors.Errors, 0.8 * expected, 1.2 * expected);
        Assert.InRange(r.FrameStart * m + r.TimingOffset, 3, 4);
    }

    public static TheoryData<QpskLinkConfig> Rejected() => new()
    {
        new QpskLinkConfig { NumSymbols = 64, Modulation = "fsk8", SamplesPerSymbol = 7 },
        new QpskLinkConfig { NumSymbols = 64, Modulation = "fsk16", SamplesPerSymbol = 15 },
        new QpskLinkConfig { NumSymbols = 64, Modulation = "fsk16", SamplesPerSymbol = 16, CarrierLoopGains = [0.05, 0.001] },
        new QpskLinkConfig { NumSymbols = 64, Modulation = "fsk8", SamplesPerSymbol = 8, EqualizerTaps = 3 },
        new QpskLinkConfig { NumSymbols = 64, Modulation = "fsk32", SamplesPerSymbol = 32 },
        new QpskLinkConfig { NumSymbols = 64, Modulation = "FSK8", SamplesPerSymbol = 8 },
    };

    [Theory]
    [MemberData(nameof(Rejected))]
    public void Rejects(QpskLinkConfig config) =>
        Assert.ThrowsAny<ArgumentException>(() => Link.QpskLink(config));

    [Fact]
    public void UnknownModulationListsTheNewOrders()
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Link.QpskLink(new QpskLinkConfig { NumSymbols = 64, Modulation = "bpsk" }));
        Assert.Contains("\"fsk16\"", e.Message);
        Assert.Contains("\"fsk8\"", e.Message);
    }
}
