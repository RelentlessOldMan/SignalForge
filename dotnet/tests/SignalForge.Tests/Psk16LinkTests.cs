using Xunit;

namespace SignalForge.Tests;

/// <summary>16-PSK in the link (conventions: QPSK link; ADR 0786).</summary>
public sealed class Psk16LinkTests
{
    // an echo of 0.9 one symbol late, as in LinkDfeTests
    private static readonly int[] Delays = [0, 4];
    private static readonly double[][] Gains = [[1, 0], [0.9, 0]];

    [Theory]
    [InlineData(25.0, -2.2, 5)]
    [InlineData(-30.0, 0.7, 2)]
    [InlineData(0.0, 0.0, 0)]
    public void NoiselessHasNoErrors(double df, double phase, int delay)
    {
        QpskLinkReport r = Link.QpskLink(new QpskLinkConfig
        {
            NumSymbols = 400,
            Modulation = "psk16",
            FrequencyOffsetHz = df,
            Phase = phase,
            DelaySamples = delay,
        });
        Assert.Equal(1600, r.BitErrors.Compared);
        Assert.Equal(0, r.BitErrors.Errors);
        Assert.True(r.Evm!.Rms < 0.01);
    }

    [Fact]
    public void CoarseFrequencyRangeIsRsOver32()
    {
        // the sixteenth power aliases beyond Rs/32 = 31.25 Hz at 1000 Bd: 40 Hz reads as 40 − 62.5
        var cfg = new QpskLinkConfig { NumSymbols = 400, Modulation = "psk16", FrequencyOffsetHz = 40 };
        Assert.True(Link.QpskLink(cfg).BitErrors.Rate > 0.1);
        Assert.Equal(0, Link.QpskLink(cfg with { Modulation = "psk8" }).BitErrors.Errors);
    }

    [Fact]
    public void BerNearTheory()
    {
        QpskLinkReport r = Link.QpskLink(new QpskLinkConfig
        {
            NumSymbols = 20000,
            EbN0Db = 14,
            Modulation = "psk16",
            FrequencyOffsetHz = -12,
            Phase = 0.6,
            DelaySamples = 3,
            PreambleSymbols = 64,
            Seed = 8,
        });
        Assert.Equal(Metrics.Psk16BerTheory(14), r.BerTheory);
        double expected = r.BerTheory!.Value * r.BitErrors.Compared; // about 114
        Assert.InRange(r.BitErrors.Errors, 0.7 * expected, 1.4 * expected);
        Assert.InRange(r.FrequencyOffsetHz!.Value, -12.05, -11.95);
    }

    [Fact]
    public void CarrierLoop()
    {
        var (kp, ki) = Sync.PiLoopGains(0.005, 1 / Math.Sqrt(2), 1.0);
        QpskLinkReport r = Link.QpskLink(new QpskLinkConfig
        {
            NumSymbols = 4000,
            EbN0Db = 20,
            Modulation = "psk16",
            FrequencyOffsetHz = -12,
            Phase = 1.0,
            CarrierLoopGains = [kp, ki],
            Seed = 2,
        });
        Assert.True(r.BitErrors.Errors <= 3, $"errors {r.BitErrors.Errors}");
    }

    [Fact]
    public void ThePreambleResolvesThePiOver8Ambiguity()
    {
        // every phase a multiple of π/8 apart gives the same block phases; the preamble picks one
        for (int k = -8; k <= 8; k += 3)
        {
            QpskLinkReport r = Link.QpskLink(new QpskLinkConfig { NumSymbols = 300, Modulation = "psk16", Phase = 0.05 + k * Math.PI / 8 });
            Assert.Equal(0, r.BitErrors.Errors);
        }
    }

    private static QpskLinkConfig Dfe() => new()
    {
        Modulation = "psk16",
        NumSymbols = 4000,
        PreambleSymbols = 1000,
        DelaySamples = 3,
        FrequencyOffsetHz = 5,
        Phase = 0.7,
        EqualizerTaps = 11,
        EqualizerFeedback = 2,
        MultipathDelays = Delays,
        MultipathGains = Gains,
    };

    [Fact]
    public void NoiselessEchoIsRecoveredWithFeedback()
    {
        QpskLinkReport r = Link.QpskLink(Dfe());
        Assert.Equal(0, r.BitErrors.Errors);
        Assert.True(r.Evm!.Rms < 0.08);
    }

    [Fact]
    public void TheLinearEqualizerCannotSpanTheEcho() =>
        Assert.True(Link.QpskLink(Dfe() with { EqualizerFeedback = 0 }).BitErrors.Errors > 0);

    [Fact]
    public void DependsOnlyOnOffsetOverRate()
    {
        // as LinkModulationTests' test for the other modulations: rate and offset times 2^-1062
        double s = Math.ScaleB(1, -1062);
        var cfg = new QpskLinkConfig { NumSymbols = 1024, Modulation = "psk16", DelaySamples = 37, FrequencyOffsetHz = 0.25, Phase = 1.1 };
        var b = Link.QpskLink(cfg);
        var r = Link.QpskLink(cfg with { FrequencyOffsetHz = 0.25 * s, SymbolRate = cfg.SymbolRate * s });
        Assert.Equal(b.FrequencyOffsetHz!.Value * s, r.FrequencyOffsetHz!.Value);
        Assert.True(Math.Abs(r.PhaseOffset!.Value - b.PhaseOffset!.Value) < 1e-12, $"{r.PhaseOffset} vs {b.PhaseOffset}");
        Assert.Equal(b.BitErrors, r.BitErrors);
    }

    [Theory]
    [InlineData("psk32")]
    [InlineData("PSK16")]
    [InlineData("16psk")]
    public void BadModulationNames(string bad) =>
        Assert.ThrowsAny<ArgumentException>(() => Link.QpskLink(new QpskLinkConfig { NumSymbols = 100, Modulation = bad }));
}
