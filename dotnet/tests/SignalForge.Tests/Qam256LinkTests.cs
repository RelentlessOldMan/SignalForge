using Xunit;

namespace SignalForge.Tests;

/// <summary>256-QAM in the link (conventions: QPSK link; ADR 0789).</summary>
public sealed class Qam256LinkTests
{
    // an echo of 0.7 one symbol late (LinkDfeTests' 0.9 is too strong for the impulse start here)
    private static readonly int[] Delays = [0, 4];
    private static readonly double[][] Gains = [[1, 0], [0.7, 0]];

    [Theory]
    [InlineData(25.0, -2.2, 5)]
    [InlineData(-30.0, 0.7, 2)]
    [InlineData(0.0, 0.0, 0)]
    public void NoiselessHasNoErrors(double df, double phase, int delay)
    {
        // 2000 symbols: the fourth powers' self-noise must average out before 256-QAM's outer
        // points, 0.047 rad from their edges, decide right
        QpskLinkReport r = Link.QpskLink(new QpskLinkConfig
        {
            NumSymbols = 2000,
            Modulation = "qam256",
            FrequencyOffsetHz = df,
            Phase = phase,
            DelaySamples = delay,
        });
        Assert.Equal(16000, r.BitErrors.Compared);
        Assert.Equal(0, r.BitErrors.Errors);
        Assert.True(r.Evm!.Rms < 0.025);
    }

    [Fact]
    public void AShortFrameNeedsTheCarrierLoop()
    {
        // over 400 symbols the blind block phases leave a frequency error that turns the outer points
        // past their edges; the decision-directed loop takes it out
        var cfg = new QpskLinkConfig { NumSymbols = 400, Modulation = "qam256", FrequencyOffsetHz = 25, Phase = -2.2, DelaySamples = 5 };
        Assert.True(Link.QpskLink(cfg).BitErrors.Errors > 20);
        var (kp, ki) = Sync.PiLoopGains(0.01, 1 / Math.Sqrt(2), 1.0);
        Assert.Equal(0, Link.QpskLink(cfg with { CarrierLoopGains = [kp, ki] }).BitErrors.Errors);
    }

    [Fact]
    public void CoarseFrequencyRangeIsRsOver8()
    {
        // the fourth power aliases beyond Rs/8 = 125 Hz at 1000 Bd: 140 Hz reads as 140 − 250; well
        // inside it, 60 Hz is clean (the offset before the matched filter costs 256-QAM from 80 Hz)
        var cfg = new QpskLinkConfig { NumSymbols = 2000, Modulation = "qam256", FrequencyOffsetHz = 140 };
        Assert.True(Link.QpskLink(cfg).BitErrors.Rate > 0.1);
        Assert.Equal(0, Link.QpskLink(cfg with { FrequencyOffsetHz = 60 }).BitErrors.Errors);
        // 70 Hz is past Rs/16, where an eighth power would alias, but inside the fourth power's range
        Assert.True(Link.QpskLink(cfg with { FrequencyOffsetHz = 70 }).BitErrors.Rate < 0.001);
    }

    [Fact]
    public void BerNearTheory()
    {
        QpskLinkReport r = Link.QpskLink(new QpskLinkConfig
        {
            NumSymbols = 20000,
            EbN0Db = 19,
            Modulation = "qam256",
            FrequencyOffsetHz = -12,
            Phase = 0.6,
            DelaySamples = 3,
            PreambleSymbols = 64,
            Seed = 8,
        });
        Assert.Equal(Metrics.Qam256BerTheory(19), r.BerTheory);
        double expected = r.BerTheory!.Value * r.BitErrors.Compared; // about 234
        Assert.InRange(r.BitErrors.Errors, 0.8 * expected, 1.4 * expected);
        Assert.InRange(r.FrequencyOffsetHz!.Value, -12.05, -11.95);
    }

    [Fact]
    public void CarrierLoop()
    {
        var (kp, ki) = Sync.PiLoopGains(0.002, 1 / Math.Sqrt(2), 1.0);
        QpskLinkReport r = Link.QpskLink(new QpskLinkConfig
        {
            NumSymbols = 4000,
            EbN0Db = 26,
            Modulation = "qam256",
            FrequencyOffsetHz = -12,
            Phase = 1.0,
            CarrierLoopGains = [kp, ki],
            Seed = 2,
        });
        Assert.True(r.BitErrors.Errors <= 3, $"errors {r.BitErrors.Errors}");
    }

    [Fact]
    public void TheLoopDecides256Qam()
    {
        // without noise the right decisions leave the loop only the pulse's own small ISI (EVM 0.0073);
        // a 64-QAM decision would jitter the phase (0.0125)
        var (kp, ki) = Sync.PiLoopGains(0.01, 1 / Math.Sqrt(2), 1.0);
        QpskLinkReport r = Link.QpskLink(new QpskLinkConfig
        {
            NumSymbols = 4000,
            Modulation = "qam256",
            FrequencyOffsetHz = -12,
            Phase = 1.0,
            CarrierLoopGains = [kp, ki],
        });
        Assert.Equal(0, r.BitErrors.Errors);
        Assert.True(r.Evm!.Rms < 0.009, $"EVM {r.Evm.Rms}");
    }

    [Fact]
    public void ThePreambleResolvesThePiOver2Ambiguity()
    {
        // every phase a multiple of π/2 apart gives the same block phases; the preamble picks one
        for (int k = -4; k <= 4; k++)
        {
            QpskLinkReport r = Link.QpskLink(new QpskLinkConfig { NumSymbols = 2000, Modulation = "qam256", Phase = 0.05 + k * Math.PI / 2 });
            Assert.Equal(0, r.BitErrors.Errors);
        }
    }

    private static QpskLinkConfig Dfe() => new()
    {
        Modulation = "qam256",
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
        Assert.True(r.Evm!.Rms < 0.025);
    }

    [Fact]
    public void TheLinearEqualizerCannotSpanTheEcho() =>
        Assert.True(Link.QpskLink(Dfe() with { EqualizerFeedback = 0 }).BitErrors.Errors > 0);

    [Fact]
    public void DependsOnlyOnOffsetOverRate()
    {
        // as LinkModulationTests' test for the other modulations: rate and offset times 2^-1062
        double s = Math.ScaleB(1, -1062);
        var cfg = new QpskLinkConfig { NumSymbols = 1024, Modulation = "qam256", DelaySamples = 37, FrequencyOffsetHz = 0.25, Phase = 1.1 };
        var b = Link.QpskLink(cfg);
        var r = Link.QpskLink(cfg with { FrequencyOffsetHz = 0.25 * s, SymbolRate = cfg.SymbolRate * s });
        Assert.Equal(b.FrequencyOffsetHz!.Value * s, r.FrequencyOffsetHz!.Value);
        Assert.True(Math.Abs(r.PhaseOffset!.Value - b.PhaseOffset!.Value) < 1e-12, $"{r.PhaseOffset} vs {b.PhaseOffset}");
        Assert.Equal(b.BitErrors, r.BitErrors);
    }

    [Theory]
    [InlineData("qam128")]
    [InlineData("QAM256")]
    [InlineData("256qam")]
    public void BadModulationNames(string bad) =>
        Assert.ThrowsAny<ArgumentException>(() => Link.QpskLink(new QpskLinkConfig { NumSymbols = 100, Modulation = bad }));
}
