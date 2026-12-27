using Xunit;

namespace SignalForge.Tests;

/// <summary>QpskLink checks each field in full, in the order the config declares them, before
/// the rules across fields, and every error names its field (ADR 1006). The Python tests use
/// the same tables (test_link_check_order.py).</summary>
public class LinkCheckOrderTests
{
    // one bad value for each field, in the order QpskLink checks them
    private static readonly (string Name, Func<QpskLinkConfig, QpskLinkConfig> Bad)[] BadFields =
    [
        ("NumSymbols", c => c with { NumSymbols = 1 }),
        ("EbN0Db", c => c with { EbN0Db = double.NaN }),
        ("SymbolRate", c => c with { SymbolRate = 0 }),
        ("SamplesPerSymbol", c => c with { SamplesPerSymbol = 1 }),
        ("Rolloff", c => c with { Rolloff = 1.5 }),
        ("SpanSymbols", c => c with { SpanSymbols = 3 }),
        ("DelaySamples", c => c with { DelaySamples = -1 }),
        ("FrequencyOffsetHz", c => c with { FrequencyOffsetHz = double.NaN }),
        ("Phase", c => c with { Phase = double.PositiveInfinity }),
        ("PreambleSymbols", c => c with { PreambleSymbols = 0 }),
        ("PhaseBlockSymbols", c => c with { PhaseBlockSymbols = 0 }),
        ("PrbsOrder", c => c with { PrbsOrder = 8 }),
        ("Seed", c => c with { Seed = -1 }),
        ("Modulation", c => c with { Modulation = "bpsk" }),
        ("PhaseNoiseLinewidthHz", c => c with { PhaseNoiseLinewidthHz = -1 }),
        ("ClockOffsetPpm", c => c with { ClockOffsetPpm = 2e5 }),
        ("TimingLoopGains", c => c with { TimingLoopGains = [-1.0, 0.0] }),
        ("CarrierLoopGains", c => c with { CarrierLoopGains = [0.0, -1.0] }),
        ("OfdmNfft", c => c with { OfdmNfft = 1 }),
        ("OfdmCpLen", c => c with { OfdmCpLen = 0 }),
        ("OfdmSubcarriers", c => c with { OfdmSubcarriers = [1, 1] }),
        ("MultipathDelays", c => c with { MultipathDelays = [-1] }),
        ("MultipathGains", c => c with { MultipathGains = [[double.NaN, 0.0]] }),
        ("EqualizerTaps", c => c with { EqualizerTaps = 0 }),
        ("EqualizerStep", c => c with { EqualizerStep = 3 }),
        ("EqualizerFeedback", c => c with { EqualizerFeedback = -1 }),
        ("EqualizerStart", c => c with { EqualizerStart = "zero" }),
        ("EqualizerLoopGains", c => c with { EqualizerLoopGains = [-1.0, 0.0] }),
        ("PilotInterval", c => c with { PilotInterval = 0 }),
        ("EqualizerForgetting", c => c with { EqualizerForgetting = 0 }),
    ];

    // configs that pass every field check but break a rule across fields, or one the run finds,
    // with the fields each sets
    private static readonly (string[] Fields, Func<QpskLinkConfig, QpskLinkConfig> Rule)[] Across =
    [
        (["EqualizerFeedback"], c => c with { EqualizerFeedback = 1 }),
        (["EqualizerStart"], c => c with { EqualizerStart = "least_squares" }),
        (["EqualizerLoopGains"], c => c with { EqualizerLoopGains = [0.1, 0.0] }),
        (["PilotInterval"], c => c with { PilotInterval = 4 }),
        (["EqualizerForgetting"], c => c with { EqualizerForgetting = 0.99 }),
        (["EqualizerTaps", "EqualizerStart", "PreambleSymbols"], c => c with { EqualizerTaps = 3, EqualizerStart = "least_squares", PreambleSymbols = 2 }),
        (["EqualizerTaps", "Modulation"], c => c with { EqualizerTaps = 3, Modulation = "fsk2" }),
        (["EqualizerTaps", "SamplesPerSymbol"], c => c with { EqualizerTaps = 3, SamplesPerSymbol = 5 }),
        (["EqualizerTaps", "PreambleSymbols"], c => c with { EqualizerTaps = 3, PreambleSymbols = 64 }),
        (["EqualizerTaps", "TimingLoopGains"], c => c with { EqualizerTaps = 3, TimingLoopGains = [0.1, 0.0] }),
        (["MultipathDelays", "MultipathGains"], c => c with { MultipathDelays = [0], MultipathGains = [[1.0, 0.0]] }),
        (["MultipathDelays", "MultipathGains"], c => c with { MultipathDelays = [0, 1], MultipathGains = [[1.0, 0.0]] }),
        (["Modulation", "SamplesPerSymbol"], c => c with { Modulation = "fsk4", SamplesPerSymbol = 2 }),
        (["Modulation", "TimingLoopGains"], c => c with { Modulation = "fsk2", TimingLoopGains = [0.1, 0.0] }),
        (["Modulation", "CarrierLoopGains"], c => c with { Modulation = "fsk2", CarrierLoopGains = [0.1, 0.0] }),
        (["Modulation"], c => c with { Modulation = "ofdm" }),
        (["SymbolRate"], c => c with { SymbolRate = 1e308 }),
        (["SymbolRate", "PhaseNoiseLinewidthHz"], c => c with { SymbolRate = 1e-308, PhaseNoiseLinewidthHz = 1e300 }),
        (["NumSymbols", "ClockOffsetPpm"], c => c with { NumSymbols = 1000, ClockOffsetPpm = 1e5 }),
        (["EbN0Db"], c => c with { EbN0Db = -1e308 }),
    ];

    // what each modulation's chain needs besides the defaults
    private static readonly Func<QpskLinkConfig, QpskLinkConfig>[] Chains =
    [
        c => c,
        c => c with { Modulation = "fsk2" },
        c => c with { Modulation = "ofdm", OfdmNfft = 8, OfdmCpLen = 2, OfdmSubcarriers = [1, 2] },
    ];

    // what the channel cannot hold, and the field named
    private static readonly (string Name, Func<QpskLinkConfig, QpskLinkConfig> Bad)[] Unheld =
    [
        ("SymbolRate", c => c with { SymbolRate = 1e308 }),
        ("PhaseNoiseLinewidthHz", c => c with { SymbolRate = 1e-308, PhaseNoiseLinewidthHz = 1e300 }),
        ("EbN0Db", c => c with { EbN0Db = -1e308 }),
    ];

    private static readonly QpskLinkConfig Base = new() { NumSymbols = 64 };

    private static string Error(QpskLinkConfig c)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Link.QpskLink(c));
        Assert.Equal("config", e.ParamName);
        return e.Message;
    }

    /// <summary>Each field's index in the table.</summary>
    public static TheoryData<int> Fields => [.. Enumerable.Range(0, BadFields.Length)];

    /// <summary>Each rule's index in the table.</summary>
    public static TheoryData<int> Rules => [.. Enumerable.Range(0, Across.Length)];

    /// <summary>Each chain with each value the channel cannot hold.</summary>
    public static TheoryData<int, int> ChainsAndUnheld
    {
        get
        {
            var d = new TheoryData<int, int>();
            for (int i = 0; i < Chains.Length; i++)
                for (int j = 0; j < Unheld.Length; j++)
                    d.Add(i, j);
            return d;
        }
    }

    /// <summary>Every pair of fields, the earlier first.</summary>
    public static TheoryData<int, int> Pairs
    {
        get
        {
            var d = new TheoryData<int, int>();
            for (int i = 0; i < BadFields.Length; i++)
                for (int j = i + 1; j < BadFields.Length; j++)
                    d.Add(i, j);
            return d;
        }
    }

    [Theory]
    [MemberData(nameof(Fields))]
    public void EachBadFieldIsNamed(int i) =>
        Assert.StartsWith(BadFields[i].Name + " ", Error(BadFields[i].Bad(Base)), StringComparison.Ordinal);

    [Theory]
    [MemberData(nameof(Pairs))]
    public void TheFirstBadFieldIsNamed(int i, int j) =>
        Assert.StartsWith(BadFields[i].Name + " ", Error(BadFields[i].Bad(BadFields[j].Bad(Base))), StringComparison.Ordinal);

    [Fact]
    public void APilotAtEverySymbolIsNamed()
    {
        // every data symbol a pilot would leave none to compare (ADR 1008)
        var pilots = Base with { EqualizerTaps = 3, EqualizerLoopGains = [0.1, 0.0] };
        Assert.StartsWith("PilotInterval must be at least 2 ", Error(pilots with { PilotInterval = 1 }), StringComparison.Ordinal);
        // 32 data symbols after the preamble, 16 of them pilots
        Assert.Equal(2 * (32 - 16), Link.QpskLink(pilots with { PilotInterval = 2 }).BitErrors.Compared);
    }

    [Theory]
    [MemberData(nameof(ChainsAndUnheld))]
    public void WhatTheChannelCannotHoldIsNamed(int i, int j) =>
        Assert.StartsWith(Unheld[j].Name + " ", Error(Unheld[j].Bad(Chains[i](Base))), StringComparison.Ordinal);

    [Theory]
    [MemberData(nameof(Rules))]
    public void EveryFieldIsCheckedBeforeTheRulesAcrossFields(int k)
    {
        var (fields, rule) = Across[k];
        Error(rule(Base));
        foreach (var (name, bad) in BadFields)
            if (!fields.Contains(name))
                Assert.StartsWith(name + " ", Error(bad(rule(Base))), StringComparison.Ordinal);
    }

    [Fact]
    public void UnpairedMultipathListsAreNamed()
    {
        const string Unpaired = "MultipathDelays and MultipathGains must both be null or lists of equal length";
        Assert.StartsWith(Unpaired, Error(Base with { EqualizerTaps = 3, MultipathDelays = [0, 1], MultipathGains = [[1.0, 0.0]] }), StringComparison.Ordinal);
        Assert.StartsWith(Unpaired, Error(Base with { EqualizerTaps = 3, MultipathDelays = [0] }), StringComparison.Ordinal);
        Assert.StartsWith(Unpaired, Error(Base with { EqualizerTaps = 3, MultipathGains = [[1.0, 0.0]] }), StringComparison.Ordinal);
    }

    [Fact]
    public void AnEmptyListIsNamed()
    {
        Assert.StartsWith("MultipathDelays ", Error(Base with { MultipathDelays = [], MultipathGains = [] }), StringComparison.Ordinal);
        Assert.StartsWith("MultipathGains ", Error(Base with { MultipathDelays = [0], MultipathGains = [] }), StringComparison.Ordinal);
        Assert.StartsWith("OfdmSubcarriers ", Error(Base with { Modulation = "ofdm", OfdmSubcarriers = [] }), StringComparison.Ordinal);
    }
}
