using Xunit;

namespace SignalForge.Tests;

/// <summary>SigMF errors from the shared JSON helpers name the public method's parameter (ADR 0859).</summary>
public sealed class SigmfNameTests : IDisposable
{
    private readonly string _dir = Directory.CreateTempSubdirectory("signalforge-").FullName;

    public void Dispose() => Directory.Delete(_dir, true);

    private string P(string name) => Path.Combine(_dir, name);

    private static Signal<double> With(string key, object? value, string? units = null) =>
        new([1.0, 2.0], 8, units: units, metadata: new Dictionary<string, object?> { [key] = value });

    private static object Nested(int levels)
    {
        object v = 1L;
        for (int i = 0; i < levels; i++)
            v = new List<object?> { v };
        return v;
    }

    /// <summary>Signals each of which a writer rejects in a helper.</summary>
    public static TheoryData<string> BadSignals() =>
    [
        "annotations not a list",
        "annotation not an object",
        "annotation start negative",
        "annotation count not an integer",
        "annotations unsorted",
        "annotation field not finite",
        "nested too deep",
        "integer too big",
        "not finite",
        "key not a string",
        "not JSON data",
        "extension value not JSON data",
        "lone surrogate in units",
        "lone surrogate in a value",
        "lone surrogate in a key",
        "lone surrogate in an extension key",
        "lone surrogate in a nested key",
        "reserved key",
    ];

    private static Signal<double> Bad(string which) => which switch
    {
        "annotations not a list" => With("core:annotations", "x"),
        "annotation not an object" => With("core:annotations", new List<object?> { 1L }),
        "annotation start negative" => With("core:annotations",
            new List<object?> { new Dictionary<string, object?> { ["core:sample_start"] = -1L } }),
        "annotation count not an integer" => With("core:annotations",
            new List<object?> { new Dictionary<string, object?> { ["core:sample_start"] = 0L, ["core:sample_count"] = 1.5 } }),
        "annotations unsorted" => With("core:annotations", new List<object?>
        {
            new Dictionary<string, object?> { ["core:sample_start"] = 1L },
            new Dictionary<string, object?> { ["core:sample_start"] = 0L },
        }),
        "annotation field not finite" => With("core:annotations",
            new List<object?> { new Dictionary<string, object?> { ["core:sample_start"] = 0L, ["x:level"] = double.NaN } }),
        "nested too deep" => With("deep", Nested(SignalFiles.MaxDepth)),
        "integer too big" => With("big", ulong.MaxValue),
        "not finite" => With("x", double.NaN),
        "key not a string" => With("map", new Dictionary<int, object?> { [1] = 2L }),
        "not JSON data" => With("odd", new object()),
        "extension value not JSON data" => With("x:odd", new object()),
        "lone surrogate in units" => new([1.0, 2.0], 8, units: "\ud800"),
        "lone surrogate in a value" => With("s", "\ud800"),
        "lone surrogate in a key" => With("\ud800", 1L),
        "lone surrogate in an extension key" => With("x:\ud800", 1L),
        "lone surrogate in a nested key" => With("map", new Dictionary<string, object?> { ["\ud800"] = 1L }),
        _ => With("core:datatype", "ri8"),
    };

    [Theory]
    [MemberData(nameof(BadSignals))]
    public void WritersNameTheirSignals(string which)
    {
        // ADR 0859: the shared JSON helpers threw with no parameter name, and a reserved key named signal for every writer
        Assert.Equal("signal", Assert.ThrowsAny<ArgumentException>(() => SignalFiles.WriteSigmf(P("a"), Bad(which))).ParamName);
        Assert.Equal("channels", Assert.ThrowsAny<ArgumentException>(
            () => SignalFiles.WriteSigmfChannels(P("b"), [Bad(which)])).ParamName);
        Assert.Equal("segments", Assert.ThrowsAny<ArgumentException>(
            () => SignalFiles.WriteSigmfCaptures(P("c"), [Bad(which)])).ParamName);
    }

    /// <summary>Recordings each of which a reader rejects in a helper: the global object's JSON, then the captures and
    /// annotations arrays.</summary>
    public static TheoryData<string, string, string> BadRecordings() => new()
    {
        { "top not an object", "[]", "" },
        { "global not an object", "{\"global\": 1}", "" },
        { "sample rate not a number", Meta("\"core:sample_rate\": \"8\""), "" },
        { "metadata not an object", Meta("\"core:sample_rate\": 8, \"signalforge:metadata\": []"), "" },
        { "time origin not a number", Meta("\"core:sample_rate\": 8, \"signalforge:time_origin\": null"), "" },
        { "impedance not a number", Meta("\"core:sample_rate\": 8, \"signalforge:impedance\": \"50\""), "" },
        { "capture not an object", Meta("\"core:sample_rate\": 8", "[1]"), "" },
        { "frequency not a number", Meta("\"core:sample_rate\": 8", "[{\"core:sample_start\": 0, \"core:frequency\": true}]"), "" },
        { "annotations not an array", Meta("\"core:sample_rate\": 8", "[]", "{}"), "" },
        { "annotation start negative", Meta("\"core:sample_rate\": 8", "[]", "[{\"core:sample_start\": -1}]"), "" },
        { "lone surrogate", Meta("\"core:sample_rate\": 8, \"x\": \"\\ud800\""), "" },
        { "first capture not at 0", Meta("\"core:sample_rate\": 8", "[{\"core:sample_start\": 1}]"), "captures" },
        { "captures out of order", Meta("\"core:sample_rate\": 8", "[{\"core:sample_start\": 0}, {\"core:sample_start\": 0}]"), "captures" },
        { "capture past the end", Meta("\"core:sample_rate\": 8", "[{\"core:sample_start\": 0}, {\"core:sample_start\": 7}]"), "captures" },
    };

    private static string Meta(string global, string captures = "[]", string annotations = "[]") =>
        "{\"global\": {\"core:datatype\": \"ri16_le\", \"core:version\": \"1.0.0\", " + global +
        "}, \"captures\": " + captures + ", \"annotations\": " + annotations + "}";

    [Theory]
    [MemberData(nameof(BadRecordings))]
    public void ReadersNameThePath(string which, string meta, string only)
    {
        // ADR 0859: the shared JSON helpers and the capture split threw with no parameter name
        string path = P(which.Replace(' ', '_'));
        File.WriteAllText(path + ".sigmf-meta", meta);
        File.WriteAllBytes(path + ".sigmf-data", [1, 0, 2, 0, 3, 0, 4, 0, 5, 0, 6, 0]);
        Assert.Equal("path", Assert.ThrowsAny<ArgumentException>(() => SignalFiles.ReadSigmfCaptures<double>(path)).ParamName);
        if (only != "captures")
        {
            Assert.Equal("path", Assert.ThrowsAny<ArgumentException>(() => SignalFiles.ReadSigmf<double>(path)).ParamName);
            Assert.Equal("path", Assert.ThrowsAny<ArgumentException>(() => SignalFiles.ReadSigmfChannels<double>(path)).ParamName);
        }
    }
}
