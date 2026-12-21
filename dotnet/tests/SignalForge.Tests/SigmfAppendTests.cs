using System.Buffers.Binary;
using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Appending to a SigMF recording (conventions: Signal files, SigMF, Appending; ADR 0960).</summary>
public sealed class SigmfAppendTests : IDisposable
{
    private readonly string _dir = Directory.CreateTempSubdirectory("sfsigmfappend").FullName;

    public void Dispose() => Directory.Delete(_dir, true);

    private string PathOf(string name) => Path.Combine(_dir, name);

    private static (byte[] Meta, byte[] Data) FilesOf(string b) =>
        (File.ReadAllBytes(b + ".sigmf-meta"), File.ReadAllBytes(b + ".sigmf-data"));

    private static void AssertSame((byte[] Meta, byte[] Data) x, (byte[] Meta, byte[] Data) y)
    {
        Assert.Equal(x.Meta, y.Meta);
        Assert.Equal(x.Data, y.Data);
    }

    private static Dictionary<string, object?> Md() => new()
    {
        ["core:author"] = "someone",
        ["core:annotations"] = new List<object?> { new Dictionary<string, object?> { ["core:sample_start"] = 1L } },
    };

    private static Signal<T>[] Chans<T>(int n, int nch, int seed, bool withMeta = false) where T : struct
    {
        var rng = new Random(seed);
        return [.. Enumerable.Range(0, nch).Select(_ =>
        {
            T[] x = new T[n];
            for (int k = 0; k < n; k++)
                x[k] = typeof(T) == typeof(Complex)
                    ? (T)(object)new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5)
                    : (T)(object)(rng.NextDouble() - 0.5);
            return withMeta
                ? new Signal<T>(x, 1000.0, 2e6, 2.5, "V", 50.0, Md())
                : new Signal<T>(x, 1000.0, 2e6);
        })];
    }

    private void AppendGivesOneWrite<T>(string datatype, int nch) where T : struct
    {
        string a = PathOf("a"), w = PathOf("w");
        var first = Chans<T>(3, nch, 1, true);
        var b = Chans<T>(4, nch, 2);
        var c = Chans<T>(5, nch, 3);
        SignalFiles.WriteSigmfChannels(a, first, datatype);
        SignalFiles.AppendSigmf(a, b);
        SignalFiles.AppendSigmf(a + ".sigmf-data", Chans<T>(0, nch, 4));
        if (nch == 1)
            SignalFiles.AppendSigmf(a + ".sigmf-meta", c[0]);
        else
            SignalFiles.AppendSigmf(a + ".sigmf-meta", c);
        var joined = Enumerable.Range(0, nch).Select(k => new Signal<T>(
            [.. first[k].Samples, .. b[k].Samples, .. c[k].Samples], 1000.0, 2e6, 2.5, "V", 50.0, Md())).ToArray();
        SignalFiles.WriteSigmfChannels(w, joined, datatype);
        AssertSame(FilesOf(w), FilesOf(a));
    }

    [Theory]
    [InlineData("cf32_le", 1)]
    [InlineData("cf64_be", 2)]
    [InlineData("cu8", 2)]
    public void ComplexAppendGivesTheFilesOfOneWrite(string datatype, int nch) => AppendGivesOneWrite<Complex>(datatype, nch);

    [Theory]
    [InlineData("ri16_le", 3)]
    [InlineData("rf64_be", 1)]
    [InlineData("ri32_be", 1)]
    public void RealAppendGivesTheFilesOfOneWrite(string datatype, int nch) => AppendGivesOneWrite<double>(datatype, nch);

    private static void Recording(string b, string global, byte[] data, string top = "")
    {
        File.WriteAllText(b + ".sigmf-meta", $"{{\"global\": {{\"core:version\": \"1.0.0\", {global}}}{top}}}");
        File.WriteAllBytes(b + ".sigmf-data", data);
    }

    [Fact]
    public void AnotherWritersRecording()
    {
        string b = PathOf("x");
        Recording(b, "\"core:datatype\": \"ri8\", \"core:sample_rate\": 4", [1, 2]);
        byte[] meta = File.ReadAllBytes(b + ".sigmf-meta");
        SignalFiles.AppendSigmf(b, new Signal<double>([0.5, -1.0, 127 / 128.0], 4.0));
        AssertSame((meta, [1, 2, 0x40, 0x80, 0x7F]), FilesOf(b));
    }

    [Fact]
    public void SamplesJoinTheLastCapture()
    {
        string b = PathOf("x");
        Recording(b, "\"core:datatype\": \"rf32_le\", \"core:sample_rate\": 10", new byte[12],
            ", \"captures\": [{\"core:sample_start\": 0, \"core:frequency\": 5}, {\"core:sample_start\": 2, \"core:frequency\": 5}]");
        SignalFiles.AppendSigmf(b, new Signal<double>([0.25, 0.5], 10.0, 5.0));
        var segs = SignalFiles.ReadSigmfCaptures<double>(b);
        Assert.Equal([2, 3], segs.Select(s => s.Length));
        Assert.Equal([0.0, 0.25, 0.5], segs[1].Samples.ToArray());
    }

    [Fact]
    public void TimeOriginAndMetadataStay()
    {
        string b = PathOf("x");
        SignalFiles.WriteSigmfChannels(b, Chans<double>(4, 2, 5, true), "rf32_le");
        SignalFiles.AppendSigmf(b, [.. Chans<double>(3, 2, 6).Select(s =>
            new Signal<double>(s.Samples, 1000.0, 2e6, -7.0, "A", null, new Dictionary<string, object?> { ["k"] = 1L }))]);
        var got = SignalFiles.ReadSigmfChannels<double>(b);
        Assert.Equal(7, got[0].Length);
        Assert.Equal(2.5, got[0].TimeOrigin);
        Assert.Equal("V", got[0].Units);
        Assert.False(got[0].Metadata.ContainsKey("k"));
    }

    [Fact]
    public void Sha512OnlyInGlobal()
    {
        // A core:sha512 key inside signalforge:metadata is the user's data, not the recording's hash.
        string b = PathOf("x");
        Recording(b, "\"core:datatype\": \"ri8\", \"core:sample_rate\": 4, \"signalforge:metadata\": {\"core:sha512\": \"abc\"}", [1]);
        SignalFiles.AppendSigmf(b, new Signal<double>([0.5], 4.0));
        Assert.Equal([1, 0x40], FilesOf(b).Data);
    }

    [Fact]
    public void StructLayout()
    {
        string b = PathOf("x");
        Recording(b, "\"core:datatype\": \"rf32_be\", \"core:sample_rate\": 8, \"core:num_channels\": 2", []);
        SignalFiles.AppendSigmf(b, [new Signal<double>([0.5, 2.0], 8.0), new Signal<double>([-1.0, 1e39], 8.0)]);
        byte[] want = new byte[16];
        float[] v = [0.5f, -1f, 2f, float.PositiveInfinity];
        for (int i = 0; i < 4; i++)
            BinaryPrimitives.WriteSingleBigEndian(want.AsSpan(4 * i), v[i]);
        Assert.Equal(want, FilesOf(b).Data);
    }

    private static Signal<double> Real(double[] x, double rate = 1000.0, double cf = 2e6) => new(x, rate, cf);

    public static TheoryData<int, string> BadChannels => new()
    {
        { 1, "2 channels" },
        { 2, "2 channels" },
        { 3, "same length" },
        { 4, "sample rate" },
        { 5, "center frequency" },
        { 6, "range" },
        { 7, "non-empty" },
        { 8, "non-empty" },
    };

    [Theory]
    [MemberData(nameof(BadChannels))]
    public void BadChannelsLeaveTheRecordingAlone(int which, string match)
    {
        string b = PathOf("x");
        SignalFiles.WriteSigmfChannels(b, Chans<double>(3, 2, 7), "ri16_le");
        var before = FilesOf(b);
        Action append = which switch
        {
            1 => () => SignalFiles.AppendSigmf(b, Real([0.1])),
            2 => () => SignalFiles.AppendSigmf(b, [Real([0.1]), Real([0.1]), Real([0.1])]),
            3 => () => SignalFiles.AppendSigmf(b, [Real([0.1]), Real([0.1, 0.2])]),
            4 => () => SignalFiles.AppendSigmf(b, [Real([0.1], 1001.0), Real([0.1], 1001.0)]),
            5 => () => SignalFiles.AppendSigmf(b, [Real([0.1], cf: 2e6 + 1), Real([0.1])]),
            6 => () => SignalFiles.AppendSigmf(b, [Real([1.0]), Real([0.1])]),
            7 => () => SignalFiles.AppendSigmf(b, Array.Empty<Signal<double>>()),
            _ => () => SignalFiles.AppendSigmf(b, new Signal<double>[] { Real([0.1]), null! }),
        };
        Assert.Contains(match, Assert.ThrowsAny<ArgumentException>(append).Message, StringComparison.Ordinal);
        AssertSame(before, FilesOf(b));
    }

    [Fact]
    public void WrongKindLeavesTheRecordingAlone()
    {
        string b = PathOf("x");
        SignalFiles.WriteSigmfChannels(b, Chans<Complex>(2, 1, 8), "cf32_le");
        var before = FilesOf(b);
        Assert.Throws<ArgumentException>(() => SignalFiles.AppendSigmf(b, Real([0.5])));
        AssertSame(before, FilesOf(b));
        SignalFiles.WriteSigmfChannels(b, Chans<double>(2, 1, 8), "rf32_le");
        before = FilesOf(b);
        Assert.Throws<ArgumentException>(() => SignalFiles.AppendSigmf(b, new Signal<Complex>([Complex.ImaginaryOne], 1000.0, 2e6)));
        AssertSame(before, FilesOf(b));
    }

    public static TheoryData<string, int, string, string> BadRecordings => new()
    {
        { "\"core:sha512\": \"00\"", 0, "", "sha512" },
        { "\"core:num_channels\": 1", 0,
            ", \"captures\": [{\"core:sample_start\": 0, \"core:frequency\": 1}, {\"core:sample_start\": 0}]", "frequenc" },
        { "\"core:num_channels\": 1", 3, "", "whole" },
        { "\"core:num_channels\": 2", 4, "", "frame" },
        { "\"core:dataset\": \"x\"", 0, "", "dataset" },
    };

    [Theory]
    [MemberData(nameof(BadRecordings))]
    public void BadRecordingsAreLeftAlone(string extra, int size, string top, string match)
    {
        string b = PathOf("x");
        Recording(b, $"\"core:datatype\": \"rf32_le\", \"core:sample_rate\": 10, {extra}", new byte[size], top);
        var before = FilesOf(b);
        Assert.Contains(match, Assert.Throws<ArgumentException>(() => SignalFiles.AppendSigmf(b, Real([0.5], 10.0, 0.0))).Message,
            StringComparison.Ordinal);
        AssertSame(before, FilesOf(b));
    }
}
