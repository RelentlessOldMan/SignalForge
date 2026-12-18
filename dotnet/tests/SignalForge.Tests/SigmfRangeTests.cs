using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Range reads of SigMF recordings (conventions: Signal files, Ranges; ADR 0956).</summary>
public sealed class SigmfRangeTests : IDisposable
{
    private static readonly long[] MarkStarts = [0, 2, 4, 7];

    private readonly string _dir = Directory.CreateTempSubdirectory("signalforge-").FullName;

    public void Dispose() => Directory.Delete(_dir, true);

    private static List<object?> Marks() =>
        [.. MarkStarts.Select((s, i) => (object?)new Dictionary<string, object?> { ["core:sample_start"] = s, ["core:label"] = $"m{i}" })];

    private static Complex[][] Rows(int channels) =>
        [.. Enumerable.Range(0, channels).Select(c => Enumerable.Range(0, 5).Select(k => new Complex(c * 5 + k, 1) / 64.0).ToArray())];

    private string Write(string name, int channels)
    {
        string path = Path.Combine(_dir, name);
        SignalFiles.WriteSigmfChannels(path,
            [.. Rows(channels).Select(r => new Signal<Complex>(r, 8.0, timeOrigin: 0.5,
                metadata: new Dictionary<string, object?> { ["core:annotations"] = Marks() }))],
            "ci16_le");
        return path;
    }

    [Theory]
    [InlineData(0L, null, 0, 5, new[] { 0, 1, 2, 3 })]
    [InlineData(1L, 3L, 1, 3, new[] { 1 })]
    [InlineData(2L, 2L, 2, 2, new[] { 1 })]
    [InlineData(2L, null, 2, 3, new[] { 1, 2, 3 })]
    [InlineData(4L, 9L, 4, 1, new[] { 2, 3 })]
    [InlineData(5L, null, 5, 0, new[] { 3 })]
    [InlineData(1L, 0L, 1, 0, new int[0])]
    [InlineData(0L, 2L, 0, 2, new[] { 0 })]
    public void RangeReadsTheSamples(long start, long? count, int from, int length, int[] kept)
    {
        var rows = Rows(2);
        var got = SignalFiles.ReadSigmfChannels<Complex>(Write("r", 2), start, count);
        var one = SignalFiles.ReadSigmf<Complex>(Write("one", 1), start, count);
        foreach (var (s, row) in got.Zip(rows).Append((one, rows[0])))
        {
            Assert.Equal(row.AsSpan(from, length).ToArray(), s.Samples.ToArray());
            Assert.Equal(0.5 + (start / 8.0), s.TimeOrigin);
            var marks = s.Metadata.TryGetValue("core:annotations", out var v) ? (List<object?>)v! : [];
            Assert.Equal(kept.Select(i => MarkStarts[i] - start),
                marks.Cast<Dictionary<string, object?>>().Select(d => (long)d["core:sample_start"]!));
            Assert.Equal(kept.Select(i => $"m{i}"),
                marks.Cast<Dictionary<string, object?>>().Select(d => (string)d["core:label"]!));
        }
    }

    [Theory]
    [InlineData(-1L, null)]
    [InlineData(0L, -1L)]
    [InlineData(6L, null)]
    [InlineData(6L, 0L)]
    public void BadRangesAreRejected(long start, long? count) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => SignalFiles.ReadSigmfChannels<Complex>(Write("b", 2), start, count));

    [Fact]
    public void WholeFileIsCheckedWhateverTheRange()
    {
        string path = Write("w", 2);
        string data = path + ".sigmf-data";
        File.WriteAllBytes(data, File.ReadAllBytes(data)[..^4]);
        Assert.Contains("frames", Assert.Throws<ArgumentException>(() => SignalFiles.ReadSigmfChannels<Complex>(path, 0, 1)).Message,
            StringComparison.Ordinal);
        File.WriteAllBytes(data, [.. File.ReadAllBytes(data), 0]);
        Assert.Contains("whole number", Assert.Throws<ArgumentException>(() => SignalFiles.ReadSigmfChannels<Complex>(path, 0, 0)).Message,
            StringComparison.Ordinal);
    }

    [Fact]
    public void ZeroRateIsRejected()
    {
        string path = Write("z", 2);
        File.WriteAllText(path + ".sigmf-meta", File.ReadAllText(path + ".sigmf-meta").Replace("\"core:sample_rate\": 8.0", "\"core:sample_rate\": 0", StringComparison.Ordinal));
        Assert.ThrowsAny<ArgumentException>(() => SignalFiles.ReadSigmfChannels<Complex>(path, 1));
    }
}
