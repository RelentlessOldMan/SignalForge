using System.Buffers.Binary;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Appending samples to a WAV file (conventions: Signal files, WAV, Appending; ADR 0958).</summary>
public sealed class WavAppendTests : IDisposable
{
    private static readonly KeyValuePair<string, string>[] Info = [new("INAM", "take"), new("ICMT", "odd")];
    private readonly string _dir = Directory.CreateTempSubdirectory("sfwavappend").FullName;

    public void Dispose() => Directory.Delete(_dir, true);

    private string PathOf(string name) => Path.Combine(_dir, name);

    private static Signal<double>[] Chans(int n, int nch, int seed, double rate = 8000)
    {
        var rng = new Random(seed);
        return [.. Enumerable.Range(0, nch).Select(_ =>
            new Signal<double>(Enumerable.Range(0, n).Select(_ => (rng.NextDouble() * 1.8) - 0.9).ToArray(), rate))];
    }

    private static Signal<double>[] Joined(params Signal<double>[][] parts) =>
        [.. Enumerable.Range(0, parts[0].Length).Select(c =>
            new Signal<double>(parts.SelectMany(p => p[c].Samples.ToArray()).ToArray(), parts[0][0].SampleRate))];

    [Theory]
    [InlineData("u8", 1, false)]
    [InlineData("u8", 3, true)]
    [InlineData("i16", 1, true)]
    [InlineData("i16", 3, false)]
    [InlineData("i24", 1, true)]
    [InlineData("i24", 3, true)]
    [InlineData("i32", 3, false)]
    [InlineData("f32", 1, true)]
    [InlineData("f32", 3, false)]
    [InlineData("f64", 1, false)]
    [InlineData("f64", 3, true)]
    public void AppendGivesTheBytesOfOneWrite(string format, int nch, bool tags)
    {
        // Odd frame counts, so a one-byte-per-frame file changes its pad byte each time.
        Signal<double>[] a = Chans(3, nch, 1), b = Chans(4, nch, 2), c = Chans(5, nch, 3), e = Chans(0, nch, 4);
        KeyValuePair<string, string>[]? info = tags ? Info : null;
        (long, long, string)[]? cues = tags ? [(1, 2, "first"), (3, 0, "")] : null;
        SignalFiles.WriteWav(PathOf("a.wav"), a, format, info, cues);
        SignalFiles.AppendWav(PathOf("a.wav"), b);
        SignalFiles.AppendWav(PathOf("a.wav"), e);
        if (nch == 1)
            SignalFiles.AppendWav(PathOf("a.wav"), c[0]);
        else
            SignalFiles.AppendWav(PathOf("a.wav"), c);
        SignalFiles.WriteWav(PathOf("w.wav"), Joined(a, b, c), format, info, cues);
        Assert.Equal(File.ReadAllBytes(PathOf("w.wav")), File.ReadAllBytes(PathOf("a.wav")));
    }

    private static byte[] Chunk(string id, byte[] body) =>
        [.. System.Text.Encoding.ASCII.GetBytes(id), .. U32(body.Length), .. body, .. new byte[body.Length % 2]];

    private static byte[] U32(long v)
    {
        var b = new byte[4];
        BinaryPrimitives.WriteUInt32LittleEndian(b, (uint)v);
        return b;
    }

    /// <summary>A WAV file with a zero RIFF size, which the reader ignores.</summary>
    private static byte[] Foreign(byte[] fmt, byte[] data, byte[]? before = null, byte[]? after = null) =>
        [.. "RIFF"u8, 0, 0, 0, 0, .. "WAVE"u8, .. Chunk("fmt ", fmt), .. before ?? [], .. Chunk("data", data), .. after ?? []];

    private static byte[] Sized(byte[] raw) => [.. raw[..4], .. U32(raw.Length - 8), .. raw[8..]];

    private static byte[] Pcm(int tag, int nch, int rate, int bits, bool cbSize = false)
    {
        var b = new byte[cbSize ? 18 : 16];
        BinaryPrimitives.WriteUInt16LittleEndian(b, (ushort)tag);
        BinaryPrimitives.WriteUInt16LittleEndian(b.AsSpan(2), (ushort)nch);
        BinaryPrimitives.WriteUInt32LittleEndian(b.AsSpan(4), (uint)rate);
        BinaryPrimitives.WriteUInt32LittleEndian(b.AsSpan(8), (uint)(rate * nch * bits / 8));
        BinaryPrimitives.WriteUInt16LittleEndian(b.AsSpan(12), (ushort)(nch * bits / 8));
        BinaryPrimitives.WriteUInt16LittleEndian(b.AsSpan(14), (ushort)bits);
        return b;
    }

    [Fact]
    public void OtherLayouts()
    {
        // Extensible 16-bit PCM, stereo, an unknown chunk and a PCM fact chunk before data, an odd unknown chunk
        // after it.
        byte[] ext = [.. Pcm(0xFFFE, 2, 1000, 16), 22, 0, 16, 0, 3, 0, 0, 0, 1, 0,
            0, 0, 0, 0, 0x10, 0, 0x80, 0, 0, 0xAA, 0, 0x38, 0x9B, 0x71];
        byte[] junk = Chunk("junk", "abc"u8.ToArray());
        byte[] after = Chunk("zzzz", "q"u8.ToArray());
        byte[] data = [1, 0, 0xFE, 0xFF, 3, 0, 0xFC, 0xFF];
        File.WriteAllBytes(PathOf("x.wav"), Foreign(ext, data, [.. junk, .. Chunk("fact", new byte[4])], after));
        SignalFiles.AppendWav(PathOf("x.wav"), [new Signal<double>([0.5], 1000), new Signal<double>([-0.25], 1000)]);
        byte[] want = Sized(Foreign(ext, [.. data, 0x00, 0x40, 0x00, 0xE0], [.. junk, .. Chunk("fact", U32(3))], after));
        Assert.Equal(want, File.ReadAllBytes(PathOf("x.wav")));
        // Mono u8 whose odd data has no pad at the end of the file.
        File.WriteAllBytes(PathOf("x.wav"), Foreign(Pcm(1, 1, 8, 8), [0x80, 0x90, 0xA0])[..^1]);
        SignalFiles.AppendWav(PathOf("x.wav"), new Signal<double>([-1.0, 0.5], 8));
        Assert.Equal(Sized(Foreign(Pcm(1, 1, 8, 8), [0x80, 0x90, 0xA0, 0x00, 0xC0])), File.ReadAllBytes(PathOf("x.wav")));
        // A fact chunk shorter than 4 bytes is left alone.
        byte[] shortFact = Chunk("fact", [7, 7]);
        File.WriteAllBytes(PathOf("x.wav"), Foreign(Pcm(3, 1, 8, 32, true), [], shortFact));
        SignalFiles.AppendWav(PathOf("x.wav"), new Signal<double>([0.5], 8));
        Assert.Equal(Sized(Foreign(Pcm(3, 1, 8, 32, true), [0, 0, 0, 0x3F], shortFact)), File.ReadAllBytes(PathOf("x.wav")));
    }

    [Fact]
    public void CuesAndTagsSurvive()
    {
        SignalFiles.WriteWav(PathOf("x.wav"), Chans(5, 2, 7), "i24", Info, [(2, 3, "region")]);
        SignalFiles.AppendWav(PathOf("x.wav"), Chans(6, 2, 8));
        Assert.Equal(Info, SignalFiles.ReadWavInfo(PathOf("x.wav")));
        Assert.Equal([(2L, 3L, "region")], SignalFiles.ReadWavCues(PathOf("x.wav")));
        Assert.Equal(11, SignalFiles.ReadWav(PathOf("x.wav"))[0].Length);
    }

    public static TheoryData<Signal<double>[], string> BadChannels => new()
    {
        { [new Signal<double>([0.1], 8000)], "2 channels" },
        { [.. Enumerable.Repeat(new Signal<double>([0.1], 8000), 3)], "2 channels" },
        { [new Signal<double>([0.1], 8001), new Signal<double>([0.1], 8001)], "sample rate" },
        { [new Signal<double>([0.1], 8000), new Signal<double>([0.1, 0.2], 8000)], "same sample rate and length" },
        { [new Signal<double>([1.0], 8000), new Signal<double>([1.0], 8000)], "outside the range" },
        { [new Signal<double>([double.NaN], 8000), new Signal<double>([0], 8000)], "non-finite" },
        { [], "non-empty" },
    };

    [Theory]
    [MemberData(nameof(BadChannels))]
    public void BadChannelsLeaveTheFileAlone(Signal<double>[] channels, string match)
    {
        SignalFiles.WriteWav(PathOf("x.wav"), Chans(3, 2, 5), "i16", Info);
        byte[] before = File.ReadAllBytes(PathOf("x.wav"));
        Assert.Contains(match, Assert.ThrowsAny<ArgumentException>(() => SignalFiles.AppendWav(PathOf("x.wav"), channels)).Message,
            StringComparison.Ordinal);
        Assert.Equal(before, File.ReadAllBytes(PathOf("x.wav")));
    }

    public static TheoryData<byte[], string> BadFiles => new()
    {
        { [.. "RIFX"u8, .. new byte[8]], "RIFF WAVE" },
        { Foreign(Pcm(1, 1, 8, 16), [0, 0, 0]), "whole number" },
        { Foreign(Pcm(2, 1, 8, 16), []), "format 2" },
        { [.. "RIFF"u8, 0, 0, 0, 0, .. "WAVE"u8, .. "fmt "u8, 16, 0, 0, 0], "past the end" },
    };

    [Theory]
    [MemberData(nameof(BadFiles))]
    public void BadFilesAreLeftAlone(byte[] raw, string match)
    {
        File.WriteAllBytes(PathOf("x.wav"), raw);
        Assert.Contains(match, Assert.Throws<ArgumentException>(() => SignalFiles.AppendWav(PathOf("x.wav"), new Signal<double>([0.0], 8))).Message,
            StringComparison.Ordinal);
        Assert.Equal(raw, File.ReadAllBytes(PathOf("x.wav")));
    }
}
