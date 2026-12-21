using System.Buffers.Binary;
using System.Collections;
using System.Globalization;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Text.Encodings.Web;
using System.Text.Json;

namespace SignalForge;

/// <summary>
/// Signal files: raw sample encoding and SigMF-layout recordings, a <c>.sigmf-meta</c> JSON file
/// beside a <c>.sigmf-data</c> file of raw samples (conventions: Signal files). The sample kind is
/// the type argument: <c>double</c> for real, <see cref="Complex"/> for complex.
/// </summary>
public static class SignalFiles
{
    /// <summary>The SigMF version written into <c>core:version</c>.</summary>
    public const string SigmfVersion = "1.2.0";

    /// <summary>Deepest nesting of objects and arrays in a <c>.sigmf-meta</c> file; the top object is level 1.</summary>
    public const int MaxDepth = 64;

    /// <summary>Most channels in one SigMF recording (<c>core:num_channels</c>).</summary>
    public const int MaxChannels = 65535;

    private static readonly HashSet<string> Reserved =
    [
        "core:datatype", "core:version", "core:sample_rate", "core:extensions",
        "core:num_channels", "core:dataset", "core:metadata_only",
    ];

    private const string AnnotationsKey = "core:annotations";

    private readonly record struct Format(bool IsComplex, bool IsInteger, int Bits, bool BigEndian, bool Unsigned)
    {
        public int PartBytes => Bits / 8;

        // the byte holding the top bit, which offset binary flips (ADR 0058)
        public int TopByte => BigEndian ? 0 : PartBytes - 1;
    }

    private static Format Parse(string? datatype, string paramName)
    {
        ArgumentNullException.ThrowIfNull(datatype, paramName);
        if (datatype.Length >= 3 && datatype[0] is 'c' or 'r')
        {
            string body = datatype[1..], order = "";
            int us = body.IndexOf('_', StringComparison.Ordinal);
            if (us >= 0)
                (body, order) = (body[..us], body[(us + 1)..]);
            int bits = body switch
            {
                "f64" => 64,
                "f32" or "i32" or "u32" => 32,
                "f16" or "i16" or "u16" => 16,
                "i8" or "u8" => 8,
                _ => 0,
            };
            bool orderOk = bits == 8 ? us < 0 : order is "le" or "be";
            if (bits > 0 && orderOk)
                return new Format(datatype[0] == 'c', body[0] != 'f', bits, order == "be", body[0] == 'u');
        }
        throw new ArgumentException($"unknown datatype '{datatype}'", paramName);
    }

    /// <summary>The raw bytes of real samples as <paramref name="datatype"/>.</summary>
    /// <param name="x">Real samples.</param>
    /// <param name="datatype">A real datatype such as <c>rf32_le</c> or <c>ri16_be</c>.</param>
    public static byte[] EncodeSamples(ReadOnlySpan<double> x, string datatype)
    {
        var f = Parse(datatype, nameof(datatype));
        if (f.IsComplex)
            throw new ArgumentException($"{datatype} needs complex samples", nameof(x));
        return Encode(x, f, datatype, nameof(x));
    }

    /// <summary>The raw bytes of complex samples as <paramref name="datatype"/>, I then Q.</summary>
    /// <param name="x">Complex samples.</param>
    /// <param name="datatype">A complex datatype such as <c>cf32_le</c> or <c>ci16_be</c>.</param>
    public static byte[] EncodeSamples(ReadOnlySpan<Complex> x, string datatype)
    {
        var f = Parse(datatype, nameof(datatype));
        if (!f.IsComplex)
            throw new ArgumentException($"{datatype} needs real samples", nameof(x));
        return Encode(MemoryMarshal.Cast<Complex, double>(x), f, datatype, nameof(x));
    }

    private static byte[] Encode(ReadOnlySpan<double> parts, Format f, string datatype, string name)
    {
        int w = f.PartBytes;
        var bytes = new byte[ByteCount(parts.Length, w, name)];
        double scale = Math.ScaleB(1.0, f.Bits - 1);
        for (int i = 0; i < parts.Length; i++)
        {
            Span<byte> b = bytes.AsSpan(i * w, w);
            double v = parts[i];
            if (!f.IsInteger)
            {
                // (Half)v rounds once from the double, never through float (ADR 0087)
                switch (f.Bits)
                {
                    case 64 when f.BigEndian: BinaryPrimitives.WriteDoubleBigEndian(b, v); break;
                    case 64: BinaryPrimitives.WriteDoubleLittleEndian(b, v); break;
                    case 32 when f.BigEndian: BinaryPrimitives.WriteSingleBigEndian(b, (float)v); break;
                    case 32: BinaryPrimitives.WriteSingleLittleEndian(b, (float)v); break;
                    case 16 when f.BigEndian: BinaryPrimitives.WriteHalfBigEndian(b, (Half)v); break;
                    default: BinaryPrimitives.WriteHalfLittleEndian(b, (Half)v); break;
                }
                continue;
            }
            if (!double.IsFinite(v))
                throw new ArgumentException($"{datatype} cannot hold non-finite samples", name);
            double code = Math.Round(v * scale, MidpointRounding.ToEven);
            if (code < -scale || code > scale - 1)
                throw new ArgumentException($"a sample is outside the range of {datatype} (full scale is 1.0)", name);
            switch (f.Bits)
            {
                case 32 when f.BigEndian: BinaryPrimitives.WriteInt32BigEndian(b, (int)code); break;
                case 32: BinaryPrimitives.WriteInt32LittleEndian(b, (int)code); break;
                case 16 when f.BigEndian: BinaryPrimitives.WriteInt16BigEndian(b, (short)code); break;
                case 16: BinaryPrimitives.WriteInt16LittleEndian(b, (short)code); break;
                default: b[0] = unchecked((byte)(sbyte)code); break;
            }
            if (f.Unsigned)
                b[f.TopByte] ^= 0x80;
        }
        return bytes;
    }

    /// <summary>Samples from the raw bytes of <paramref name="datatype"/>, in double precision.</summary>
    /// <typeparam name="T"><c>double</c> for a real datatype, <see cref="Complex"/> for a complex one.</typeparam>
    /// <param name="data">The bytes: a whole number of samples.</param>
    /// <param name="datatype">The datatype, such as <c>ci16_le</c>.</param>
    public static T[] DecodeSamples<T>(ReadOnlySpan<byte> data, string datatype) where T : struct
    {
        var f = Parse(datatype, nameof(datatype));
        CheckKind<T>(f, datatype, nameof(datatype));
        int w = f.PartBytes, size = w * (f.IsComplex ? 2 : 1);
        if (data.Length % size != 0)
            throw new ArgumentException($"{data.Length} bytes is not a whole number of {datatype} samples", nameof(data));
        var parts = new double[data.Length / w];
        double scale = Math.ScaleB(1.0, f.Bits - 1);
        Span<byte> flipped = stackalloc byte[8];
        for (int i = 0; i < parts.Length; i++)
        {
            scoped ReadOnlySpan<byte> b = data.Slice(i * w, w);
            if (f.Unsigned)
            {
                // offset binary is the signed code with its top bit flipped (ADR 0058)
                b.CopyTo(flipped);
                flipped[f.TopByte] ^= 0x80;
                b = flipped[..w];
            }
            parts[i] = (f.IsInteger, f.Bits, f.BigEndian) switch
            {
                (false, 64, true) => BinaryPrimitives.ReadDoubleBigEndian(b),
                (false, 64, false) => BinaryPrimitives.ReadDoubleLittleEndian(b),
                (false, 32, true) => BinaryPrimitives.ReadSingleBigEndian(b),
                (false, 32, false) => BinaryPrimitives.ReadSingleLittleEndian(b),
                (false, _, true) => (double)BinaryPrimitives.ReadHalfBigEndian(b),
                (false, _, false) => (double)BinaryPrimitives.ReadHalfLittleEndian(b),
                (true, 32, true) => BinaryPrimitives.ReadInt32BigEndian(b) / scale,
                (true, 32, false) => BinaryPrimitives.ReadInt32LittleEndian(b) / scale,
                (true, 16, true) => BinaryPrimitives.ReadInt16BigEndian(b) / scale,
                (true, 16, false) => BinaryPrimitives.ReadInt16LittleEndian(b) / scale,
                _ => (sbyte)b[0] / scale,
            };
        }
        if (!f.IsComplex)
            return (T[])(object)parts;
        var z = new Complex[parts.Length / 2];
        for (int i = 0; i < z.Length; i++)
            z[i] = new Complex(parts[2 * i], parts[2 * i + 1]);
        return (T[])(object)z;
    }

    private static void CheckKind<T>(Format f, string datatype, string paramName)
    {
        bool wantComplex = typeof(T) == typeof(Complex);
        if (!wantComplex && typeof(T) != typeof(double))
            throw new ArgumentException($"the sample type must be double or Complex, not {typeof(T).Name}", paramName);
        if (f.IsComplex != wantComplex)
            throw new ArgumentException($"{datatype} holds {(f.IsComplex ? "complex" : "real")} samples, not {typeof(T).Name}", paramName);
    }

    private static (string Meta, string Data) Files(string path)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        string b = path.EndsWith(".sigmf-meta", StringComparison.Ordinal) || path.EndsWith(".sigmf-data", StringComparison.Ordinal)
            ? path[..^".sigmf-meta".Length]
            : path;
        return (b + ".sigmf-meta", b + ".sigmf-data");
    }

    /// <summary>Writes <paramref name="signal"/> as <c>&lt;base&gt;.sigmf-data</c> and <c>&lt;base&gt;.sigmf-meta</c>.</summary>
    /// <typeparam name="T"><c>double</c> or <see cref="Complex"/>.</typeparam>
    /// <param name="path">The base path, or either file's name.</param>
    /// <param name="signal">The signal; its metadata must be JSON data.</param>
    /// <param name="datatype">The sample datatype; null for <c>cf64_le</c> or <c>rf64_le</c>, which lose nothing.</param>
    public static void WriteSigmf<T>(string path, Signal<T> signal, string? datatype = null) where T : struct
    {
        ArgumentNullException.ThrowIfNull(signal);
        WriteChannels(path, [signal], datatype, nameof(signal));
    }

    /// <summary>Writes <paramref name="channels"/>, one signal per channel, as one interleaved SigMF recording.</summary>
    /// <typeparam name="T"><c>double</c> or <see cref="Complex"/>.</typeparam>
    /// <param name="path">The base path, or either file's name.</param>
    /// <param name="channels">1 to <see cref="MaxChannels"/> signals of one length whose sample rate, center
    /// frequency, time origin, units, impedance and metadata are identical.</param>
    /// <param name="datatype">The sample datatype; null for <c>cf64_le</c> or <c>rf64_le</c>, which lose nothing.</param>
    public static void WriteSigmfChannels<T>(string path, IReadOnlyList<Signal<T>> channels, string? datatype = null)
        where T : struct =>
        WriteChannels(path, channels, datatype, nameof(channels));

    // name: the public parameter a time origin or center frequency past the doubles is blamed on
    private static void WriteChannels<T>(string path, IReadOnlyList<Signal<T>> channels, string? datatype, string name)
        where T : struct
    {
        ArgumentNullException.ThrowIfNull(channels);
        int count = channels.Count;
        if (count is < 1 or > MaxChannels)
            throw new ArgumentException($"a recording needs 1 to {MaxChannels} channels, not {count}", nameof(channels));
        foreach (var s in channels)
            ArgumentNullException.ThrowIfNull(s, nameof(channels));
        int length = channels[0].Length;
        if (channels.Any(s => s.Length != length))
            throw new ArgumentException("the channels must have the same number of samples", nameof(channels));
        if ((long)length * count > Array.MaxLength)
            throw new ArgumentException("the channels hold too many samples for one array", nameof(channels));
        bool isComplex = typeof(T) == typeof(Complex);
        datatype ??= isComplex ? "cf64_le" : "rf64_le";
        var f = Parse(datatype, nameof(datatype));
        CheckKind<T>(f, datatype, nameof(datatype));
        var frames = new T[length * count];
        for (int c = 0; c < count; c++)
        {
            var x = channels[c].Samples;
            for (int k = 0; k < length; k++)
                frames[k * count + c] = x[k];
        }
        byte[] data = isComplex
            ? EncodeSamples(MemoryMarshal.Cast<T, Complex>(frames.AsSpan()), datatype)
            : EncodeSamples(MemoryMarshal.Cast<T, double>(frames.AsSpan()), datatype);
        byte[] meta = SigmfMeta(channels[0], datatype, count, name);
        for (int c = 1; c < count; c++)
            if (!SigmfMeta(channels[c], datatype, count, name).AsSpan().SequenceEqual(meta))
                throw new ArgumentException(
                    "the channels must have the same sample rate, center frequency, time origin, units, impedance and metadata",
                    nameof(channels));
        var (metaPath, dataPath) = Files(path);
        File.WriteAllBytes(dataPath, data);
        File.WriteAllBytes(metaPath, meta);
    }

    /// <summary>Writes <paramref name="segments"/> as one one-channel SigMF recording with one capture per segment, the
    /// inverse of <see cref="ReadSigmfCaptures{T}"/> (conventions: Signal files, Captures; ADR 0100).</summary>
    /// <typeparam name="T"><c>double</c> or <see cref="Complex"/>.</typeparam>
    /// <param name="path">The base path, or either file's name.</param>
    /// <param name="segments">One or more signals, only the last of which may be empty. Each later time origin must be
    /// exactly the first's plus <c>start / sample_rate</c>; the sample rate, units, impedance and metadata other than
    /// annotations must be identical.</param>
    /// <param name="datatype">The sample datatype; null for <c>cf64_le</c> or <c>rf64_le</c>, which lose nothing.</param>
    public static void WriteSigmfCaptures<T>(string path, IReadOnlyList<Signal<T>> segments, string? datatype = null)
        where T : struct
    {
        ArgumentNullException.ThrowIfNull(segments);
        if (segments.Count == 0)
            throw new ArgumentException("segments must be a non-empty list of signals", nameof(segments));
        foreach (var s in segments)
            ArgumentNullException.ThrowIfNull(s, nameof(segments));
        for (int j = 0; j < segments.Count - 1; j++)
            if (segments[j].Length == 0)
                throw new ArgumentException("only the last segment may be empty", nameof(segments));
        if (segments.Sum(s => (long)s.Length) > Array.MaxLength)
            throw new ArgumentException("the segments hold too many samples for one array", nameof(segments));
        bool isComplex = typeof(T) == typeof(Complex);
        datatype ??= isComplex ? "cf64_le" : "rf64_le";
        var f = Parse(datatype, nameof(datatype));
        CheckKind<T>(f, datatype, nameof(datatype));
        var first = segments[0];
        double t0 = Check.Finite(first.TimeOrigin, nameof(segments));
        var empty = new SigmfLayout(0.0, [], []);
        byte[] shared = SigmfMeta(first, datatype, 1, nameof(segments), empty);
        var captures = new List<(long Start, double Frequency)>();
        var annotations = new List<object?>();
        long start = 0;
        for (int j = 0; j < segments.Count; j++)
        {
            var s = segments[j];
            if (j > 0 && !SigmfMeta(s, datatype, 1, nameof(segments), empty).AsSpan().SequenceEqual(shared))
                throw new ArgumentException(
                    "the segments must have the same sample rate, units, impedance and metadata apart from annotations",
                    nameof(segments));
            double origin = t0 + start / first.SampleRate;
            if (j > 0 && s.TimeOrigin != origin)
                throw new ArgumentException(
                    FormattableString.Invariant($"segment {j} must have time origin {origin:R} (the first's plus {start} / sample_rate), not {s.TimeOrigin:R}"),
                    nameof(segments));
            bool last = j == segments.Count - 1;
            if (s.Metadata.TryGetValue(AnnotationsKey, out var mine))
            {
                foreach (IDictionary a in (IEnumerable)mine!)
                {
                    long at = SampleIndex(a["core:sample_start"], AnnotationsKey, nameof(segments));
                    if (!last && at >= s.Length)
                        throw new ArgumentException($"an annotation of segment {j} starts past its {s.Length} samples", nameof(segments));
                    var moved = new Dictionary<string, object?>();
                    foreach (DictionaryEntry e in a)
                        moved[e.Key as string ?? throw new ArgumentException("annotation keys must be strings", nameof(segments))] = e.Value;
                    moved["core:sample_start"] = at + start;
                    annotations.Add(moved);
                }
            }
            captures.Add((start, Check.Finite(s.CenterFrequency, nameof(segments))));
            start += s.Length;
        }
        var samples = new T[start];
        int k = 0;
        foreach (var s in segments)
        {
            s.Samples.CopyTo(samples.AsSpan(k));
            k += s.Length;
        }
        byte[] data = isComplex
            ? EncodeSamples(MemoryMarshal.Cast<T, Complex>(samples.AsSpan()), datatype)
            : EncodeSamples(MemoryMarshal.Cast<T, double>(samples.AsSpan()), datatype);
        byte[] meta = SigmfMeta(first, datatype, 1, nameof(segments), new SigmfLayout(t0, captures, annotations));
        var (metaPath, dataPath) = Files(path);
        File.WriteAllBytes(dataPath, data);
        File.WriteAllBytes(metaPath, meta);
    }

    /// <summary>A time origin, captures and annotations that replace a signal's own in <see cref="SigmfMeta"/>.</summary>
    private sealed record SigmfLayout(double TimeOrigin, List<(long Start, double Frequency)> Captures, List<object?> Annotations);

    /// <summary>The <c>.sigmf-meta</c> bytes for <paramref name="signal"/>, one of <paramref name="channels"/>, checked;
    /// <paramref name="layout"/> replaces its time origin, captures and annotations (its own are still checked).</summary>
    private static byte[] SigmfMeta<T>(Signal<T> signal, string datatype, int channels, string name, SigmfLayout? layout = null) where T : struct
    {
        if (layout is null)
        {
            Check.Finite(signal.TimeOrigin, name);
            Check.Finite(signal.CenterFrequency, name);
        }
        object? annotations = signal.Metadata.TryGetValue(AnnotationsKey, out var av) ? av : new List<object?>();
        CheckAnnotations(annotations, $"metadata {AnnotationsKey}", name);
        if (layout is not null)
            annotations = layout.Annotations;

        var buffer = new MemoryStream();
        var options = new JsonWriterOptions { Indented = true, NewLine = "\n", Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping };
        using (var w = new Utf8JsonWriter(buffer, options))
        {
            w.WriteStartObject();
            w.WriteStartObject("global");
            w.WriteString("core:datatype", datatype);
            w.WriteString("core:version", SigmfVersion);
            w.WritePropertyName("core:sample_rate");
            WriteDouble(w, signal.SampleRate);
            if (channels > 1)
                w.WriteNumber("core:num_channels", channels);
            w.WriteStartArray("core:extensions");
            w.WriteStartObject();
            w.WriteString("name", "signalforge");
            w.WriteString("version", "1.0.0");
            w.WriteBoolean("optional", true);
            w.WriteEndObject();
            w.WriteEndArray();
            w.WritePropertyName("signalforge:time_origin");
            WriteDouble(w, layout?.TimeOrigin ?? signal.TimeOrigin);
            if (signal.Units is { } units)
                w.WriteString("signalforge:units", Text(units, "units", name));
            if (signal.Impedance is { } r)
            {
                w.WritePropertyName("signalforge:impedance");
                WriteDouble(w, r);
            }
            var plain = signal.Metadata.Where(kv => !kv.Key.Contains(':', StringComparison.Ordinal)).ToList();
            if (plain.Count > 0)
            {
                w.WriteStartObject("signalforge:metadata");
                foreach (var (k, v) in plain)
                {
                    w.WritePropertyName(Text(k, k, name));
                    WriteValue(w, v, k, 4, name);
                }
                w.WriteEndObject();
            }
            foreach (var (k, v) in signal.Metadata.Where(kv => kv.Key.Contains(':', StringComparison.Ordinal) && kv.Key != AnnotationsKey))
            {
                if (Reserved.Contains(k) || k.StartsWith("signalforge:", StringComparison.Ordinal))
                    throw new ArgumentException($"metadata key '{k}' is reserved", name);
                w.WritePropertyName(Text(k, k, name));
                WriteValue(w, v, k, 3, name);
            }
            w.WriteEndObject();
            w.WriteStartArray("captures");
            foreach (var (start, frequency) in layout?.Captures ?? [(0, signal.CenterFrequency)])
            {
                w.WriteStartObject();
                w.WriteNumber("core:sample_start", start);
                w.WritePropertyName("core:frequency");
                WriteDouble(w, frequency);
                w.WriteEndObject();
            }
            w.WriteEndArray();
            w.WritePropertyName("annotations");
            WriteValue(w, annotations, AnnotationsKey, 2, name);
            w.WriteEndObject();
        }
        buffer.WriteByte((byte)'\n');
        return buffer.ToArray();
    }

    /// <summary>Checks <paramref name="v"/> as a SigMF annotations list (conventions: Signal files, Annotations).</summary>
    private static void CheckAnnotations(object? v, string what, string param)
    {
        if (v is not IEnumerable items || v is string or IDictionary)
            throw new ArgumentException($"{what} must be a JSON array", param);
        long last = 0;
        int i = 0;
        foreach (object? a in items)
        {
            if (a is not IDictionary map)
                throw new ArgumentException($"{what}[{i}] must be a JSON object", param);
            long start = SampleIndex(map["core:sample_start"], $"{what}[{i}] core:sample_start", param);
            if (map.Contains("core:sample_count"))
                SampleIndex(map["core:sample_count"], $"{what}[{i}] core:sample_count", param);
            if (start < last)
                throw new ArgumentException($"{what} must be sorted by core:sample_start", param);
            last = start;
            i++;
        }
    }

    /// <summary>An annotation's integer field, which must be at least 0.</summary>
    private static long SampleIndex(object? n, string what, string param)
    {
        long? k = n switch
        {
            sbyte or byte or short or ushort or int or uint or long => Convert.ToInt64(n, CultureInfo.InvariantCulture),
            ulong u when u <= long.MaxValue => (long)u,
            _ => null,
        };
        return k is >= 0 ? k.Value : throw new ArgumentException($"{what} must be an integer >= 0", param);
    }

    /// <summary>A float with a fraction or an exponent, so a reader sees a float, not an integer.</summary>
    private static void WriteDouble(Utf8JsonWriter w, double d)
    {
        string s = d.ToString("R", CultureInfo.InvariantCulture);
        w.WriteRawValue(s.Contains('.', StringComparison.Ordinal) || s.Contains('E', StringComparison.Ordinal) ? s : s + ".0");
    }

    /// <summary>Writes metadata value <paramref name="v"/>; an object or array would sit at
    /// <paramref name="depth"/> (the document's top object is level 1).</summary>
    private static void WriteValue(Utf8JsonWriter w, object? v, string where, int depth, string param)
    {
        if (v is IEnumerable and not string && depth > MaxDepth)
            throw new ArgumentException($"metadata {where}: nested deeper than {MaxDepth} levels", param);
        switch (v)
        {
            case null: w.WriteNullValue(); break;
            case string s: w.WriteStringValue(Text(s, $"metadata {where}", param)); break;
            case bool b: w.WriteBooleanValue(b); break;
            case sbyte or byte or short or ushort or int or uint or long:
                w.WriteNumberValue(Convert.ToInt64(v, CultureInfo.InvariantCulture)); break;
            case ulong u when u <= long.MaxValue: w.WriteNumberValue(u); break;
            case ulong:
                throw new ArgumentException($"metadata {where}: integer outside the signed 64-bit range", param);
            case float or double:
                double d = Convert.ToDouble(v, CultureInfo.InvariantCulture);
                if (!double.IsFinite(d))
                    throw new ArgumentException($"metadata {where}: JSON cannot hold {d}", param);
                WriteDouble(w, d);
                break;
            case IDictionary map:
                w.WriteStartObject();
                foreach (DictionaryEntry e in map)
                {
                    if (e.Key is not string k)
                        throw new ArgumentException($"metadata {where}: object keys must be strings", param);
                    w.WritePropertyName(Text(k, $"metadata {where}", param));
                    WriteValue(w, e.Value, $"{where}.{k}", depth + 1, param);
                }
                w.WriteEndObject();
                break;
            case IEnumerable items:
                w.WriteStartArray();
                int i = 0;
                foreach (object? x in items)
                    WriteValue(w, x, $"{where}[{i++}]", depth + 1, param);
                w.WriteEndArray();
                break;
            default:
                throw new ArgumentException($"metadata {where}: {v.GetType().Name} is not JSON data", param);
        }
    }

    /// <summary>Reads a <c>.sigmf-meta</c> / <c>.sigmf-data</c> pair as a signal.</summary>
    /// <typeparam name="T"><c>double</c> for a real recording, <see cref="Complex"/> for a complex one.</typeparam>
    /// <param name="path">The base path, or either file's name.</param>
    /// <param name="start">The first sample of each channel to read (ADR 0956): from 0 to the number of samples.</param>
    /// <param name="count">How many samples of each channel to read, clipped at the end; null reads to the end.</param>
    /// <exception cref="ArgumentException">The recording is malformed or of the other kind, or the range is outside it.</exception>
    /// <exception cref="IOException">A file is missing or unreadable.</exception>
    public static Signal<T> ReadSigmf<T>(string path, long start = 0, long? count = null) where T : struct =>
        ReadSigmfCore<T>(path, SigmfRead.One, start, count)[0];

    /// <summary>Reads a SigMF recording of any number of channels as one signal per channel.</summary>
    /// <typeparam name="T"><c>double</c> for a real recording, <see cref="Complex"/> for a complex one.</typeparam>
    /// <param name="path">The base path, or either file's name.</param>
    /// <param name="start">The first sample of each channel to read (ADR 0956): from 0 to the number of samples.</param>
    /// <param name="count">How many samples of each channel to read, clipped at the end; null reads to the end.</param>
    /// <exception cref="ArgumentException">The recording is malformed or of the other kind, or the range is outside it.</exception>
    /// <exception cref="IOException">A file is missing or unreadable.</exception>
    public static IReadOnlyList<Signal<T>> ReadSigmfChannels<T>(string path, long start = 0, long? count = null) where T : struct =>
        ReadSigmfCore<T>(path, SigmfRead.Channels, start, count);

    /// <summary>Reads a one-channel SigMF recording as one signal per capture, each with its capture's center
    /// frequency and a time origin moved to its first sample (the range's start where the range cuts the capture).</summary>
    /// <typeparam name="T"><c>double</c> for a real recording, <see cref="Complex"/> for a complex one.</typeparam>
    /// <param name="path">The base path, or either file's name.</param>
    /// <param name="start">The first sample to read (ADR 0961): from 0 to the number of samples.</param>
    /// <param name="count">How many samples to read, clipped at the end; null reads to the end. The result is the
    /// captures in effect from <paramref name="start"/> to the range's end, each cut to the range, and through the last
    /// capture when the range runs to the end of the file.</param>
    /// <exception cref="ArgumentException">The recording is malformed or of the other kind, or the range is outside it.</exception>
    /// <exception cref="IOException">A file is missing or unreadable.</exception>
    public static IReadOnlyList<Signal<T>> ReadSigmfCaptures<T>(string path, long start = 0, long? count = null) where T : struct =>
        ReadSigmfCore<T>(path, SigmfRead.Captures, start, count);

    private enum SigmfRead
    {
        One,
        Channels,
        Captures,
    }

    private static List<Signal<T>> ReadSigmfCore<T>(string path, SigmfRead mode, long start = 0, long? count = null)
        where T : struct
    {
        ArgumentOutOfRangeException.ThrowIfNegative(start);
        if (count is long c0)
            ArgumentOutOfRangeException.ThrowIfNegative(c0, nameof(count));
        var (metaPath, dataPath) = Files(path);
        byte[] text = File.ReadAllBytes(metaPath);
        object? doc;
        try
        {
            using var json = JsonDocument.Parse(text, new JsonDocumentOptions { MaxDepth = MaxDepth });
            doc = ToValue(json.RootElement);
        }
        catch (Exception e) when (e is JsonException or InvalidOperationException)
        {
            throw new ArgumentException($"{metaPath}: not valid JSON: {e.Message}", nameof(path), e);
        }
        var top = Obj(doc, "the metadata", nameof(path));
        var glob = Obj(top.GetValueOrDefault("global"), "global", nameof(path));
        if (glob.GetValueOrDefault("core:datatype") is not string datatype)
            throw new ArgumentException("core:datatype is required", nameof(path));
        if (glob.GetValueOrDefault("core:version") is not string version || !version.StartsWith("1.", StringComparison.Ordinal))
            throw new ArgumentException("unsupported core:version", nameof(path));
        double rate = Num(glob.GetValueOrDefault("core:sample_rate"), "core:sample_rate", nameof(path));
        object? nc = glob.TryGetValue("core:num_channels", out var ncv) ? ncv : 1L;
        if (mode != SigmfRead.Channels && nc is not 1L)
            throw new ArgumentException(
                $"{(mode == SigmfRead.One ? "ReadSigmf" : "ReadSigmfCaptures")} reads one channel; ReadSigmfChannels reads more",
                nameof(path));
        if (nc is not long channels || channels is < 1 or > MaxChannels)
            throw new ArgumentException($"core:num_channels must be a whole number from 1 to {MaxChannels}", nameof(path));
        foreach (string k in (string[])["core:dataset", "core:metadata_only"])
            if (glob.ContainsKey(k))
                throw new ArgumentException($"{k} recordings are not supported", nameof(path));
        object? captures = top.TryGetValue("captures", out var cv) ? cv : new List<object?>();
        if (captures is not List<object?> caps)
            throw new ArgumentException("captures must be a JSON array", nameof(path));
        var freqs = new List<double>();
        var starts = new List<long>();
        for (int i = 0; i < caps.Count; i++)
        {
            var c = Obj(caps[i], $"captures[{i}]", nameof(path));
            if (c.TryGetValue("core:header_bytes", out var hb) && hb is not 0L)
                throw new ArgumentException("captures with header bytes are not supported", nameof(path));
            freqs.Add(c.TryGetValue("core:frequency", out var fq) ? Num(fq, $"captures[{i}] core:frequency", nameof(path)) : 0.0);
            if (mode == SigmfRead.Captures)
                starts.Add(c.GetValueOrDefault("core:sample_start") is long s && s >= 0
                    ? s
                    : throw new ArgumentException($"captures[{i}] core:sample_start must be an integer, at least 0", nameof(path)));
        }
        if (mode != SigmfRead.Captures && freqs.Distinct().Count() > 1)
            throw new ArgumentException(
                "captures at different frequencies are not one signal; ReadSigmfCaptures reads them", nameof(path));
        if (glob.ContainsKey(AnnotationsKey))
            throw new ArgumentException($"{AnnotationsKey} belongs at the top level, not in global", nameof(path));
        object? annotations = top.TryGetValue("annotations", out var av) ? av : new List<object?>();
        CheckAnnotations(annotations, "annotations", nameof(path));
        object? units = glob.GetValueOrDefault("signalforge:units");
        if (units is not (null or string))
            throw new ArgumentException("signalforge:units must be a string", nameof(path));
        object? impedance = glob.GetValueOrDefault("signalforge:impedance");
        var metadata = new Dictionary<string, object?>(
            Obj(glob.TryGetValue("signalforge:metadata", out var mv) ? mv : new Dictionary<string, object?>(), "signalforge:metadata", nameof(path)));
        foreach (var (k, v) in glob)
            if (!Reserved.Contains(k) && !k.StartsWith("signalforge:", StringComparison.Ordinal))
                metadata[k] = v;
        if (annotations is List<object?> { Count: > 0 })
            metadata[AnnotationsKey] = annotations;
        double timeOrigin = glob.TryGetValue("signalforge:time_origin", out var t0) ? Num(t0, "signalforge:time_origin", nameof(path)) : 0.0;
        double wholeOrigin = timeOrigin;
        double frequency = freqs.Count > 0 ? freqs[0] : 0.0;
        double? ohms = impedance is null ? null : Num(impedance, "signalforge:impedance", nameof(path));
        int n = (int)channels;
        T[] samples;
        long frames, first = start;
        long m;
        using (FileStream f = File.OpenRead(dataPath))
        {
            var fmt = Parse(datatype, nameof(path));
            CheckKind<T>(fmt, datatype, nameof(path));
            long size = fmt.PartBytes * (fmt.IsComplex ? 2 : 1);
            if (f.Length % size != 0)
                throw new ArgumentException($"{f.Length} bytes is not a whole number of {datatype} samples", nameof(path));
            long total = f.Length / size;
            if (total % n != 0)
                throw new ArgumentException($"{total} samples is not a whole number of {n}-channel frames", nameof(path));
            frames = total / n;
            if (first > frames)
                throw new ArgumentOutOfRangeException(nameof(start), $"start {first} is past the {frames} samples of each channel");
            m = Math.Min(count ?? long.MaxValue, frames - first);
            samples = DecodeSamples<T>(ReadAt(f, first * n * size, checked((int)(m * n * size))), datatype);
        }
        if (first > 0 || m < frames)
        {
            long end = first + m;
            var kept = new List<object?>();
            foreach (var x in ((List<object?>)annotations!).Cast<Dictionary<string, object?>>())
            {
                long at = Convert.ToInt64(x["core:sample_start"], CultureInfo.InvariantCulture);
                if (first <= at && (end == frames || at < end))
                {
                    var y = (Dictionary<string, object?>)Copy(x)!;
                    y["core:sample_start"] = at - first;
                    kept.Add(y);
                }
            }
            annotations = kept;
            if (kept.Count > 0)
                metadata[AnnotationsKey] = kept;
            else
                metadata.Remove(AnnotationsKey);
            timeOrigin += first / rate;
        }
        if (mode == SigmfRead.Captures)
            return Segments(samples, starts, freqs, (List<object?>)annotations!, metadata, nameof(path), first, frames,
                s => new(s.Samples, rate, s.Frequency, wholeOrigin + s.Start / rate, (string?)units, ohms, s.Metadata));
        var result = new List<Signal<T>>(n);
        for (int ch = 0; ch < n; ch++)
        {
            var x = new T[samples.Length / n];
            for (int k = 0; k < x.Length; k++)
                x[k] = samples[k * n + ch];
            result.Add(new Signal<T>(x, rate, frequency, timeOrigin, (string?)units, ohms,
                (Dictionary<string, object?>)Copy(metadata)!));
        }
        return result;
    }

    /// <summary>Splits a recording's samples at its capture starts (conventions: Signal files, Captures): samples
    /// <paramref name="first"/> on of its <paramref name="frames"/>, with annotations counted from
    /// <paramref name="first"/> (ADR 0961); make gets each segment's first sample counted from the file's start.</summary>
    private static List<Signal<T>> Segments<T>(T[] samples, List<long> starts, List<double> freqs, List<object?> annotations,
        Dictionary<string, object?> metadata, string param, long first, long frames,
        Func<(T[] Samples, long Start, double Frequency, Dictionary<string, object?> Metadata), Signal<T>> make)
        where T : struct
    {
        if (starts.Count == 0)
            (starts, freqs) = ([0], [0.0]);
        if (starts[0] != 0)
            throw new ArgumentException("the first capture must start at sample 0", param);
        for (int j = 1; j < starts.Count; j++)
            if (starts[j] <= starts[j - 1])
                throw new ArgumentException("each capture must start after the one before", param);
        if (starts[^1] > frames)
            throw new ArgumentException($"a capture starts past the last of {frames} samples", param);
        // The captures in effect from the range's start to its end, cut to it, positions counted from its start;
        // through the last capture when the range runs to the end (ADR 0961).
        long end = first + samples.Length;
        int j0 = starts.FindLastIndex(a => a <= first);
        int j1 = end == frames ? starts.Count - 1 : Math.Max(j0, starts.FindLastIndex(a => a < end));
        var result = new List<Signal<T>>(j1 - j0 + 1);
        for (int j = j0; j <= j1; j++)
        {
            long a = Math.Max(starts[j], first) - first;
            long b = (j + 1 < starts.Count ? Math.Min(starts[j + 1], end) : end) - first;
            bool last = j == j1;
            var md = (Dictionary<string, object?>)Copy(metadata)!;
            md.Remove(AnnotationsKey);
            var mine = new List<object?>();
            foreach (var x in annotations.Cast<Dictionary<string, object?>>())
            {
                long at = Convert.ToInt64(x["core:sample_start"], CultureInfo.InvariantCulture);
                if (a <= at && (last || at < b))
                {
                    var y = (Dictionary<string, object?>)Copy(x)!;
                    y["core:sample_start"] = at - a;
                    mine.Add(y);
                }
            }
            if (mine.Count > 0)
                md[AnnotationsKey] = mine;
            result.Add(make((samples[(int)a..(int)b], first + a, freqs[j], md)));
        }
        return result;
    }

    /// <summary>A deep copy of a JSON value, so channels read from one recording share no lists or objects.</summary>
    private static object? Copy(object? v) => v switch
    {
        List<object?> l => l.Select(Copy).ToList(),
        Dictionary<string, object?> d => d.ToDictionary(kv => kv.Key, kv => Copy(kv.Value)),
        _ => v,
    };

    /// <summary><paramref name="s"/>, or an exception if it has a lone surrogate (not valid Unicode).</summary>
    private static string Text(string s, string where, string? param, bool read = false)
    {
        for (int i = 0; i < s.Length; i++)
        {
            if (char.IsHighSurrogate(s[i]) && i + 1 < s.Length && char.IsLowSurrogate(s[i + 1]))
                i++;
            else if (char.IsSurrogate(s[i]))
                throw read
                    ? new JsonException($"{where} is not valid Unicode (a lone surrogate)")
                    : new ArgumentException($"{where}: not valid Unicode (a lone surrogate)", param);
        }
        return s;
    }

    private static Dictionary<string, object?> Obj(object? v, string what, string param) =>
        v as Dictionary<string, object?> ?? throw new ArgumentException($"{what} must be a JSON object", param);

    private static double Num(object? v, string what, string param) => v switch
    {
        long l => l,
        double d when double.IsFinite(d) => d,
        _ => throw new ArgumentException($"{what} must be a finite number", param),
    };

    /// <summary>JSON to plain values: string, bool, null, long (no fraction or exponent), double,
    /// List, Dictionary. Duplicate keys are an error.</summary>
    private static object? ToValue(JsonElement e)
    {
        switch (e.ValueKind)
        {
            case JsonValueKind.Object:
                var map = new Dictionary<string, object?>();
                foreach (var p in e.EnumerateObject())
                    if (!map.TryAdd(Text(p.Name, "a key", null, read: true), ToValue(p.Value)))
                        throw new JsonException($"duplicate JSON key '{p.Name}'");
                return map;
            case JsonValueKind.Array:
                return e.EnumerateArray().Select(ToValue).ToList();
            case JsonValueKind.String:
                return Text(e.GetString()!, "a string", null, read: true);
            case JsonValueKind.True:
                return true;
            case JsonValueKind.False:
                return false;
            case JsonValueKind.Number:
                if (e.GetRawText().AsSpan().IndexOfAny(".eE") < 0)
                    return e.TryGetInt64(out long l) ? l : throw new JsonException("an integer is outside the signed 64-bit range");
                double d = e.GetDouble();
                return double.IsFinite(d) ? d : throw new JsonException($"a number overflows a double: {e.GetRawText()}");
            default:
                return null;
        }
    }

    private static readonly byte[] GuidTail = Convert.FromHexString("000000001000800000AA00389B71");

    private static int WavBits(string? format) => format switch
    {
        "u8" => 8,
        "i16" => 16,
        "i24" => 24,
        "i32" or "f32" => 32,
        "f64" => 64,
        _ => 0,
    };

    /// <summary>Writes one real signal as a mono WAV file (conventions: Signal files, WAV).</summary>
    /// <param name="path">The file to write.</param>
    /// <param name="signal">The signal; only its samples and sample rate are stored.</param>
    /// <param name="sampleFormat"><c>u8</c>, <c>i16</c>, <c>i24</c>, <c>i32</c> (PCM), <c>f32</c> or <c>f64</c> (IEEE float).</param>
    /// <param name="info">Text tags, as for the multi-channel overload.</param>
    /// <param name="cues">Cue points, as for the multi-channel overload.</param>
    public static void WriteWav(string path, Signal<double> signal, string sampleFormat = "f32",
        IEnumerable<KeyValuePair<string, string>>? info = null, IReadOnlyList<(long Position, long Length, string Label)>? cues = null)
    {
        ArgumentNullException.ThrowIfNull(signal);
        WriteWav(path, [signal], sampleFormat, info, cues, nameof(signal));
    }

    /// <summary>Writes real signals, one per channel, as a PCM or IEEE float WAV file (conventions: Signal files, WAV).
    /// Only the samples, the sample rate and the text tags are stored.</summary>
    /// <param name="path">The file to write.</param>
    /// <param name="channels">One or more signals with the same length and the same whole-number sample rate.</param>
    /// <param name="sampleFormat"><c>u8</c>, <c>i16</c>, <c>i24</c>, <c>i32</c> (PCM), <c>f32</c> or <c>f64</c> (IEEE float).</param>
    /// <param name="info">Text tags in order, written as a <c>LIST</c>/<c>INFO</c> chunk after the data: IDs of four
    /// characters from A-Z and 0-9, each once, to printable ASCII text (ADR 0091). None or empty writes no chunk.</param>
    /// <param name="cues">Cue points in order, written as a <c>cue </c> chunk after the data, with a <c>LIST</c>/<c>adtl</c>
    /// chunk for the non-empty labels and non-zero lengths: each a position in frames, a length in frames (0 for a point;
    /// position + length at most the signal length) and a printable ASCII label (ADR 0094, 0095). None or empty writes
    /// no chunk.</param>
    public static void WriteWav(string path, IReadOnlyList<Signal<double>> channels, string sampleFormat = "f32",
        IEnumerable<KeyValuePair<string, string>>? info = null, IReadOnlyList<(long Position, long Length, string Label)>? cues = null) =>
        WriteWav(path, channels, sampleFormat, info, cues, nameof(channels));

    // name: the caller's parameter for the samples, signal or channels, in the errors one signal can
    // raise (ADR 0854)
    private static void WriteWav(string path, IReadOnlyList<Signal<double>> channels, string sampleFormat,
        IEnumerable<KeyValuePair<string, string>>? info, IReadOnlyList<(long Position, long Length, string Label)>? cues, string name)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        byte[] tags = WavInfoChunk(info);
        ArgumentNullException.ThrowIfNull(channels);
        int bits = WavBits(sampleFormat);
        if (bits == 0)
            throw new ArgumentException($"unknown WAV sample format '{sampleFormat}'", nameof(sampleFormat));
        if (channels.Count == 0 || channels.Any(s => s is null))
            throw new ArgumentException("channels must be one signal or a non-empty list of them", nameof(channels));
        double rate = channels[0].SampleRate;
        int n = channels[0].Length, nch = channels.Count, w = bits / 8;
        if (channels.Any(s => s.SampleRate != rate || s.Length != n))
            throw new ArgumentException("every channel must have the same sample rate and length", nameof(channels));
        if (rate != Math.Floor(rate) || rate > uint.MaxValue)
            throw new ArgumentException("the sample rate must be a whole number of hertz below 2^32", name);
        bool isFloat = sampleFormat[0] == 'f';
        long block = (long)nch * w;
        if (block > ushort.MaxValue)
            throw new ArgumentException("too many channels: the block align must fit 16 bits", nameof(channels));
        if ((long)rate * block > uint.MaxValue)
            throw new ArgumentException("the byte rate (sample rate x block align) must fit 32 bits", name);
        tags = [.. WavCueChunks(cues, n), .. tags];
        long nbytes = n * block;
        long riffSize = 4 + (isFloat ? 38 : 24) + 8 + nbytes + nbytes % 2 + tags.Length;
        if (riffSize > uint.MaxValue)
            throw new ArgumentException("too many samples for a WAV file", name);
        byte[] data = WavEncode(channels, bits, sampleFormat, name);
        using var ms = new MemoryStream();
        using (var bw = new BinaryWriter(ms, System.Text.Encoding.ASCII, leaveOpen: true))
        {
            bw.Write("RIFF"u8);
            bw.Write((uint)riffSize);
            bw.Write("WAVE"u8);
            bw.Write("fmt "u8);
            bw.Write(isFloat ? 18 : 16);
            bw.Write((ushort)(isFloat ? 3 : 1));
            bw.Write((ushort)nch);
            bw.Write((uint)rate);
            bw.Write((uint)(rate * block));
            bw.Write((ushort)block);
            bw.Write((ushort)bits);
            if (isFloat)
            {
                bw.Write((ushort)0);
                bw.Write("fact"u8);
                bw.Write(4);
                bw.Write((uint)n);
            }
            bw.Write("data"u8);
            bw.Write((uint)nbytes);
            bw.Write(data);
            if (nbytes % 2 == 1)
                bw.Write((byte)0);
            bw.Write(tags);
        }
        File.WriteAllBytes(path, ms.ToArray());
    }

    /// <summary>Adds samples to the end of a one-channel SigMF recording's data file, as the multi-channel overload
    /// does (conventions: Signal files, SigMF, Appending; ADR 0960).</summary>
    /// <typeparam name="T"><c>double</c> or <see cref="Complex"/>, the kind of the recording's datatype.</typeparam>
    /// <param name="path">The base path, or either file's name.</param>
    /// <param name="signal">The samples to add, at the recording's sample rate and center frequency.</param>
    /// <exception cref="ArgumentException">The recording is not one <see cref="ReadSigmfChannels{T}"/> reads, has a
    /// <c>core:sha512</c>, or the signal does not match it; the recording is left as it was.</exception>
    public static void AppendSigmf<T>(string path, Signal<T> signal) where T : struct
    {
        ArgumentNullException.ThrowIfNull(signal);
        AppendSigmf(path, [signal]);
    }

    /// <summary>Adds samples to the end of a SigMF recording's data file in its own datatype, one signal per channel,
    /// interleaved as <see cref="WriteSigmfChannels{T}"/> writes them (conventions: Signal files, SigMF, Appending;
    /// ADR 0960). The metadata file is not changed, so the samples join the last capture. Nothing is changed when a
    /// check fails.</summary>
    /// <typeparam name="T"><c>double</c> or <see cref="Complex"/>, the kind of the recording's datatype.</typeparam>
    /// <param name="path">The base path, or either file's name.</param>
    /// <param name="channels">As many signals as the recording has channels, of one length, each with the
    /// recording's sample rate and center frequency. Their time origin, units, impedance and metadata are not
    /// compared.</param>
    /// <exception cref="ArgumentException">The recording is not one <see cref="ReadSigmfChannels{T}"/> reads, has a
    /// <c>core:sha512</c>, or the channels do not match it; the recording is left as it was.</exception>
    public static void AppendSigmf<T>(string path, IReadOnlyList<Signal<T>> channels) where T : struct
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        ArgumentNullException.ThrowIfNull(channels);
        if (channels.Count == 0 || channels.Any(s => s is null))
            throw new ArgumentException("channels must be one signal or a non-empty list of them", nameof(channels));
        int length = channels[0].Length;
        if (channels.Any(s => s.Length != length))
            throw new ArgumentException("every channel must have the same length", nameof(channels));
        var rec = ReadSigmfCore<T>(path, SigmfRead.Channels, 0, 0);
        if (channels.Count != rec.Count)
            throw new ArgumentException($"the recording has {rec.Count} channels, not {channels.Count}", nameof(channels));
        foreach (var s in channels)
        {
            if (s.SampleRate != rec[0].SampleRate)
                throw new ArgumentException(string.Create(CultureInfo.InvariantCulture,
                    $"the sample rate {s.SampleRate} is not the recording's"), nameof(channels));
            if (s.CenterFrequency != rec[0].CenterFrequency)
                throw new ArgumentException(string.Create(CultureInfo.InvariantCulture,
                    $"the center frequency {s.CenterFrequency} is not the recording's"), nameof(channels));
        }
        if ((long)length * channels.Count > Array.MaxLength)
            throw new ArgumentException("the channels hold too many samples for one array", nameof(channels));
        var (metaPath, dataPath) = Files(path);
        string datatype;
        using (var json = JsonDocument.Parse(File.ReadAllBytes(metaPath), new JsonDocumentOptions { MaxDepth = MaxDepth }))
        {
            var global = json.RootElement.GetProperty("global");
            if (global.TryGetProperty("core:sha512", out _))
                throw new ArgumentException("appending would leave core:sha512 wrong", nameof(path));
            datatype = global.GetProperty("core:datatype").GetString()!;
        }
        var frames = new T[length * channels.Count];
        for (int c = 0; c < channels.Count; c++)
        {
            var x = channels[c].Samples;
            for (int k = 0; k < length; k++)
                frames[(k * channels.Count) + c] = x[k];
        }
        byte[] data = typeof(T) == typeof(Complex)
            ? EncodeSamples(MemoryMarshal.Cast<T, Complex>(frames.AsSpan()), datatype)
            : EncodeSamples(MemoryMarshal.Cast<T, double>(frames.AsSpan()), datatype);
        using var f = new FileStream(dataPath, FileMode.Append, FileAccess.Write);
        f.Write(data);
    }

    /// <summary>Adds frames to the end of a mono WAV file's <c>data</c> chunk (conventions: Signal files, WAV,
    /// Appending; ADR 0958), as the multi-channel overload does.</summary>
    /// <param name="path">The file to add to.</param>
    /// <param name="signal">The samples to add, at the file's sample rate.</param>
    /// <exception cref="ArgumentException">The file is not one <see cref="ReadWav"/> reads, the signal does not
    /// match it, or the file would grow past the 32-bit sizes; the file is left as it was.</exception>
    public static void AppendWav(string path, Signal<double> signal)
    {
        ArgumentNullException.ThrowIfNull(signal);
        AppendWav(path, [signal], nameof(signal));
    }

    /// <summary>Adds frames to the end of a WAV file's <c>data</c> chunk in the file's own sample format, one signal
    /// per channel (conventions: Signal files, WAV, Appending; ADR 0958). Chunks after <c>data</c> are kept after
    /// the new samples; the <c>data</c>, RIFF and <c>fact</c> sizes are rewritten. Nothing is changed when a check
    /// fails.</summary>
    /// <param name="path">The file to add to.</param>
    /// <param name="channels">As many signals as the file has channels, with the same length and the file's sample
    /// rate.</param>
    /// <exception cref="ArgumentException">The file is not one <see cref="ReadWav"/> reads, the channels do not
    /// match it, or the file would grow past the 32-bit sizes; the file is left as it was.</exception>
    public static void AppendWav(string path, IReadOnlyList<Signal<double>> channels) =>
        AppendWav(path, channels, nameof(channels));

    private static void AppendWav(string path, IReadOnlyList<Signal<double>> channels, string name)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        ArgumentNullException.ThrowIfNull(channels);
        if (channels.Count == 0 || channels.Any(s => s is null))
            throw new ArgumentException("channels must be one signal or a non-empty list of them", nameof(channels));
        double rate = channels[0].SampleRate;
        int n = channels[0].Length;
        if (channels.Any(s => s.SampleRate != rate || s.Length != n))
            throw new ArgumentException("every channel must have the same sample rate and length", nameof(channels));
        using var f = new FileStream(path, FileMode.Open, FileAccess.ReadWrite);
        WavLayout l = WavHead(f, message => new ArgumentException(message, nameof(path)));
        if (channels.Count != l.Channels)
            throw new ArgumentException($"the file has {l.Channels} channels, not {channels.Count}", nameof(channels));
        if (rate != l.Rate)
            throw new ArgumentException(string.Create(CultureInfo.InvariantCulture,
                $"the sample rate {rate} is not the file's {l.Rate}"), name);
        string format = l.Tag == 3 ? $"f{l.Bits}" : l.Bits == 8 ? "u8" : $"i{l.Bits}";
        byte[] data = WavEncode(channels, l.Bits, format, name);
        long end = l.DataStart + l.DataLength;
        long tailAt = Math.Min(end + (l.DataLength % 2), f.Length);
        long size = l.DataLength + data.Length;
        long total = end + data.Length + (size % 2) + f.Length - tailAt;
        if (size > uint.MaxValue || total - 8 > uint.MaxValue)
            throw new ArgumentException("too many samples for a WAV file", name);
        byte[] tail = ReadAt(f, tailAt, checked((int)(f.Length - tailAt)));
        f.Position = end;
        f.Write(data);
        if (size % 2 == 1)
            f.WriteByte(0);
        f.Write(tail);
        WriteUInt32At(f, l.DataStart - 4, (uint)size);
        if (l.FactAt >= 0)
            WriteUInt32At(f, l.FactAt, (uint)((l.DataLength / l.Block) + n));
        WriteUInt32At(f, 4, (uint)(total - 8));
    }

    private static void WriteUInt32At(FileStream f, long pos, uint value)
    {
        Span<byte> b = stackalloc byte[4];
        BinaryPrimitives.WriteUInt32LittleEndian(b, value);
        f.Position = pos;
        f.Write(b);
    }

    /// <summary>The samples of <paramref name="channels"/> interleaved frame by frame in a <paramref name="bits"/>-bit
    /// format, float for <c>f32</c> and <c>f64</c>; name: the caller's parameter for the samples.</summary>
    private static byte[] WavEncode(IReadOnlyList<Signal<double>> channels, int bits, string sampleFormat, string name)
    {
        int n = channels[0].Length, nch = channels.Count, w = bits / 8;
        bool isFloat = sampleFormat[0] == 'f';
        var data = new byte[ByteCount((long)n * nch, w, name)];
        double scale = Math.ScaleB(1.0, bits - 1);
        for (int c = 0; c < nch; c++)
        {
            ReadOnlySpan<double> x = channels[c].Samples;
            for (int i = 0; i < n; i++)
            {
                Span<byte> b = data.AsSpan((i * nch + c) * w, w);
                double v = x[i];
                if (isFloat)
                {
                    if (bits == 64) BinaryPrimitives.WriteDoubleLittleEndian(b, v);
                    else BinaryPrimitives.WriteSingleLittleEndian(b, (float)v);
                    continue;
                }
                if (!double.IsFinite(v))
                    throw new ArgumentException($"{sampleFormat} cannot hold non-finite samples", name);
                double code = Math.Round(v * scale, MidpointRounding.ToEven);
                if (code < -scale || code > scale - 1)
                    throw new ArgumentException($"a sample is outside the range of {sampleFormat} (full scale is 1.0)", name);
                int k = (int)code;
                switch (bits)
                {
                    case 8: b[0] = (byte)(k + 128); break;
                    case 16: BinaryPrimitives.WriteInt16LittleEndian(b, (short)k); break;
                    case 24: b[0] = (byte)k; b[1] = (byte)(k >> 8); b[2] = (byte)(k >> 16); break;
                    default: BinaryPrimitives.WriteInt32LittleEndian(b, k); break;
                }
            }
        }
        return data;
    }

    /// <summary>The <c>cue </c> chunk and <c>LIST</c>/<c>adtl</c> labels and regions for <paramref name="cues"/>, or
    /// nothing when it is empty.</summary>
    private static byte[] WavCueChunks(IReadOnlyList<(long Position, long Length, string Label)>? cues, int frames)
    {
        if (cues is null || cues.Count == 0)
            return [];
        var points = new MemoryStream();
        var labels = new MemoryStream();
        Span<byte> point = stackalloc byte[24];
        for (int i = 0; i < cues.Count; i++)
        {
            (long pos, long length, string label) = cues[i];
            uint id = (uint)(i + 1);
            if (pos < 0 || pos > frames)
                throw new ArgumentException($"cue position {pos} must be a whole number from 0 to {frames}", nameof(cues));
            if (length < 0 || length > frames - pos)
                throw new ArgumentException($"cue length {length} must be a whole number from 0 to {frames - pos}", nameof(cues));
            if (label is null || label.Any(c => c is < ' ' or > '~'))
                throw new ArgumentException($"cue label '{label}' must be printable ASCII text", nameof(cues));
            BinaryPrimitives.WriteUInt32LittleEndian(point, id);
            BinaryPrimitives.WriteUInt32LittleEndian(point[4..], (uint)pos);
            "data"u8.CopyTo(point[8..]);
            BinaryPrimitives.WriteUInt32LittleEndian(point[12..], 0);
            BinaryPrimitives.WriteUInt32LittleEndian(point[16..], 0);
            BinaryPrimitives.WriteUInt32LittleEndian(point[20..], (uint)pos);
            points.Write(point);
            if (label.Length > 0)
            {
                byte[] body = new byte[4 + label.Length + 1];
                BinaryPrimitives.WriteUInt32LittleEndian(body, id);
                System.Text.Encoding.ASCII.GetBytes(label).CopyTo(body, 4);
                labels.Write(RiffChunk("labl"u8, body));
            }
            if (length > 0)
            {
                byte[] body = new byte[20]; // ID, length, purpose; country, language, dialect, code page 0
                BinaryPrimitives.WriteUInt32LittleEndian(body, id);
                BinaryPrimitives.WriteUInt32LittleEndian(body.AsSpan(4), (uint)length);
                "rgn "u8.CopyTo(body.AsSpan(8));
                labels.Write(RiffChunk("ltxt"u8, body));
            }
        }
        byte[] count = new byte[4];
        BinaryPrimitives.WriteUInt32LittleEndian(count, (uint)cues.Count);
        byte[] cue = RiffChunk("cue "u8, [.. count, .. points.ToArray()]);
        return labels.Length == 0 ? cue : [.. cue, .. RiffChunk("LIST"u8, [.. "adtl"u8, .. labels.ToArray()])];
    }

    /// <summary>A RIFF chunk: the ID, the 32-bit size, the body and a zero pad byte when the size is odd.</summary>
    private static byte[] RiffChunk(ReadOnlySpan<byte> id, byte[] body)
    {
        byte[] chunk = new byte[8 + body.Length + body.Length % 2];
        id.CopyTo(chunk);
        BinaryPrimitives.WriteUInt32LittleEndian(chunk.AsSpan(4), (uint)body.Length);
        body.CopyTo(chunk, 8);
        return chunk;
    }

    /// <summary>The <c>LIST</c>/<c>INFO</c> chunk for <paramref name="info"/>, or nothing when it is empty.</summary>
    private static byte[] WavInfoChunk(IEnumerable<KeyValuePair<string, string>>? info)
    {
        if (info is null)
            return [];
        var subs = new MemoryStream();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        Span<byte> size = stackalloc byte[4];
        foreach ((string id, string text) in info)
        {
            if (id is not { Length: 4 } || id.Any(c => c is not ((>= 'A' and <= 'Z') or (>= '0' and <= '9'))))
                throw new ArgumentException($"info ID '{id}' must be four characters from A-Z and 0-9", nameof(info));
            if (!seen.Add(id))
                throw new ArgumentException($"info ID '{id}' is used twice", nameof(info));
            if (text is null || text.Any(c => c is < ' ' or > '~'))
                throw new ArgumentException($"info['{id}'] must be printable ASCII text", nameof(info));
            subs.Write(System.Text.Encoding.ASCII.GetBytes(id));
            BinaryPrimitives.WriteUInt32LittleEndian(size, (uint)(text.Length + 1));
            subs.Write(size);
            subs.Write(System.Text.Encoding.ASCII.GetBytes(text));
            subs.WriteByte(0);
            if (text.Length % 2 == 0) // the body (text + NUL) is odd: pad it
                subs.WriteByte(0);
        }
        if (subs.Length == 0)
            return [];
        byte[] chunk = new byte[12 + subs.Length];
        "LIST"u8.CopyTo(chunk);
        BinaryPrimitives.WriteUInt32LittleEndian(chunk.AsSpan(4), (uint)(4 + subs.Length));
        "INFO"u8.CopyTo(chunk.AsSpan(8));
        subs.ToArray().CopyTo(chunk, 12);
        return chunk;
    }

    /// <summary>Reads the text tags of every <c>LIST</c>/<c>INFO</c> chunk in a WAV file, in file order, IDs and texts
    /// decoded byte for byte as Latin-1 (conventions: Signal files, WAV; ADR 0091).</summary>
    /// <param name="path">The file to read.</param>
    /// <returns>Each ID and its text.</returns>
    /// <exception cref="ArgumentException">The file is not a RIFF WAVE file, a chunk runs past its end, or an ID
    /// appears twice.</exception>
    public static OrderedDictionary<string, string> ReadWavInfo(string path)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        byte[] raw = File.ReadAllBytes(path);
        if (raw.Length < 12 || !raw.AsSpan(0, 4).SequenceEqual("RIFF"u8) || !raw.AsSpan(8, 4).SequenceEqual("WAVE"u8))
            throw new ArgumentException("not a RIFF WAVE file", nameof(path));
        var result = new OrderedDictionary<string, string>(StringComparer.Ordinal);
        foreach ((string id, int start, int end) in RiffWalk(raw, 12, raw.Length, "chunk", nameof(path)))
        {
            if (id != "LIST" || end - start < 4 || !raw.AsSpan(start, 4).SequenceEqual("INFO"u8))
                continue;
            foreach ((string key, int s, int e) in RiffWalk(raw, start + 4, end, "INFO subchunk", nameof(path)))
            {
                ReadOnlySpan<byte> body = raw.AsSpan(s, e - s);
                int nul = body.IndexOf((byte)0);
                if (!result.TryAdd(key, System.Text.Encoding.Latin1.GetString(nul < 0 ? body : body[..nul])))
                    throw new ArgumentException($"the info ID '{key}' appears twice", nameof(path));
            }
        }
        return result;
    }

    /// <summary>Reads the cue points of a WAV file's <c>cue </c> chunk, in its order, with their labels from
    /// <c>LIST</c>/<c>adtl</c> <c>labl</c> subchunks and their lengths from <c>ltxt</c> subchunks (conventions: Signal
    /// files, WAV; ADR 0094, 0095).</summary>
    /// <param name="path">The file to read.</param>
    /// <returns>Each point's position in frames from the start of the data, its length in frames (0 for none) and its
    /// label (empty for none).</returns>
    /// <exception cref="ArgumentException">The file is not a RIFF WAVE file with <c>fmt </c> and <c>data</c> chunks, or
    /// its cue points, labels or regions break the rules of ADR 0094 and 0095.</exception>
    public static IReadOnlyList<(long Position, long Length, string Label)> ReadWavCues(string path)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        byte[] raw = File.ReadAllBytes(path);
        ArgumentException Bad(string message) => new(message, nameof(path));
        uint U32(int i) => BinaryPrimitives.ReadUInt32LittleEndian(raw.AsSpan(i));
        if (raw.Length < 12 || !raw.AsSpan(0, 4).SequenceEqual("RIFF"u8) || !raw.AsSpan(8, 4).SequenceEqual("WAVE"u8))
            throw Bad("not a RIFF WAVE file");
        int? block = null;
        long? dataBytes = null;
        OrderedDictionary<uint, long>? points = null;
        var labels = new Dictionary<uint, string>();
        var lengths = new Dictionary<uint, long>();
        foreach ((string id, int start, int end) in RiffWalk(raw, 12, raw.Length, "chunk", nameof(path)))
        {
            if (id == "fmt " && block is null)
            {
                if (end - start < 16)
                    throw Bad("the fmt chunk is shorter than 16 bytes");
                block = BinaryPrimitives.ReadUInt16LittleEndian(raw.AsSpan(start + 12));
            }
            else if (id == "data" && dataBytes is null)
            {
                dataBytes = end - start;
            }
            else if (id == "cue ")
            {
                if (points is not null)
                    throw Bad("there are two cue chunks");
                points = [];
                if (end - start < 4)
                    throw Bad("the cue chunk is shorter than 4 bytes");
                long count = U32(start);
                if (end - start != 4 + 24 * count)
                    throw Bad($"the cue chunk is not 4 + 24 x {count} bytes");
                for (int k = 0; k < count; k++)
                {
                    int at = start + 4 + 24 * k;
                    uint cueId = U32(at);
                    if (!raw.AsSpan(at + 8, 4).SequenceEqual("data"u8) || U32(at + 12) != 0 || U32(at + 16) != 0)
                        throw Bad($"cue {cueId} does not point straight into the data chunk");
                    if (!points.TryAdd(cueId, U32(at + 20)))
                        throw Bad($"the cue ID {cueId} appears twice");
                }
            }
            else if (id == "LIST" && end - start >= 4 && raw.AsSpan(start, 4).SequenceEqual("adtl"u8))
            {
                foreach ((string sid, int s, int e) in RiffWalk(raw, start + 4, end, "adtl subchunk", nameof(path)))
                {
                    if (sid == "ltxt")
                    {
                        if (e - s < 20)
                            throw Bad("an ltxt subchunk is shorter than 20 bytes");
                        if (!lengths.TryAdd(U32(s), U32(s + 4)))
                            throw Bad($"cue {U32(s)} has two ltxt subchunks");
                        continue;
                    }
                    if (sid != "labl")
                        continue;
                    if (e - s < 4)
                        throw Bad("a labl subchunk is shorter than 4 bytes");
                    uint cueId = U32(s);
                    ReadOnlySpan<byte> text = raw.AsSpan(s + 4, e - s - 4);
                    int nul = text.IndexOf((byte)0);
                    if (!labels.TryAdd(cueId, System.Text.Encoding.Latin1.GetString(nul < 0 ? text : text[..nul])))
                        throw Bad($"cue {cueId} has two labels");
                }
            }
        }
        if (block is null)
            throw Bad("no fmt chunk");
        if (dataBytes is null)
            throw Bad("no data chunk");
        if (block == 0)
            throw Bad("the block align is 0");
        points ??= [];
        if (labels.Keys.Any(k => !points.ContainsKey(k)))
            throw Bad("a label names a cue ID with no cue point");
        if (lengths.Keys.Any(k => !points.ContainsKey(k)))
            throw Bad("an ltxt names a cue ID with no cue point");
        long frames = dataBytes.Value / block.Value;
        if (points.Values.Any(p => p > frames))
            throw Bad($"a cue point is past the last of {frames} frames");
        if (lengths.Any(kv => points[kv.Key] + kv.Value > frames))
            throw Bad($"a cue region runs past the last of {frames} frames");
        return [.. points.Select(kv => (kv.Value, lengths.GetValueOrDefault(kv.Key), labels.GetValueOrDefault(kv.Key, "")))];
    }

    /// <summary>(id, body start, body end) of each chunk from <paramref name="pos"/> until fewer than 8 bytes are left.</summary>
    private static List<(string Id, int Start, int End)> RiffWalk(byte[] raw, int pos, int stop, string what, string param)
    {
        var chunks = new List<(string, int, int)>();
        while ((long)pos + 8 <= stop)
        {
            string id = System.Text.Encoding.Latin1.GetString(raw, pos, 4);
            long size = BinaryPrimitives.ReadUInt32LittleEndian(raw.AsSpan(pos + 4));
            if (pos + 8 + size > stop)
                throw new ArgumentException($"the '{id}' {what} runs past its end", param);
            chunks.Add((id, pos + 8, (int)(pos + 8 + size)));
            long next = pos + 8 + size + (size % 2);
            if (next >= stop)
                break;
            pos = (int)next;
        }
        return chunks;
    }

    /// <summary>Reads a PCM or IEEE float WAV file as real signals, one per channel, in units <c>"FS"</c>
    /// (conventions: Signal files, WAV), or a range of its frames (ADR 0955).</summary>
    /// <param name="path">The file to read.</param>
    /// <param name="start">The first frame to read, at most the frame count; the frames before it are skipped.</param>
    /// <param name="count">How many frames to read, clipped at the end of the file; null reads to the end.</param>
    /// <returns>One signal per channel, all with the file's sample rate and time origin <paramref name="start"/>
    /// over it.</returns>
    /// <exception cref="ArgumentException">The file is not a WAV file this reads exactly, or the range is
    /// negative or starts past the end.</exception>
    public static Signal<double>[] ReadWav(string path, long start = 0, long? count = null)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        ArgumentOutOfRangeException.ThrowIfNegative(start);
        if (count is long c0)
            ArgumentOutOfRangeException.ThrowIfNegative(c0, nameof(count));
        using FileStream f = File.OpenRead(path);
        WavLayout l = WavHead(f, message => new ArgumentException(message, nameof(path)));
        (int tag, int nch, uint rate, int block, int bits) = (l.Tag, l.Channels, l.Rate, l.Block, l.Bits);
        long dataStart = l.DataStart, dataLength = l.DataLength;
        long total = dataLength / block;
        if (start > total)
            throw new ArgumentOutOfRangeException(nameof(start), $"start {start} is past the {total} frames");
        int frames = checked((int)Math.Min(count ?? long.MaxValue, total - start));
        byte[] raw = ReadAt(f, dataStart + (start * block), checked(frames * block));
        int w = bits / 8;
        double scale = Math.ScaleB(1.0, bits - 1);
        var result = new Signal<double>[nch];
        var x = new double[frames];
        for (int c = 0; c < nch; c++)
        {
            for (int i = 0; i < frames; i++)
            {
                ReadOnlySpan<byte> b = raw.AsSpan((i * nch + c) * w, w);
                x[i] = (tag, bits) switch
                {
                    (3, 32) => BinaryPrimitives.ReadSingleLittleEndian(b),
                    (3, _) => BinaryPrimitives.ReadDoubleLittleEndian(b),
                    (_, 8) => (b[0] - 128) / scale,
                    (_, 16) => BinaryPrimitives.ReadInt16LittleEndian(b) / scale,
                    (_, 24) => (b[0] | b[1] << 8 | (sbyte)b[2] << 16) / scale,
                    _ => BinaryPrimitives.ReadInt32LittleEndian(b) / scale,
                };
            }
            result[c] = new Signal<double>(x, rate, timeOrigin: (double)start / rate, units: "FS");
        }
        return result;
    }

    /// <summary>A checked WAV file's format, where its first <c>data</c> body starts and its size, and where the
    /// first <c>fact</c> body before it starts when it holds at least 4 bytes (otherwise −1).</summary>
    private readonly record struct WavLayout(int Tag, int Channels, uint Rate, int Block, int Bits, long DataStart,
        long DataLength, long FactAt);

    /// <summary>The layout of the WAV file <paramref name="f"/>, its chunks walked by seeking and its <c>fmt </c>
    /// checked as <see cref="ReadWav"/> checks it.</summary>
    private static WavLayout WavHead(FileStream f, Func<string, ArgumentException> bad)
    {
        long length = f.Length;
        byte[] head = ReadAt(f, 0, (int)Math.Min(12, length));
        if (head.Length < 12 || !head.AsSpan(0, 4).SequenceEqual("RIFF"u8) || !head.AsSpan(8, 4).SequenceEqual("WAVE"u8))
            throw bad("not a RIFF WAVE file");
        long pos = 12;
        byte[]? fmt = null;
        long dataStart, dataLength, factAt = -1;
        while (true)
        {
            if (pos + 8 > length)
                throw bad(fmt is null ? "no fmt chunk" : "no data chunk");
            byte[] h = ReadAt(f, pos, 8);
            ReadOnlySpan<byte> id = h.AsSpan(0, 4);
            uint size = BinaryPrimitives.ReadUInt32LittleEndian(h.AsSpan(4));
            long end = pos + 8 + size;
            if (end > length)
                throw bad($"the '{System.Text.Encoding.Latin1.GetString(id)}' chunk runs past the end of the file");
            if (id.SequenceEqual("data"u8))
            {
                if (fmt is null)
                    throw bad("the fmt chunk must come before the data chunk");
                (dataStart, dataLength) = (pos + 8, size);
                break;
            }
            if (id.SequenceEqual("fmt "u8) && fmt is null)
                fmt = ReadAt(f, pos + 8, (int)size);
            if (id.SequenceEqual("fact"u8) && factAt == -1)
                factAt = size >= 4 ? pos + 8 : -2;
            pos = end + size % 2;
        }
        if (fmt.Length < 16)
            throw bad("the fmt chunk is shorter than 16 bytes");
        int tag = BinaryPrimitives.ReadUInt16LittleEndian(fmt);
        int nch = BinaryPrimitives.ReadUInt16LittleEndian(fmt.AsSpan(2));
        uint rate = BinaryPrimitives.ReadUInt32LittleEndian(fmt.AsSpan(4));
        int block = BinaryPrimitives.ReadUInt16LittleEndian(fmt.AsSpan(12));
        int bits = BinaryPrimitives.ReadUInt16LittleEndian(fmt.AsSpan(14));
        if (tag == 0xFFFE)
        {
            if (fmt.Length < 40)
                throw bad("an extensible fmt chunk needs at least 40 bytes");
            ReadOnlySpan<byte> guid = fmt.AsSpan(24, 16);
            if (!guid[2..].SequenceEqual(GuidTail) || guid[1] != 0 || guid[0] is not (1 or 3))
                throw bad("the extensible sub-format is not PCM or IEEE float");
            tag = guid[0];
        }
        if (tag is not (1 or 3))
            throw bad($"WAV format {tag} is not PCM or IEEE float");
        if (tag == 1 ? bits is not (8 or 16 or 24 or 32) : bits is not (32 or 64))
            throw bad($"{bits}-bit {(tag == 1 ? "PCM" : "float")} is not supported");
        if (nch < 1 || rate < 1)
            throw bad("a WAV file needs at least one channel and a sample rate of at least 1");
        if (block != nch * bits / 8)
            throw bad($"block align {block} does not match {nch} channels of {bits} bits");
        if (dataLength % block != 0)
            throw bad($"{dataLength} data bytes is not a whole number of {block}-byte frames");
        return new WavLayout(tag, nch, rate, block, bits, dataStart, dataLength, Math.Max(factAt, -1));
    }

    // The n bytes of f from offset pos; the caller has checked they are in the file.
    private static byte[] ReadAt(FileStream f, long pos, int n)
    {
        var b = new byte[n];
        f.Position = pos;
        f.ReadExactly(b);
        return b;
    }

    private static readonly byte[] NpyMagic = [0x93, (byte)'N', (byte)'U', (byte)'M', (byte)'P', (byte)'Y'];

    /// <summary>Writes a real array as a NumPy <c>.npy</c> file of <c>'&lt;f8'</c>, in the layout <c>numpy.save</c>
    /// writes (conventions: Signal files, NumPy .npy).</summary>
    /// <param name="path">The file to write.</param>
    /// <param name="x">The values, NaN and infinities included.</param>
    public static void WriteNpy(string path, ReadOnlySpan<double> x)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        WriteNpyFile(path, "<f8", x.Length, Bytes1D(x, nameof(x)));
    }

    /// <summary>Writes a complex array as a NumPy <c>.npy</c> file of <c>'&lt;c16'</c>, in the layout <c>numpy.save</c>
    /// writes (conventions: Signal files, NumPy .npy).</summary>
    /// <param name="path">The file to write.</param>
    /// <param name="x">The values, real then imaginary part of each.</param>
    public static void WriteNpy(string path, ReadOnlySpan<Complex> x)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        WriteNpyFile(path, "<c16", x.Length, Bytes1D(x, nameof(x)));
    }

    /// <summary>Writes a real 2-D array as a NumPy <c>.npy</c> file of <c>'&lt;f8'</c> in C order, in the layout
    /// <c>numpy.save</c> writes (conventions: Signal files, NumPy .npy; ADR 0092).</summary>
    /// <param name="path">The file to write.</param>
    /// <param name="x">The values, row by row; NaN and infinities included.</param>
    public static void WriteNpy(string path, double[,] x)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        ArgumentNullException.ThrowIfNull(x);
        File.WriteAllBytes(path, NpyBytes("<f8", Shape2D(x), Bytes2D(x, 8, nameof(x))));
    }

    /// <summary>Writes a complex 2-D array as a NumPy <c>.npy</c> file of <c>'&lt;c16'</c> in C order, in the layout
    /// <c>numpy.save</c> writes (conventions: Signal files, NumPy .npy; ADR 0092).</summary>
    /// <param name="path">The file to write.</param>
    /// <param name="x">The values, row by row, real then imaginary part of each.</param>
    public static void WriteNpy(string path, Complex[,] x)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        ArgumentNullException.ThrowIfNull(x);
        File.WriteAllBytes(path, NpyBytes("<c16", Shape2D(x), Bytes2D(x, 16, nameof(x))));
    }

    /// <summary>Appends items to a 1-D NumPy <c>.npy</c> file in its own descr (<c>f8</c>, <c>f4</c>, <c>c16</c> or <c>c8</c>,
    /// either byte order), rewriting the header's shape in place (conventions: Signal files, NumPy .npy, Appending;
    /// ADR 0959). In a complex file the imaginary parts are 0.</summary>
    /// <param name="path">The file to grow.</param>
    /// <param name="x">The values, NaN and infinities included; a binary32 file rounds them to nearest, ties to even.</param>
    /// <exception cref="ArgumentException">The file is not one this appends to, or its header has no room for the new
    /// shape; the file is then unchanged.</exception>
    public static void AppendNpy(string path, ReadOnlySpan<double> x) => AppendNpy(path, 1, x.Length, 1, false, x.ToArray());

    /// <summary>Appends complex items to a 1-D complex NumPy <c>.npy</c> file, as
    /// <see cref="AppendNpy(string, ReadOnlySpan{double})"/> does (ADR 0959).</summary>
    /// <param name="path">The file to grow.</param>
    /// <param name="x">The values, real then imaginary part of each.</param>
    /// <exception cref="ArgumentException">The file is real, not one this appends to, or its header has no room for the
    /// new shape; the file is then unchanged.</exception>
    public static void AppendNpy(string path, ReadOnlySpan<Complex> x) =>
        AppendNpy(path, 1, x.Length, 1, true, MemoryMarshal.Cast<Complex, double>(x).ToArray());

    /// <summary>Appends rows to a 2-D C-order NumPy <c>.npy</c> file with as many columns, as
    /// <see cref="AppendNpy(string, ReadOnlySpan{double})"/> does (ADR 0959).</summary>
    /// <param name="path">The file to grow.</param>
    /// <param name="x">The rows, indexed [row, column].</param>
    /// <exception cref="ArgumentException">The file is in Fortran order, has other columns, is not one this appends to,
    /// or its header has no room for the new shape; the file is then unchanged.</exception>
    public static void AppendNpy(string path, double[,] x)
    {
        ArgumentNullException.ThrowIfNull(x);
        AppendNpy(path, 2, x.GetLength(0), x.GetLength(1), false, [.. x.Cast<double>()]);
    }

    /// <summary>Appends complex rows to a 2-D C-order complex NumPy <c>.npy</c> file with as many columns, as
    /// <see cref="AppendNpy(string, ReadOnlySpan{double})"/> does (ADR 0959).</summary>
    /// <param name="path">The file to grow.</param>
    /// <param name="x">The rows, indexed [row, column].</param>
    /// <exception cref="ArgumentException">The file is real, in Fortran order, has other columns, is not one this appends
    /// to, or its header has no room for the new shape; the file is then unchanged.</exception>
    public static void AppendNpy(string path, Complex[,] x)
    {
        ArgumentNullException.ThrowIfNull(x);
        AppendNpy(path, 2, x.GetLength(0), x.GetLength(1), true, [.. x.Cast<Complex>().SelectMany(z => new[] { z.Real, z.Imaginary })]);
    }

    /// <summary>Appends <paramref name="rows"/> rows of <paramref name="cols"/> items (items, in 1-D), given as
    /// <paramref name="parts"/>: one double per item, or real then imaginary part when <paramref name="isComplex"/>.</summary>
    private static void AppendNpy(string path, int ndim, long rows, long cols, bool isComplex, double[] parts)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        using var f = new FileStream(path, FileMode.Open, FileAccess.ReadWrite);
        NpyLayout l = NpyHead((at, n) => ReadUpTo(f, at, n), f.Length, message => new ArgumentException(message, nameof(path)), 0);
        string descr = string.Create(CultureInfo.InvariantCulture,
            $"{(l.Little ? '<' : '>')}{l.Kind}{l.PartSize * (l.IsComplex ? 2 : 1)}");
        if (l.Kind is not ('f' or 'c') || l.PartSize == 2)
            throw new ArgumentException($"appending to descr '{descr}' is not supported", nameof(path));
        if (l.Shape.Length != ndim)
            throw new ArgumentException(string.Create(CultureInfo.InvariantCulture,
                $"a {l.Shape.Length}-D file takes a {l.Shape.Length}-D x, not {ndim}-D"), nameof(path));
        if (ndim == 2 && l.Fortran)
            throw new ArgumentException("appending rows to a 2-D Fortran-order file is not supported", nameof(path));
        if (ndim == 2 && cols != l.Shape[1])
            throw new ArgumentException(string.Create(CultureInfo.InvariantCulture,
                $"the file has {l.Shape[1]} columns, not {cols}"), nameof(path));
        if (isComplex && !l.IsComplex)
            throw new ArgumentException("complex values cannot go into a real file", nameof(path));
        long total = l.Shape[0] + rows;
        if (ndim == 2 && total > NpyMaxDimension)
            throw new ArgumentException(string.Create(CultureInfo.InvariantCulture, $"{total} rows is beyond 2147483591"), nameof(path));
        string dims = ndim == 1
            ? string.Create(CultureInfo.InvariantCulture, $"({total},)")
            : string.Create(CultureInfo.InvariantCulture, $"({total}, {l.Shape[1]})");
        string text = $"{{'descr': '{descr}', 'fortran_order': {(l.Fortran ? "True" : "False")}, 'shape': {dims}, }}";
        int width = ReadUpTo(f, 6, 1)[0] == 1 ? 2 : 4;
        long size = l.Start - 8 - width;
        if (text.Length + 1 > size)
            throw new ArgumentException(string.Create(CultureInfo.InvariantCulture,
                $"the .npy header of {size} bytes has no room for {text}"), nameof(path));
        int perItem = isComplex ? 2 : 1, filePerItem = l.IsComplex ? 2 : 1;
        byte[] data = new byte[ByteCount((long)parts.Length / perItem * filePerItem, l.PartSize, "x")];
        for (int i = 0, k = 0; i < parts.Length / perItem; i++)
        {
            for (int p = 0; p < filePerItem; p++, k += l.PartSize)
            {
                double v = p < perItem ? parts[(i * perItem) + p] : 0.0;
                Span<byte> b = data.AsSpan(k, l.PartSize);
                if (l.PartSize == 8 && l.Little)
                    BinaryPrimitives.WriteDoubleLittleEndian(b, v);
                else if (l.PartSize == 8)
                    BinaryPrimitives.WriteDoubleBigEndian(b, v);
                else if (l.Little)
                    BinaryPrimitives.WriteSingleLittleEndian(b, (float)v);
                else
                    BinaryPrimitives.WriteSingleBigEndian(b, (float)v);
            }
        }
        f.Position = f.Length;
        f.Write(data);
        f.Position = 8 + width;
        f.Write(System.Text.Encoding.ASCII.GetBytes(text.PadRight((int)size - 1) + "\n"));
    }

    private static string Shape2D(Array x) =>
        string.Create(CultureInfo.InvariantCulture, $"({x.GetLength(0)}, {x.GetLength(1)})");

    /// <summary>The bytes of a rectangular array, which .NET stores row by row (C order); name: the caller's parameter
    /// for it.</summary>
    private static ReadOnlySpan<byte> Bytes2D(Array x, int itemSize, string name) =>
        MemoryMarshal.CreateReadOnlySpan(ref MemoryMarshal.GetArrayDataReference(x), ByteCount(x.LongLength, itemSize, name));

    /// <summary>The bytes of <paramref name="x"/>; name: the caller's parameter for it.</summary>
    private static ReadOnlySpan<byte> Bytes1D<T>(ReadOnlySpan<T> x, string name) where T : struct
    {
        ByteCount(x.Length, Unsafe.SizeOf<T>(), name);
        return MemoryMarshal.AsBytes(x);
    }

    /// <summary><paramref name="count"/> values of <paramref name="width"/> bytes as a byte count; past the largest
    /// array .NET makes, an <see cref="ArgumentException"/> on <paramref name="name"/>, the caller's parameter.</summary>
    private static int ByteCount(long count, long width, string name) =>
        count * width <= Array.MaxLength
            ? (int)(count * width)
            : throw new ArgumentException(string.Create(CultureInfo.InvariantCulture,
                $"{count} values of {width} bytes take more than the {Array.MaxLength} bytes one array holds"), name);

    private static void WriteNpyFile(string path, string descr, int n, ReadOnlySpan<byte> native) =>
        File.WriteAllBytes(path, NpyBytes(descr, n, native));

    private static byte[] NpyBytes(string descr, int n, ReadOnlySpan<byte> native) =>
        NpyBytes(descr, string.Create(CultureInfo.InvariantCulture, $"({n},)"), native);

    private static byte[] NpyBytes(string descr, string shape, ReadOnlySpan<byte> native)
    {
        string text = $"{{'descr': '{descr}', 'fortran_order': False, 'shape': {shape}, }}";
        byte[] file = new byte[128 + native.Length];
        NpyMagic.CopyTo(file, 0);
        file[6] = 1;
        BinaryPrimitives.WriteUInt16LittleEndian(file.AsSpan(8), 118);
        System.Text.Encoding.ASCII.GetBytes(text.PadRight(117) + "\n", file.AsSpan(10));
        Span<byte> data = file.AsSpan(128);
        native.CopyTo(data);
        if (!BitConverter.IsLittleEndian)
        {
            Span<long> words = MemoryMarshal.Cast<byte, long>(data);
            BinaryPrimitives.ReverseEndianness(words, words);
        }
        return file;
    }

    /// <summary>Reads a 1-D NumPy <c>.npy</c> file, versions 1.0 to 3.0, of binary64, binary32 or binary16
    /// floats or complex pairs in either byte order, widened exactly (conventions: Signal files, NumPy .npy;
    /// ADR 0088), or of 8- to 64-bit integers, read as doubles without scaling (ADR 0090). The header is
    /// parsed, never evaluated.</summary>
    /// <typeparam name="T"><see cref="double"/> for <c>f8</c>, <c>f4</c>, <c>f2</c> and the integers; <see cref="Complex"/> for
    /// <c>c16</c>, <c>c8</c>.</typeparam>
    /// <param name="path">The file to read.</param>
    /// <param name="start">The first item to read (ADR 0957): from 0 to the length.</param>
    /// <param name="count">How many items to read, clipped at the end; null reads to the end.</param>
    /// <returns>The values.</returns>
    /// <exception cref="ArgumentException">The file is not a <c>.npy</c> file of <typeparamref name="T"/> this reads, or
    /// the range is outside it.</exception>
    public static T[] ReadNpy<T>(string path, long start = 0, long? count = null) where T : struct
    {
        Array values = ReadNpyRange<T>(path, 1, start, count, out _, out _);
        return values as T[] ?? throw new ArgumentException(
            $"the file holds {(values is Complex[]? "complex" : "real")} values, not {typeof(T).Name}", nameof(path));
    }

    /// <summary>Rows (items, in 1-D) <paramref name="start"/> to <paramref name="start"/> + <paramref name="count"/> of a
    /// <c>.npy</c> file in file order, reading only their bytes (ADR 0957).</summary>
    private static Array ReadNpyRange<T>(string path, int ndim, long start, long? count, out long[] shape, out bool fortran)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        bool wantComplex = typeof(T) == typeof(Complex);
        if (!wantComplex && typeof(T) != typeof(double))
            throw new ArgumentException($"the element type must be double or Complex, not {typeof(T).Name}", nameof(T));
        ArgumentOutOfRangeException.ThrowIfNegative(start);
        if (count is long c0)
            ArgumentOutOfRangeException.ThrowIfNegative(c0, nameof(count));
        using FileStream f = File.OpenRead(path);
        NpyLayout l = NpyHead((at, n) => ReadUpTo(f, at, n), f.Length, message => new ArgumentException(message, nameof(path)), ndim);
        long rows = l.Shape[0];
        if (start > rows)
            throw new ArgumentOutOfRangeException(nameof(start), $"start {start} is past the {rows} {(ndim == 2 ? "rows" : "items")}");
        long m = Math.Min(count ?? long.MaxValue, rows - start);
        long columns = ndim == 2 ? l.Shape[1] : 1;
        shape = ndim == 2 ? [m, columns] : [m];
        fortran = l.Fortran;
        int item = l.PartSize * (l.IsComplex ? 2 : 1);
        if (!l.Fortran || ndim == 1)
            return DecodeNpy(ReadAt(f, l.Start + (start * columns * item), checked((int)(m * columns * item))), l);
        // A column's rows are contiguous in Fortran order: one read per column.
        var data = new byte[checked((int)(m * columns * item))];
        for (long c = 0; c < columns; c++)
            ReadAt(f, l.Start + (((c * rows) + start) * item), (int)(m * item)).CopyTo(data, c * m * item);
        return DecodeNpy(data, l);
    }

    /// <summary>Up to <paramref name="n"/> bytes from <paramref name="at"/>, fewer at the end of the file.</summary>
    private static byte[] ReadUpTo(FileStream f, long at, int n) => ReadAt(f, at, (int)Math.Clamp(f.Length - at, 0, n));

    /// <summary>Reads a 2-D NumPy <c>.npy</c> file of shape <c>(rows, columns)</c>, in either <c>fortran_order</c>, with
    /// the dtypes <see cref="ReadNpy{T}(string, long, long?)"/> reads (conventions: Signal files, NumPy .npy; ADR 0092).</summary>
    /// <typeparam name="T"><see cref="double"/> or <see cref="Complex"/>, as for <see cref="ReadNpy{T}(string, long, long?)"/>.</typeparam>
    /// <param name="path">The file to read.</param>
    /// <param name="start">The first row to read (ADR 0957): from 0 to the number of rows.</param>
    /// <param name="count">How many rows to read, clipped at the end; null reads to the end.</param>
    /// <returns>The values, indexed [row, column].</returns>
    /// <exception cref="ArgumentException">The file is not a 2-D <c>.npy</c> file of <typeparamref name="T"/> this reads,
    /// or the range is outside it.</exception>
    public static T[,] ReadNpy2D<T>(string path, long start = 0, long? count = null) where T : struct
    {
        Array values = ReadNpyRange<T>(path, 2, start, count, out long[] shape, out bool fortran);
        T[] flat = values as T[] ?? throw new ArgumentException(
            $"the file holds {(values is Complex[]? "complex" : "real")} values, not {typeof(T).Name}", nameof(path));
        return Reshape(flat, shape, fortran);
    }

    /// <summary>A 2-D array from its items in file order, C or Fortran (ADR 0092).</summary>
    private static T[,] Reshape<T>(T[] flat, long[] shape, bool fortran)
    {
        int rows = (int)shape[0], columns = (int)shape[1];
        var result = new T[rows, columns];
        for (int k = 0; k < flat.Length; k++)
        {
            if (fortran)
                result[k % rows, k / rows] = flat[k];
            else
                result[k / columns, k % columns] = flat[k];
        }
        return result;
    }

    /// <summary>A <c>.npz</c> member's values: 1-D as <see cref="ReadNpy{T}(string, long, long?)"/> reads them, 2-D as
    /// <see cref="ReadNpy2D{T}(string, long, long?)"/> does (ADR 0093).</summary>
    private static Array ParseNpzMember(byte[] raw, Func<string, ArgumentException> bad)
    {
        Array values = ParseNpy(raw, bad, 0, out long[] shape, out bool fortran);
        if (shape.Length == 1)
            return values;
        return values is Complex[] z ? Reshape(z, shape, fortran) : Reshape((double[])values, shape, fortran);
    }

    /// <summary>The largest 2-D dimension read: <see cref="Array.MaxLength"/>, written out so it cannot drift from the
    /// Python limit (ADR 0092).</summary>
    private const long NpyMaxDimension = 2147483591;

    /// <summary>The values in a 1-D <c>.npy</c> file's bytes: a <see cref="double"/>[] or a <see cref="Complex"/>[]
    /// (conventions: Signal files, NumPy .npy).</summary>
    private static Array ParseNpy(byte[] raw, Func<string, ArgumentException> bad) => ParseNpy(raw, bad, 1, out _, out _);

    /// <summary>The values in a <c>.npy</c> file's bytes in file order, for a shape of <paramref name="ndim"/> integers, or
    /// of 1 or 2 when <paramref name="ndim"/> is 0.</summary>
    private static Array ParseNpy(byte[] raw, Func<string, ArgumentException> bad, int ndim, out long[] shape, out bool fortran)
    {
        NpyLayout l = NpyHead((at, n) => raw.AsSpan((int)at, (int)Math.Clamp(raw.Length - at, 0, n)).ToArray(), raw.Length, bad, ndim);
        (shape, fortran) = (l.Shape, l.Fortran);
        return DecodeNpy(raw.AsSpan((int)l.Start), l);
    }

    /// <summary>Where a <c>.npy</c> file's data starts and how its items are laid out.</summary>
    private readonly record struct NpyLayout(long Start, long[] Shape, bool Fortran, char Kind, int PartSize, bool Little, bool IsComplex);

    /// <summary>The layout in a <paramref name="length"/>-byte <c>.npy</c> file's header, read through
    /// <paramref name="read"/> (up to n bytes at an offset), with the data's size checked against the shape.</summary>
    private static NpyLayout NpyHead(Func<long, int, byte[]> read, long length, Func<string, ArgumentException> bad, int ndim)
    {
        byte[] raw = read(0, 12);
        if (raw.Length < 8 || !raw.AsSpan(0, 6).SequenceEqual(NpyMagic))
            throw bad("not a .npy file");
        int width = (raw[6], raw[7]) switch
        {
            (1, 0) => 2,
            (2, 0) or (3, 0) => 4,
            _ => throw bad($".npy version {raw[6]}.{raw[7]} is not supported"),
        };
        if (length < 8 + width)
            throw bad("the .npy file ends inside its header length");
        long size = width == 2 ? BinaryPrimitives.ReadUInt16LittleEndian(raw.AsSpan(8)) : BinaryPrimitives.ReadUInt32LittleEndian(raw.AsSpan(8));
        long start = 8 + width + size;
        if (start > length)
            throw bad("the .npy header runs past the end of the file");
        ReadOnlySpan<byte> head = read(8 + width, (int)size);
        if (head.ContainsAnyInRange((byte)128, (byte)255))
            throw bad("the .npy header must be ASCII");
        Dictionary<string, object> d = new NpyHeader(System.Text.Encoding.ASCII.GetString(head), bad).Parse();
        if (d.Count != 3 || !d.TryGetValue("descr", out object? descr) || !d.TryGetValue("fortran_order", out object? order)
            || !d.TryGetValue("shape", out object? shapeValue))
            throw bad("the .npy header needs exactly descr, fortran_order and shape");
        // Floats, complex and integers (ADR 0088, ADR 0090); a one-byte integer has the byte order '|'.
        if (descr is not string { Length: >= 3 } ds
            || !(ds is "|i1" or "|u1" || (ds[0] is '<' or '>'
                && ds[1..] is "f8" or "f4" or "f2" or "c16" or "c8" or "i2" or "u2" or "i4" or "u4" or "i8" or "u8")))
            throw bad($"descr {descr} is not one ReadNpy reads");
        if (order is not bool isFortran)
            throw bad("fortran_order must be True or False");
        if (shapeValue is not long[] shp || (ndim == 0 ? shp.Length is not (1 or 2) : shp.Length != ndim))
            throw bad(ndim == 0 ? "only 1-D and 2-D arrays are read here"
                : string.Create(CultureInfo.InvariantCulture, $"only {ndim}-D arrays are read here"));
        if (shp.Length == 2 && shp.Max() > NpyMaxDimension)
            throw bad("the shape has a dimension beyond 2147483591");
        long count = shp.Aggregate(1L, (p, n) => p * n); // no overflow: two dimensions are below 2^31
        char kind = ds[1];
        bool isComplex = kind == 'c', little = ds[0] != '>';
        int partSize = int.Parse(ds.AsSpan(2), CultureInfo.InvariantCulture) / (isComplex ? 2 : 1); // bytes per part
        int parts = isComplex ? 2 : 1;
        long bytes = length - start;
        if (bytes % (partSize * parts) != 0 || bytes / (partSize * parts) != count)
            throw bad(string.Create(CultureInfo.InvariantCulture,
                $"{bytes} data bytes do not match shape ({string.Join(", ", shp)}{(ndim == 1 ? "," : "")})"));
        return new NpyLayout(start, shp, isFortran, kind, partSize, little, isComplex);
    }

    /// <summary>The items in <paramref name="src"/>, whole items of layout <paramref name="l"/>: a <see cref="double"/>[]
    /// or a <see cref="Complex"/>[].</summary>
    private static Array DecodeNpy(ReadOnlySpan<byte> src, NpyLayout l)
    {
        (char kind, int partSize, bool little) = (l.Kind, l.PartSize, l.Little);
        var values = new double[src.Length / partSize];
        for (int i = 0; i < values.Length; i++)
        {
            ReadOnlySpan<byte> b = src.Slice(i * partSize, partSize);
            values[i] = (kind, partSize, little) switch
            {
                ('f' or 'c', 8, true) => BinaryPrimitives.ReadDoubleLittleEndian(b),
                ('f' or 'c', 8, false) => BinaryPrimitives.ReadDoubleBigEndian(b),
                ('f' or 'c', 4, true) => BinaryPrimitives.ReadSingleLittleEndian(b),
                ('f' or 'c', 4, false) => BinaryPrimitives.ReadSingleBigEndian(b),
                ('f' or 'c', _, true) => (double)BinaryPrimitives.ReadHalfLittleEndian(b),
                ('f' or 'c', _, false) => (double)BinaryPrimitives.ReadHalfBigEndian(b),
                ('i', 1, _) => (sbyte)b[0],
                ('u', 1, _) => b[0],
                ('i', 2, true) => BinaryPrimitives.ReadInt16LittleEndian(b),
                ('i', 2, false) => BinaryPrimitives.ReadInt16BigEndian(b),
                ('u', 2, true) => BinaryPrimitives.ReadUInt16LittleEndian(b),
                ('u', 2, false) => BinaryPrimitives.ReadUInt16BigEndian(b),
                ('i', 4, true) => BinaryPrimitives.ReadInt32LittleEndian(b),
                ('i', 4, false) => BinaryPrimitives.ReadInt32BigEndian(b),
                ('u', 4, true) => BinaryPrimitives.ReadUInt32LittleEndian(b),
                ('u', 4, false) => BinaryPrimitives.ReadUInt32BigEndian(b),
                // (double) of a 64-bit integer rounds to nearest, ties to even (ADR 0090).
                ('i', _, true) => BinaryPrimitives.ReadInt64LittleEndian(b),
                ('i', _, false) => BinaryPrimitives.ReadInt64BigEndian(b),
                (_, _, true) => BinaryPrimitives.ReadUInt64LittleEndian(b),
                _ => BinaryPrimitives.ReadUInt64BigEndian(b),
            };
        }
        if (!l.IsComplex)
            return values;
        var z = new Complex[values.Length / 2];
        for (int i = 0; i < z.Length; i++)
            z[i] = new Complex(values[2 * i], values[(2 * i) + 1]);
        return z;
    }

    private static readonly uint[] Crc32Table = [.. Enumerable.Range(0, 256).Select(n =>
    {
        uint c = (uint)n;
        for (int k = 0; k < 8; k++)
            c = (c & 1) != 0 ? 0xEDB88320 ^ (c >> 1) : c >> 1;
        return c;
    })];

    /// <summary>The ZIP CRC-32 (reflected polynomial 0xEDB88320).</summary>
    private static uint Crc32(ReadOnlySpan<byte> data)
    {
        uint c = 0xFFFFFFFF;
        foreach (byte b in data)
            c = Crc32Table[(c ^ b) & 0xFF] ^ (c >> 8);
        return ~c;
    }

    /// <summary>Writes 1-D or 2-D arrays as a NumPy <c>.npz</c> archive: one uncompressed <c>&lt;key&gt;.npy</c>
    /// member each, in order (conventions: Signal files, NumPy .npz; ADRs 0089 and 0093).</summary>
    /// <param name="path">The file to write.</param>
    /// <param name="arrays">Names (1 to 250 printable ASCII characters, no <c>/</c> or <c>\</c>, each once)
    /// and their values, each a <see cref="double"/>[], <see cref="Complex"/>[], <see cref="double"/>[,] or
    /// <see cref="Complex"/>[,]; a 2-D value is written in C order.</param>
    public static void WriteNpz(string path, IEnumerable<KeyValuePair<string, Array>> arrays)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        ArgumentNullException.ThrowIfNull(arrays);
        var body = new MemoryStream();
        var central = new MemoryStream();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        Span<byte> h = stackalloc byte[46];
        foreach ((string key, Array x) in arrays)
        {
            if (key is null || key.Length is < 1 or > 250 || key.Any(c => c is < ' ' or > '~' or '/' or '\\'))
                throw new ArgumentException($"name '{key}' must be 1 to 250 printable ASCII characters, no / or \\", nameof(arrays));
            if (!seen.Add(key))
                throw new ArgumentException($"name '{key}' is used twice", nameof(arrays));
            if (seen.Count > 65535)
                throw new ArgumentException("an archive holds at most 65535 arrays", nameof(arrays));
            byte[] data = x switch
            {
                double[] r => NpyBytes("<f8", r.Length, Bytes1D<double>(r, nameof(arrays))),
                Complex[] z => NpyBytes("<c16", z.Length, Bytes1D<Complex>(z, nameof(arrays))),
                double[,] r2 => NpyBytes("<f8", Shape2D(r2), Bytes2D(r2, 8, nameof(arrays))),
                Complex[,] z2 => NpyBytes("<c16", Shape2D(z2), Bytes2D(z2, 16, nameof(arrays))),
                _ => throw new ArgumentException(
                    $"arrays['{key}'] must be a double[], Complex[], double[,] or Complex[,]", nameof(arrays)),
            };
            byte[] name = System.Text.Encoding.ASCII.GetBytes(key + ".npy");
            uint crc = Crc32(data), offset = (uint)body.Length;
            h.Clear();
            BinaryPrimitives.WriteUInt32LittleEndian(h, 0x04034B50);
            BinaryPrimitives.WriteUInt16LittleEndian(h[4..], 20);
            BinaryPrimitives.WriteUInt16LittleEndian(h[12..], 0x0021);
            BinaryPrimitives.WriteUInt32LittleEndian(h[14..], crc);
            BinaryPrimitives.WriteUInt32LittleEndian(h[18..], (uint)data.Length);
            BinaryPrimitives.WriteUInt32LittleEndian(h[22..], (uint)data.Length);
            BinaryPrimitives.WriteUInt16LittleEndian(h[26..], (ushort)name.Length);
            body.Write(h[..30]);
            body.Write(name);
            body.Write(data);
            h.Clear();
            BinaryPrimitives.WriteUInt32LittleEndian(h, 0x02014B50);
            BinaryPrimitives.WriteUInt16LittleEndian(h[4..], 20);
            BinaryPrimitives.WriteUInt16LittleEndian(h[6..], 20);
            BinaryPrimitives.WriteUInt16LittleEndian(h[14..], 0x0021);
            BinaryPrimitives.WriteUInt32LittleEndian(h[16..], crc);
            BinaryPrimitives.WriteUInt32LittleEndian(h[20..], (uint)data.Length);
            BinaryPrimitives.WriteUInt32LittleEndian(h[24..], (uint)data.Length);
            BinaryPrimitives.WriteUInt16LittleEndian(h[28..], (ushort)name.Length);
            BinaryPrimitives.WriteUInt32LittleEndian(h[42..], offset);
            central.Write(h);
            central.Write(name);
            if (body.Length + central.Length + 22 >= 1L << 32)
                throw new ArgumentException("the archive would reach 4 GiB, which needs ZIP64", nameof(arrays));
        }
        Span<byte> end = stackalloc byte[22];
        end.Clear();
        BinaryPrimitives.WriteUInt32LittleEndian(end, 0x06054B50);
        BinaryPrimitives.WriteUInt16LittleEndian(end[8..], (ushort)seen.Count);
        BinaryPrimitives.WriteUInt16LittleEndian(end[10..], (ushort)seen.Count);
        BinaryPrimitives.WriteUInt32LittleEndian(end[12..], (uint)central.Length);
        BinaryPrimitives.WriteUInt32LittleEndian(end[16..], (uint)body.Length);
        using var file = File.Create(path);
        body.WriteTo(file);
        central.WriteTo(file);
        file.Write(end);
    }

    /// <summary>Reads a NumPy <c>.npz</c> archive of stored or deflated <c>.npy</c> members, in member order. The
    /// ZIP is parsed here, not by <c>ZipArchive</c> (conventions: Signal files, NumPy .npz; ADR 0089).</summary>
    /// <param name="path">The file to read.</param>
    /// <returns>Each key and its values: a <see cref="double"/>[] or <see cref="Complex"/>[] for a 1-D member, a
    /// <see cref="double"/>[,] or <see cref="Complex"/>[,] for a 2-D one (ADR 0093).</returns>
    /// <exception cref="ArgumentException">The file is not a <c>.npz</c> archive this reads.</exception>
    public static OrderedDictionary<string, Array> ReadNpz(string path)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        byte[] raw = File.ReadAllBytes(path);
        ArgumentException Bad(string message) => new(message, nameof(path));
        ushort U16(long i) => BinaryPrimitives.ReadUInt16LittleEndian(raw.AsSpan((int)i));
        uint U32(long i) => BinaryPrimitives.ReadUInt32LittleEndian(raw.AsSpan((int)i));
        long at = -1;
        for (long i = raw.Length - 22; i >= Math.Max(0, raw.Length - 65557); i--)
        {
            if (U32(i) == 0x06054B50 && i + 22 + U16(i + 20) == raw.Length)
            {
                at = i;
                break;
            }
        }
        if (at < 0)
            throw Bad("not a ZIP archive: no end record");
        if (U16(at + 4) != 0 || U16(at + 6) != 0)
            throw Bad("multi-disk archives are not read");
        int count = U16(at + 10);
        if (U16(at + 8) != count)
            throw Bad("the end record's two member counts differ");
        long cdSize = U32(at + 12), cdAt = U32(at + 16);
        if (count == 0xFFFF || cdSize == 0xFFFFFFFF || cdAt == 0xFFFFFFFF)
            throw Bad("archives that need ZIP64 are not read");
        if (cdAt + cdSize > at)
            throw Bad("the central directory runs past the end record");
        var result = new OrderedDictionary<string, Array>(StringComparer.Ordinal);
        long p = cdAt, cdEnd = cdAt + cdSize;
        for (int m = 0; m < count; m++)
        {
            if (p + 46 > cdEnd || U32(p) != 0x02014B50)
                throw Bad("a central directory header is missing");
            int flags = U16(p + 8), method = U16(p + 10);
            uint crc = U32(p + 16);
            long csize = U32(p + 20), usize = U32(p + 24), offset = U32(p + 42);
            int nlen = U16(p + 28), xlen = U16(p + 30), clen = U16(p + 32);
            long nameEnd = p + 46 + nlen;
            if (nameEnd + xlen + clen > cdEnd)
                throw Bad("a central directory header runs past the directory");
            byte[] nameRaw = raw[(int)(p + 46)..(int)nameEnd];
            ReadOnlySpan<byte> extra = raw.AsSpan((int)nameEnd, xlen);
            p = nameEnd + xlen + clen;
            if ((flags & 1) != 0)
                throw Bad("encrypted members are not read");
            if (method is not (0 or 8))
                throw Bad(string.Create(CultureInfo.InvariantCulture, $"compression method {method} is not read (only stored and deflate)"));
            (usize, csize, offset) = Zip64Fields(extra, usize, csize, offset, Bad);
            string name;
            try
            {
                name = (flags & 0x800) != 0
                    ? new System.Text.UTF8Encoding(false, true).GetString(nameRaw)
                    : nameRaw.Any(b => b > 127) ? throw Bad("a member name is not valid text") : System.Text.Encoding.ASCII.GetString(nameRaw);
            }
            catch (System.Text.DecoderFallbackException)
            {
                throw Bad("a member name is not valid text");
            }
            if (!name.EndsWith(".npy", StringComparison.Ordinal) || name.Length == 4)
                throw Bad($"member '{name}' is not a .npy array");
            string key = name[..^4];
            if (result.ContainsKey(key))
                throw Bad($"the archive has '{key}' twice");
            if (offset + 30 > raw.Length || U32(offset) != 0x04034B50)
                throw Bad($"member '{name}' has no local header");
            long start = offset + 30 + U16(offset + 26) + U16(offset + 28);
            if (start + csize > raw.Length)
                throw Bad($"member '{name}' runs past the end of the file");
            byte[] data;
            if (method == 0)
            {
                data = raw[(int)start..(int)(start + csize)];
            }
            else
            {
                if (usize > int.MaxValue - 1)
                    throw Bad($"member '{name}' is too large");
                using var inflate = new System.IO.Compression.DeflateStream(
                    new MemoryStream(raw, (int)start, (int)csize), System.IO.Compression.CompressionMode.Decompress);
                var buffer = new byte[usize + 1];
                int got = 0;
                try
                {
                    for (int r; got < buffer.Length && (r = inflate.Read(buffer, got, buffer.Length - got)) > 0;)
                        got += r;
                }
                catch (InvalidDataException)
                {
                    throw Bad($"member '{name}' is not valid deflate data");
                }
                data = buffer[..got];
            }
            if (data.Length != usize)
                throw Bad(string.Create(CultureInfo.InvariantCulture, $"member '{name}' is not {usize} bytes"));
            if (Crc32(data) != crc)
                throw Bad($"member '{name}' fails its CRC-32");
            result.Add(key, ParseNpzMember(data, Bad));
        }
        return result;
    }

    /// <summary>Sizes and offset, with each 0xFFFFFFFF taken from the ZIP64 extra field (0x0001).</summary>
    private static (long USize, long CSize, long Offset) Zip64Fields(ReadOnlySpan<byte> extra, long usize, long csize, long offset,
        Func<string, ArgumentException> bad)
    {
        bool[] need = [usize == 0xFFFFFFFF, csize == 0xFFFFFFFF, offset == 0xFFFFFFFF];
        if (!need.Any(v => v))
            return (usize, csize, offset);
        for (int j = 0; j + 4 <= extra.Length;)
        {
            int tag = BinaryPrimitives.ReadUInt16LittleEndian(extra[j..]), size = BinaryPrimitives.ReadUInt16LittleEndian(extra[(j + 2)..]);
            if (tag == 1)
            {
                int available = j + 4 + size <= extra.Length ? size / 8 : 0, next = 0;
                long[] got = [usize, csize, offset];
                for (int k = 0; k < 3; k++)
                {
                    if (!need[k])
                        continue;
                    if (next >= available)
                        throw bad("the ZIP64 extra field is too short");
                    ulong v = BinaryPrimitives.ReadUInt64LittleEndian(extra[(j + 4 + (8 * next++))..]);
                    got[k] = v > int.MaxValue ? throw bad("a ZIP64 size or offset is too large") : (long)v;
                }
                return (got[0], got[1], got[2]);
            }
            j += 4 + size;
        }
        throw bad("a ZIP64 size or offset has no ZIP64 extra field");
    }

    /// <summary>The header grammar of conventions: Signal files, NumPy .npy. Values are strings, bools and
    /// <c>long[]</c> tuples.</summary>
    private sealed class NpyHeader(string s, Func<string, ArgumentException> bad)
    {
        private int _i;

        private ArgumentException Fail() => bad(string.Create(CultureInfo.InvariantCulture, $"the .npy header is not a dict this reader accepts (at {_i})"));

        private char Peek()
        {
            while (_i < s.Length && s[_i] is ' ' or '\t' or '\r' or '\n')
                _i++;
            return _i < s.Length ? s[_i] : '\0';
        }

        private void Take(char c)
        {
            if (Peek() != c || _i >= s.Length)
                throw Fail();
            _i++;
        }

        private string String()
        {
            char q = Peek();
            int j = q is '\'' or '"' ? s.IndexOf(q, _i + 1) : -1;
            if (j < 0 || s.AsSpan(_i + 1, j - _i - 1).Contains('\\'))
                throw Fail();
            string v = s[(_i + 1)..j];
            _i = j + 1;
            return v;
        }

        private long Integer()
        {
            Peek();
            int j = _i;
            long v = 0;
            while (j < s.Length && char.IsAsciiDigit(s[j]))
            {
                int digit = s[j] - '0';
                if (v > (long.MaxValue - digit) / 10)
                    throw bad("a .npy shape is too large");
                v = v * 10 + digit;
                j++;
            }
            if (j == _i || (j - _i > 1 && s[_i] == '0'))
                throw Fail();
            _i = j;
            return v;
        }

        private object Value()
        {
            char c = Peek();
            if (c is '\'' or '"')
                return String();
            if (c == '(')
            {
                _i++;
                List<long> items = [];
                bool trailing = false;
                while (Peek() != ')')
                {
                    items.Add(Integer());
                    trailing = Peek() == ',';
                    if (trailing)
                        _i++;
                    else if (Peek() != ')')
                        throw Fail();
                }
                Take(')');
                if (items.Count == 1 && !trailing)
                    throw Fail();
                return items.ToArray();
            }
            foreach (string word in (string[])["True", "False"])
            {
                if (string.CompareOrdinal(s, _i, word, 0, word.Length) == 0)
                {
                    _i += word.Length;
                    return word == "True";
                }
            }
            throw Fail();
        }

        public Dictionary<string, object> Parse()
        {
            Dictionary<string, object> d = new(StringComparer.Ordinal);
            Take('{');
            while (Peek() != '}')
            {
                if (_i >= s.Length)
                    throw Fail();
                string key = String();
                Take(':');
                if (d.ContainsKey(key))
                    throw bad($"the .npy header has '{key}' twice");
                d[key] = Value();
                if (Peek() == ',')
                    _i++;
                else if (Peek() != '}')
                    throw Fail();
            }
            Take('}');
            Peek();
            if (_i < s.Length)
                throw Fail();
            return d;
        }
    }
}
