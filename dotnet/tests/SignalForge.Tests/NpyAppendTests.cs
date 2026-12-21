using System.Buffers.Binary;
using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Appending to a .npy file (conventions: Signal files, NumPy .npy, Appending; ADR 0959).</summary>
public sealed class NpyAppendTests : IDisposable
{
    private readonly string _dir = Directory.CreateTempSubdirectory("sfnpyappend").FullName;

    public void Dispose() => Directory.Delete(_dir, true);

    private string PathOf(string name) => Path.Combine(_dir, name);

    /// <summary>A .npy file with header <paramref name="text"/> padded with spaces and a newline to
    /// <paramref name="size"/> bytes.</summary>
    private static byte[] Npy(string text, byte[] data, int size = 118, int major = 1)
    {
        byte[] len = new byte[major == 1 ? 2 : 4];
        if (major == 1)
            BinaryPrimitives.WriteUInt16LittleEndian(len, (ushort)size);
        else
            BinaryPrimitives.WriteUInt32LittleEndian(len, (uint)size);
        return [0x93, .. "NUMPY"u8, (byte)major, 0, .. len,
            .. System.Text.Encoding.ASCII.GetBytes(text.PadRight(size - 1) + "\n"), .. data];
    }

    private static string Head(string descr, string order, string shape) =>
        $"{{'descr': '{descr}', 'fortran_order': {order}, 'shape': {shape}, }}";

    private static byte[] Parts(Func<double, byte[]> one, params double[] v) => [.. v.SelectMany(one)];

    private static byte[] BigD(double v)
    {
        var b = new byte[8];
        BinaryPrimitives.WriteDoubleBigEndian(b, v);
        return b;
    }

    private static byte[] LittleF(double v)
    {
        var b = new byte[4];
        BinaryPrimitives.WriteSingleLittleEndian(b, (float)v);
        return b;
    }

    private static byte[] BigF(double v)
    {
        var b = new byte[4];
        BinaryPrimitives.WriteSingleBigEndian(b, (float)v);
        return b;
    }

    [Fact]
    public void AppendGivesTheBytesOfOneWrite()
    {
        string a = PathOf("a.npy"), w = PathOf("w.npy");
        SignalFiles.WriteNpy(a, [1.5, -2.0]);
        SignalFiles.AppendNpy(a, [3.0]);
        SignalFiles.AppendNpy(a, ReadOnlySpan<double>.Empty);
        SignalFiles.AppendNpy(a, [double.PositiveInfinity, -0.0]);
        SignalFiles.WriteNpy(w, [1.5, -2.0, 3.0, double.PositiveInfinity, -0.0]);
        Assert.Equal(File.ReadAllBytes(w), File.ReadAllBytes(a));

        SignalFiles.WriteNpy(a, [new Complex(1, 2)]);
        SignalFiles.AppendNpy(a, [new Complex(0, -3.5), new Complex(4, 0)]);
        SignalFiles.WriteNpy(w, [new Complex(1, 2), new Complex(0, -3.5), new Complex(4, 0)]);
        Assert.Equal(File.ReadAllBytes(w), File.ReadAllBytes(a));

        SignalFiles.WriteNpy(a, new double[,] { { 0, 1, 2 }, { 3, 4, 5 } });
        SignalFiles.AppendNpy(a, new double[,] { { 1, 1, 1 } });
        SignalFiles.AppendNpy(a, new double[0, 3]);
        SignalFiles.WriteNpy(w, new double[,] { { 0, 1, 2 }, { 3, 4, 5 }, { 1, 1, 1 } });
        Assert.Equal(File.ReadAllBytes(w), File.ReadAllBytes(a));

        SignalFiles.WriteNpy(a, new Complex[,] { { Complex.ImaginaryOne }, { 2 } });
        SignalFiles.AppendNpy(a, new Complex[,] { { new Complex(-1, -1) } });
        SignalFiles.WriteNpy(w, new Complex[,] { { Complex.ImaginaryOne }, { 2 }, { new Complex(-1, -1) } });
        Assert.Equal(File.ReadAllBytes(w), File.ReadAllBytes(a));
    }

    [Fact]
    public void OtherDescrs()
    {
        string p = PathOf("x.npy");
        double[] more = [0.1, 1e39, -1e-50, double.PositiveInfinity];
        // Big-endian binary64.
        File.WriteAllBytes(p, Npy(Head(">f8", "False", "(1,)"), BigD(1.0)));
        SignalFiles.AppendNpy(p, more);
        Assert.Equal(Npy(Head(">f8", "False", "(5,)"), Parts(BigD, [1.0, .. more])), File.ReadAllBytes(p));
        // Little-endian binary32: 1e39 overflows to infinity, -1e-50 underflows to -0.
        File.WriteAllBytes(p, Npy(Head("<f4", "False", "(0,)"), []));
        SignalFiles.AppendNpy(p, more);
        byte[] f4 = [.. LittleF(0.1), 0, 0, 0x80, 0x7F, 0, 0, 0, 0x80, 0, 0, 0x80, 0x7F];
        Assert.Equal(Npy(Head("<f4", "False", "(4,)"), f4), File.ReadAllBytes(p));
        // Big-endian complex64, complex values.
        File.WriteAllBytes(p, Npy(Head(">c8", "False", "(0,)"), []));
        SignalFiles.AppendNpy(p, [new Complex(0.5, -2), new Complex(1e39, 0)]);
        Assert.Equal(Npy(Head(">c8", "False", "(2,)"), Parts(BigF, 0.5, -2, double.PositiveInfinity, 0)), File.ReadAllBytes(p));
    }

    [Fact]
    public void RealValuesIntoAComplexFile()
    {
        string p = PathOf("x.npy");
        SignalFiles.WriteNpy(p, [Complex.ImaginaryOne]);
        SignalFiles.AppendNpy(p, [2.0, 3.0]);
        Assert.Equal([Complex.ImaginaryOne, 2, 3], SignalFiles.ReadNpy<Complex>(p));
        SignalFiles.WriteNpy(p, new Complex[,] { { Complex.ImaginaryOne, 2 } });
        SignalFiles.AppendNpy(p, new double[,] { { 3, 4 } });
        Assert.Equal(new Complex[,] { { Complex.ImaginaryOne, 2 }, { 3, 4 } }, SignalFiles.ReadNpy2D<Complex>(p));
    }

    [Fact]
    public void Binary32Rounding()
    {
        string p = PathOf("x.npy");
        File.WriteAllBytes(p, Npy(Head("<f4", "False", "(0,)"), []));
        double ulp = Math.Pow(2, -23);
        SignalFiles.AppendNpy(p, [1 + (ulp / 2), 1 + (1.5 * ulp), 1 + (ulp / 2) + Math.Pow(2, -40), Math.Pow(2, 128), -Math.Pow(2, 128)]);
        Assert.Equal([1, 1 + (2 * ulp), 1 + ulp, double.PositiveInfinity, double.NegativeInfinity], SignalFiles.ReadNpy<double>(p));
    }

    [Fact]
    public void OtherHeaders()
    {
        string p = PathOf("x.npy");
        // Version 2.0, a Fortran-order 1-D file with its keys in another order, a header of 60 bytes.
        File.WriteAllBytes(p, Npy("{'shape':(1,),'fortran_order':True,'descr':'>f8'}", BigD(1.0), 60, 2));
        SignalFiles.AppendNpy(p, [2.0]);
        Assert.Equal(Npy(Head(">f8", "True", "(2,)"), Parts(BigD, 1.0, 2.0), 60, 2), File.ReadAllBytes(p));
        // A 2-D file with no columns.
        SignalFiles.WriteNpy(p, new double[3, 0]);
        SignalFiles.AppendNpy(p, new double[2, 0]);
        Assert.Equal(5, SignalFiles.ReadNpy2D<double>(p).GetLength(0));
    }

    [Fact]
    public void TheTightHeader()
    {
        string p = PathOf("x.npy");
        string text = Head("<f8", "False", "(9,)");
        byte[] raw = Npy(text, new byte[72], text.Length + 1);
        File.WriteAllBytes(p, raw);
        Assert.Contains("no room", Assert.Throws<ArgumentException>(() => SignalFiles.AppendNpy(p, [0.0])).Message, StringComparison.Ordinal);
        Assert.Equal(raw, File.ReadAllBytes(p));
        File.WriteAllBytes(p, Npy(Head("<f8", "False", "(8,)"), new byte[64], text.Length + 1));
        SignalFiles.AppendNpy(p, [0.0]);
        Assert.Equal(raw, File.ReadAllBytes(p));
    }

    public static TheoryData<byte[], int, string> BadFiles => new()
    {
        { Npy(Head("<f2", "False", "(0,)"), []), 1, "f2" },
        { Npy(Head("<i4", "False", "(0,)"), []), 1, "i4" },
        { Npy(Head("|u1", "False", "(0,)"), []), 1, "u1" },
        { Npy(Head("<f8", "True", "(1, 1)"), new byte[8]), 2, "Fortran" },
        { Npy(Head("<f8", "False", "(2,)"), new byte[8]), 1, "data bytes" },
        { [0x93, (byte)'N', (byte)'U', (byte)'M', (byte)'P', (byte)'X', 1, 0], 1, "not a .npy file" },
        { Npy(Head("<f8", "False", "(2147483591, 0)"), []), 0, "2147483591" },
    };

    [Theory]
    [MemberData(nameof(BadFiles))]
    public void BadFilesAreLeftAlone(byte[] raw, int shape, string match)
    {
        string p = PathOf("x.npy");
        File.WriteAllBytes(p, raw);
        Action append = shape switch
        {
            1 => () => SignalFiles.AppendNpy(p, [0.0]),
            2 => () => SignalFiles.AppendNpy(p, new double[1, 1]),
            _ => () => SignalFiles.AppendNpy(p, new double[1, 0]),
        };
        Assert.Contains(match, Assert.Throws<ArgumentException>(append).Message, StringComparison.Ordinal);
        Assert.Equal(raw, File.ReadAllBytes(p));
    }

    public static TheoryData<bool, int, string> BadX => new()
    {
        { false, 2, "1-D file" },
        { false, 3, "complex" },
        { true, 1, "2-D file" },
        { true, 4, "2 columns" },
        { true, 5, "complex" },
    };

    [Theory]
    [MemberData(nameof(BadX))]
    public void BadXLeavesTheFileAlone(bool twoD, int which, string match)
    {
        string p = PathOf("x.npy");
        if (twoD)
            SignalFiles.WriteNpy(p, new double[,] { { 1, 1 } });
        else
            SignalFiles.WriteNpy(p, [1.0, 1.0, 1.0]);
        byte[] raw = File.ReadAllBytes(p);
        Action append = which switch
        {
            1 => () => SignalFiles.AppendNpy(p, [0.0, 0.0]),
            2 => () => SignalFiles.AppendNpy(p, new double[1, 1]),
            3 => () => SignalFiles.AppendNpy(p, [Complex.ImaginaryOne]),
            4 => () => SignalFiles.AppendNpy(p, new double[1, 3]),
            _ => () => SignalFiles.AppendNpy(p, new Complex[1, 2]),
        };
        Assert.Contains(match, Assert.Throws<ArgumentException>(append).Message, StringComparison.Ordinal);
        Assert.Equal(raw, File.ReadAllBytes(p));
    }
}
