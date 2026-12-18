using System.Numerics;
using System.Text;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Range reads of .npy files (conventions: Signal files, NumPy .npy, Ranges; ADR 0957).</summary>
public sealed class NpyRangeTests : IDisposable
{
    private readonly string _dir = Directory.CreateTempSubdirectory("sfnpyrange").FullName;

    public void Dispose() => Directory.Delete(_dir, true);

    private string PathOf(string name) => Path.Combine(_dir, name);

    private static byte[] File1(string header, byte[] data)
    {
        byte[] head = Encoding.ASCII.GetBytes(header + "\n");
        return [0x93, .. "NUMPY"u8, 1, 0, (byte)head.Length, 0, .. head, .. data];
    }

    /// <summary>Item (r, c) of the 7 × 3 test matrix.</summary>
    private static double Item(int r, int c) => (r * 3 + c) * 5 - 9;

    [Theory]
    [InlineData(0L, null, 0, 7)]
    [InlineData(2L, null, 2, 5)]
    [InlineData(1L, 3L, 1, 3)]
    [InlineData(3L, 99L, 3, 4)]
    [InlineData(7L, null, 7, 0)]
    [InlineData(7L, 0L, 7, 0)]
    [InlineData(0L, 0L, 0, 0)]
    [InlineData(6L, 1L, 6, 1)]
    public void RangeOfA1DFile(long start, long? count, int from, int length)
    {
        Complex[] z = [.. Enumerable.Range(0, 7).Select(k => new Complex(k, -k / 4.0))];
        SignalFiles.WriteNpy(PathOf("z.npy"), z);
        Assert.Equal(z.AsSpan(from, length).ToArray(), SignalFiles.ReadNpy<Complex>(PathOf("z.npy"), start, count));
        // Big-endian int16, so the decode of a range sees the file's own byte order.
        byte[] data = [.. Enumerable.Range(0, 7).SelectMany(k => new[] { (byte)0, (byte)(k * 3 + 1) })];
        File.WriteAllBytes(PathOf("i.npy"), File1("{'descr': '>i2', 'fortran_order': False, 'shape': (7,), }", data));
        Assert.Equal(Enumerable.Range(from, length).Select(k => (double)(k * 3 + 1)),
            SignalFiles.ReadNpy<double>(PathOf("i.npy"), start, count));
    }

    [Theory]
    [InlineData(false, 0L, null, 0, 7)]
    [InlineData(false, 2L, null, 2, 5)]
    [InlineData(false, 1L, 3L, 1, 3)]
    [InlineData(false, 7L, 0L, 7, 0)]
    [InlineData(true, 0L, null, 0, 7)]
    [InlineData(true, 2L, null, 2, 5)]
    [InlineData(true, 1L, 3L, 1, 3)]
    [InlineData(true, 3L, 99L, 3, 4)]
    [InlineData(true, 6L, 1L, 6, 1)]
    [InlineData(true, 7L, null, 7, 0)]
    public void RowsOfA2DFile(bool fortran, long start, long? count, int from, int length)
    {
        var order = fortran
            ? Enumerable.Range(0, 3).SelectMany(c => Enumerable.Range(0, 7).Select(r => Item(r, c)))
            : Enumerable.Range(0, 7).SelectMany(r => Enumerable.Range(0, 3).Select(c => Item(r, c)));
        byte[] data = [.. order.SelectMany(BitConverter.GetBytes)];
        File.WriteAllBytes(PathOf("m.npy"),
            File1($"{{'descr': '<f8', 'fortran_order': {(fortran ? "True" : "False")}, 'shape': (7, 3), }}", data));
        double[,] got = SignalFiles.ReadNpy2D<double>(PathOf("m.npy"), start, count);
        Assert.Equal(length, got.GetLength(0));
        Assert.Equal(3, got.GetLength(1));
        for (int r = 0; r < length; r++)
            for (int c = 0; c < 3; c++)
                Assert.Equal(Item(from + r, c), got[r, c]);
    }

    [Theory]
    [InlineData(1, -1L, null)]
    [InlineData(1, 0L, -1L)]
    [InlineData(1, 8L, null)]
    [InlineData(1, 8L, 0L)]
    [InlineData(2, -1L, null)]
    [InlineData(2, 0L, -1L)]
    [InlineData(2, 8L, null)]
    public void BadRangesAreRejected(int ndim, long start, long? count)
    {
        SignalFiles.WriteNpy(PathOf("x.npy"), new double[7]);
        File.WriteAllBytes(PathOf("y.npy"), File1("{'descr': '<f8', 'fortran_order': True, 'shape': (7, 2), }", new byte[112]));
        Assert.Throws<ArgumentOutOfRangeException>(() => ndim == 1
            ? (object)SignalFiles.ReadNpy<double>(PathOf("x.npy"), start, count)
            : SignalFiles.ReadNpy2D<double>(PathOf("y.npy"), start, count));
    }

    [Fact]
    public void WholeFileIsCheckedWhateverTheRange()
    {
        SignalFiles.WriteNpy(PathOf("x.npy"), new double[7]);
        byte[] raw = File.ReadAllBytes(PathOf("x.npy"));
        File.WriteAllBytes(PathOf("x.npy"), raw[..^1]);
        Assert.Contains("data bytes", Assert.Throws<ArgumentException>(() => SignalFiles.ReadNpy<double>(PathOf("x.npy"), 0, 1)).Message,
            StringComparison.Ordinal);
        File.WriteAllBytes(PathOf("x.npy"), raw[..20]);
        Assert.Contains("header", Assert.Throws<ArgumentException>(() => SignalFiles.ReadNpy<double>(PathOf("x.npy"), 0, 0)).Message,
            StringComparison.Ordinal);
        File.WriteAllBytes(PathOf("x.npy"), raw[..9]);
        Assert.Contains("header length", Assert.Throws<ArgumentException>(() => SignalFiles.ReadNpy<double>(PathOf("x.npy"))).Message,
            StringComparison.Ordinal);
        File.WriteAllBytes(PathOf("y.npy"), File1("{'descr': '<f8', 'fortran_order': False, 'shape': (1, 2), }", new byte[16]));
        Assert.Contains("1-D", Assert.Throws<ArgumentException>(() => SignalFiles.ReadNpy<double>(PathOf("y.npy"), 0, 0)).Message,
            StringComparison.Ordinal);
    }
}
