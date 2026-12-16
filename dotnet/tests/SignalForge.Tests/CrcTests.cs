using System.Text;
using Xunit;

namespace SignalForge.Tests;

/// <summary>CRCs in the Rocksoft model (conventions: CRCs; ADR 0906).</summary>
public class CrcTests
{
    private static byte[] BitsOf(byte[] data) =>
        [.. data.SelectMany(b => Enumerable.Range(0, 8).Select(i => (byte)((b >> (7 - i)) & 1)))];

    private static ulong Value(byte[] bits) => bits.Aggregate(0UL, (v, b) => (v << 1) | b);

    [Fact]
    public void ByHand()
    {
        // 11010011101100 000 divided by 1011 leaves 100
        Assert.Equal([1, 0, 0], Coding.Crc([1, 1, 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0], 3, 0b011));
        Assert.Equal([1, 0, 1, 0, 0, 1, 0, 1], Coding.Crc([], 8, 0x07, init: 0xA5));
    }

    [Theory]
    [InlineData(3, 0x3UL, 0x0UL, false, false, 0x7UL, 0x4UL)]
    [InlineData(5, 0x05UL, 0x1FUL, true, true, 0x1FUL, 0x19UL)]
    [InlineData(8, 0x07UL, 0x00UL, false, false, 0x00UL, 0xF4UL)]
    [InlineData(16, 0x8005UL, 0x0000UL, true, true, 0x0000UL, 0xBB3DUL)]
    [InlineData(16, 0x1021UL, 0xFFFFUL, false, false, 0x0000UL, 0x29B1UL)]
    [InlineData(32, 0x04C11DB7UL, 0xFFFFFFFFUL, true, true, 0xFFFFFFFFUL, 0xCBF43926UL)]
    [InlineData(32, 0x1EDC6F41UL, 0xFFFFFFFFUL, true, true, 0xFFFFFFFFUL, 0xE3069283UL)]
    [InlineData(64, 0x42F0E1EBA9EA3693UL, 0UL, false, false, 0UL, 0x6C40DF5F0B497347UL)]
    [InlineData(64, 0x42F0E1EBA9EA3693UL, ulong.MaxValue, true, true, ulong.MaxValue, 0x995DC9BBDF1939FAUL)]
    public void PublishedCheckValues(int w, ulong poly, ulong init, bool ri, bool ro, ulong xo, ulong check)
    {
        // the CRC of the ASCII string 123456789 in the CRC catalogue
        byte[] got = Coding.Crc(BitsOf(Encoding.ASCII.GetBytes("123456789")), w, poly, init, ri, ro, xo);
        Assert.Equal(w, got.Length);
        Assert.Equal(check, Value(got));
    }

    [Fact]
    public void AppendedCrcLeavesZero()
    {
        // with init and xor_out 0 and no reflection, the message followed by its CRC divides exactly
        var rng = new Random(1);
        foreach (var (w, poly) in new[] { (8, 0x07UL), (24, 0x864CFBUL), (64, 0x42F0E1EBA9EA3693UL) })
        {
            byte[] m = [.. Enumerable.Range(0, 101).Select(_ => (byte)rng.Next(2))];
            byte[] c = Coding.Crc(m, w, poly);
            Assert.All(Coding.Crc([.. m, .. c], w, poly), b => Assert.Equal(0, b));
        }
    }

    [Fact]
    public void DetectsEverySingleBitError()
    {
        byte[] m = [.. Enumerable.Repeat<byte[]>([1, 0, 1, 1, 0, 0, 1, 0], 4).SelectMany(v => v)];
        byte[] reference = Coding.Crc(m, 16, 0x1021, 0xFFFF);
        for (int i = 0; i < m.Length; i++)
        {
            byte[] e = [.. m];
            e[i] ^= 1;
            Assert.NotEqual(reference, Coding.Crc(e, 16, 0x1021, 0xFFFF));
        }
    }

    [Theory]
    [InlineData(new byte[] { 0, 2 }, 8, 7UL, 0UL, false, 0UL, "bits")]
    [InlineData(new byte[] { 1 }, 0, 0UL, 0UL, false, 0UL, "width")]
    [InlineData(new byte[] { 1 }, 65, 1UL, 0UL, false, 0UL, "width")]
    [InlineData(new byte[] { 1 }, -1, 1UL, 0UL, false, 0UL, "width")]
    [InlineData(new byte[] { 1 }, 8, 256UL, 0UL, false, 0UL, "poly")]
    [InlineData(new byte[] { 1 }, 63, 1UL << 63, 0UL, false, 0UL, "poly")]
    [InlineData(new byte[] { 1 }, 8, 7UL, 256UL, false, 0UL, "init")]
    [InlineData(new byte[] { 1 }, 3, 3UL, 0UL, false, 8UL, "xorOut")]
    [InlineData(new byte[] { 1, 0, 1 }, 8, 7UL, 0UL, true, 0UL, "reflectIn")]
    [InlineData(new byte[] { 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 }, 8, 7UL, 0UL, true, 0UL, "reflectIn")]
    [InlineData(new byte[] { 3 }, 0, 0UL, 0UL, false, 0UL, "bits")]
    [InlineData(new byte[] { 1 }, 0, 9UL, 0UL, false, 0UL, "width")]
    public void BadArguments(byte[] bits, int width, ulong poly, ulong init, bool ri, ulong xo, string name)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Coding.Crc(bits, width, poly, init, ri, false, xo));
        Assert.Equal(name, e.ParamName);
    }
}
