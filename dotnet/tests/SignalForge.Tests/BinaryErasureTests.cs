using Xunit;

namespace SignalForge.Tests;

/// <summary>The binary erasure channel (conventions: Channel, Bit errors; ADR 0938).</summary>
public sealed class BinaryErasureTests
{
    private static byte[] RandomBits(int n, int seed)
    {
        var rng = new Random(seed);
        return [.. Enumerable.Range(0, n).Select(_ => (byte)rng.Next(2))];
    }

    // Binomial: the standard error of the fraction is sqrt(0.21/200000), about 1e-3.
    [Fact]
    public void ErasesAtTheRateAndKeepsTheRest()
    {
        byte[] bits = RandomBits(200000, 1);
        double[] y = Channel.BinaryErasure(bits, 0.3, 7);
        Assert.True(Math.Abs((y.Count(v => v == 0) / (double)y.Length) - 0.3) < 5e-3);
        for (int k = 0; k < y.Length; k++)
        {
            if (y[k] != 0)
                Assert.Equal(1.0 - (2.0 * bits[k]), y[k]);
        }
        Assert.Equal([-1.0, 0.0, 1.0], y.Distinct().Order());
    }

    // P(erased | the one before erased) is p for independent draws.
    [Fact]
    public void ErasuresAreIndependent()
    {
        double[] y = Channel.BinaryErasure(new byte[200000], 0.4, 3);
        int both = 0, first = 0;
        for (int k = 1; k < y.Length; k++)
        {
            if (y[k - 1] == 0)
            {
                first++;
                if (y[k] == 0)
                    both++;
            }
        }
        Assert.True(Math.Abs((both / (double)first) - 0.4) < 6e-3);
    }

    [Fact]
    public void SeedAndGenerator()
    {
        byte[] bits = RandomBits(100, 5);
        double[] a = Channel.BinaryErasure(bits, 0.5, 11);
        Assert.Equal(a, Channel.BinaryErasure(bits, 0.5, 11));
        Assert.Equal(a, Channel.BinaryErasure(bits, 0.5, new Random(11)));
    }

    // The rate-1/2, K = 7 code (171, 133) has free distance 10: scattered erasures leave the message to the code
    // bits that arrived.
    [Fact]
    public void ViterbiFillsTheErasures()
    {
        byte[] msg = RandomBits(2000, 2);
        int[] gens = [0b1111001, 0b1011011];
        double[] llrs = Channel.BinaryErasure(Coding.ConvolutionalEncode(msg, 7, gens), 0.1, 4);
        Assert.True(llrs.Count(v => v == 0) > 300);
        Assert.Equal(msg, Coding.ViterbiDecodeSoft(llrs, 7, gens));
    }

    [Fact]
    public void Empty() => Assert.Empty(Channel.BinaryErasure([], 0.5, 0));

    [Theory]
    [InlineData(-0.1, 1, 0, "erasureProbability")]
    [InlineData(1.5, 1, 0, "erasureProbability")]
    [InlineData(double.NaN, 1, 0, "erasureProbability")]
    [InlineData(0.5, 2, 0, "bits")]
    [InlineData(0.5, 1, -1, "seed")]
    public void Rejects(double p, byte bit, int seed, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Channel.BinaryErasure([0, bit], p, seed)).ParamName);

    [Theory]
    [InlineData(-0.1, 1, "erasureProbability")]
    [InlineData(double.NaN, 1, "erasureProbability")]
    [InlineData(0.5, 2, "bits")]
    public void RejectsWithRandom(double p, byte bit, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Channel.BinaryErasure([0, bit], p, new Random(1))).ParamName);

    [Fact]
    public void RejectsNullRandom() =>
        Assert.Throws<ArgumentNullException>(() => Channel.BinaryErasure([0], 0.5, (Random)null!));
}
