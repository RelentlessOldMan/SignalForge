using Xunit;

namespace SignalForge.Tests;

/// <summary>Binary symmetric and Gilbert–Elliott bit errors (conventions: Channel, Bit errors;
/// ADR 0935).</summary>
public sealed class BitErrorTests
{
    private static byte[] RandomBits(int n, int seed)
    {
        var rng = new Random(seed);
        return [.. Enumerable.Range(0, n).Select(_ => (byte)rng.Next(2))];
    }

    // 2·10⁵ bits at p = 0.1: standard error under 0.0007
    [Fact]
    public void BinarySymmetricRate()
    {
        byte[] bits = RandomBits(200_000, 1);
        byte[] y = Channel.BinarySymmetric(bits, 0.1, 4);
        double rate = bits.Zip(y, (a, b) => a != b ? 1.0 : 0.0).Average();
        Assert.True(Math.Abs(rate - 0.1) < 0.004, $"{rate}");
    }

    // Classic Gilbert: good clean, bad always wrong, so the errors are the bad runs, whose
    // lengths are geometric with mean 1/p_bg.
    [Fact]
    public void GilbertElliottRateAndBursts()
    {
        const double gb = 0.02, bg = 0.25;
        byte[] e = Channel.GilbertElliott(new byte[400_000], gb, bg, 0, 1, 2);
        double rate = e.Average(b => (double)b);
        Assert.True(Math.Abs(rate - (gb / (gb + bg))) < 0.01, $"{rate}");
        var lengths = new List<int>();
        int run = 0;
        foreach (byte b in e.Append((byte)0))
        {
            if (b == 1)
            {
                run++;
            }
            else if (run > 0)
            {
                lengths.Add(run);
                run = 0;
            }
        }
        Assert.True(Math.Abs(lengths.Average() - (1 / bg)) < 0.15, $"{lengths.Average()}");
        int pairs = 0, both = 0;
        for (int k = 1; k < e.Length; k++)
        {
            if (e[k - 1] == 1)
            {
                pairs++;
                both += e[k];
            }
        }
        Assert.True(Math.Abs((both / (double)pairs) - (1 - bg)) < 0.02, $"{both / (double)pairs}");
    }

    [Fact]
    public void GilbertElliottMatchesItsRate()
    {
        const double gb = 0.05, bg = 0.2, eg = 0.01, eb = 0.5;
        byte[] y = Channel.GilbertElliott(Enumerable.Repeat((byte)1, 300_000).ToArray(), gb, bg, eg, eb, 7);
        double rate = y.Average(b => b == 0 ? 1.0 : 0.0);
        Assert.True(Math.Abs(rate - Channel.GilbertElliottErrorRate(gb, bg, eg, eb)) < 0.006, $"{rate}");
    }

    // The first bit's error probability is the stationary rate, not the good state's.
    [Fact]
    public void FirstStateIsStationary()
    {
        double mean = Enumerable.Range(0, 4000).Average(s => (double)Channel.GilbertElliott([0], 0.3, 0.2, 0, 1, s)[0]);
        Assert.True(Math.Abs(mean - 0.6) < 0.03, $"{mean}");
    }

    [Fact]
    public void ErrorsFlipBits()
    {
        byte[] bits = RandomBits(1000, 3);
        byte[] a = Channel.GilbertElliott(bits, 0.1, 0.3, 0.05, 0.5, 11);
        byte[] b = Channel.GilbertElliott(new byte[1000], 0.1, 0.3, 0.05, 0.5, 11);
        byte[] c = Channel.BinarySymmetric(bits, 0.2, 11);
        byte[] d = Channel.BinarySymmetric(new byte[1000], 0.2, 11);
        for (int k = 0; k < bits.Length; k++)
        {
            Assert.Equal(b[k], a[k] ^ bits[k]);
            Assert.Equal(d[k], c[k] ^ bits[k]);
        }
    }

    [Fact]
    public void SeededRunsRepeat() =>
        Assert.Equal(Channel.GilbertElliott(new byte[60], 0.2, 0.3, 0.1, 0.6, 6), Channel.GilbertElliott(new byte[60], 0.2, 0.3, 0.1, 0.6, 6));

    [Fact]
    public void ErrorRateLimits()
    {
        Assert.Equal(0.125, Channel.GilbertElliottErrorRate(0, 0.5, 0.125, 0.75));
        Assert.Equal(0.75, Channel.GilbertElliottErrorRate(1, 0, 0.125, 0.75));
    }

    // By hand (ADR 0943): equal transition probabilities weight the states 1/2 each, however small;
    // p_bg·e_g underflowed for these, giving 0. The bad state's weight 1/(1 + 1e-20) rounds to 1, the
    // good state's is 1e-20.
    [Fact]
    public void ErrorRateAtTheEndsOfTheDoubles()
    {
        Assert.Equal(0.5, Channel.GilbertElliottErrorRate(double.Epsilon, double.Epsilon, 0.5, 0.5));
        Assert.Equal(2e-200, Channel.GilbertElliottErrorRate(1e-200, 1e-200, 1e-200, 3e-200));
        Assert.Equal(1e-20, Channel.GilbertElliottErrorRate(1, 1e-20, 1, 0));
    }

    [Theory]
    [InlineData(0.0, 0.0, 0.0, 0.5, "pGoodToBad")]
    [InlineData(1.5, 0.5, 0.0, 0.5, "pGoodToBad")]
    [InlineData(0.1, -0.5, 0.0, 0.5, "pBadToGood")]
    [InlineData(0.1, double.NaN, 0.0, 0.5, "pBadToGood")]
    [InlineData(0.1, 0.5, double.NaN, 0.5, "errorGood")]
    [InlineData(0.1, 0.5, -0.1, 0.5, "errorGood")]
    [InlineData(0.1, 0.5, 0.0, 2.0, "errorBad")]
    public void GilbertElliottRejects(double gb, double bg, double eg, double eb, string name)
    {
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Channel.GilbertElliott([0, 1], gb, bg, eg, eb, 1)).ParamName);
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Channel.GilbertElliottErrorRate(gb, bg, eg, eb)).ParamName);
    }

    [Fact]
    public void RejectsBitsProbabilityAndSeed()
    {
        foreach (double p in new[] { -0.1, 1.5, double.NaN })
            Assert.Equal("errorProbability", Assert.ThrowsAny<ArgumentException>(() => Channel.BinarySymmetric([0, 1], p, 1)).ParamName);
        Assert.Equal("bits", Assert.ThrowsAny<ArgumentException>(() => Channel.BinarySymmetric([0, 2], 0.5, 1)).ParamName);
        Assert.Equal("bits", Assert.ThrowsAny<ArgumentException>(() => Channel.GilbertElliott([0, 2], 0.1, 0.5, 0, 0.5, 1)).ParamName);
        Assert.ThrowsAny<ArgumentException>(() => Channel.BinarySymmetric([0], 0.5, -1));
        Assert.ThrowsAny<ArgumentException>(() => Channel.GilbertElliott([0], 0.1, 0.5, 0, 0.5, -1));
    }
}
