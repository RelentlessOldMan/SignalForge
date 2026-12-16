using Xunit;

namespace SignalForge.Tests;

/// <summary>Rate 1/n convolutional codes and hard-decision Viterbi decoding (conventions:
/// Convolutional codes; ADR 0907).</summary>
public class ConvolutionalTests
{
    private static readonly int[] Nasa = [0x79, 0x5B];

    private static byte[] RandomBits(Random rng, int n) => [.. Enumerable.Range(0, n).Select(_ => (byte)rng.Next(2))];

    [Fact]
    public void TextbookExample()
    {
        // the (7, 5) code of K = 3: 1011 and two tail zeros encode to 11 10 00 01 01 11
        Assert.Equal([1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1], Coding.ConvolutionalEncode([1, 0, 1, 1], 3, [7, 5]));
        Assert.Equal([1, 1, 1, 0, 0, 0, 0, 1], Coding.ConvolutionalEncode([1, 0, 1, 1], 3, [7, 5], terminate: false));
        Assert.Equal([1, 0, 1, 1], Coding.ViterbiDecode([1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1], 3, [7, 5]));
    }

    [Fact]
    public void ImpulseResponseIsTheGenerators()
    {
        int[] gens = [11, 13, 15];
        byte[] got = Coding.ConvolutionalEncode([1], 4, gens);
        for (int j = 0; j < 3; j++)
            for (int d = 0; d < 4; d++)
                Assert.Equal((gens[j] >> (3 - d)) & 1, got[(3 * d) + j]);
    }

    [Fact]
    public void CleanRoundTrip()
    {
        var rng = new Random(3);
        foreach (var (k, gens) in new[] { (3, new[] { 7, 5 }), (7, Nasa), (4, new[] { 11, 13, 15 }), (2, new[] { 3, 1 }) })
        {
            byte[] m = RandomBits(rng, 200);
            foreach (bool term in new[] { true, false })
                Assert.Equal(m, Coding.ViterbiDecode(Coding.ConvolutionalEncode(m, k, gens, term), k, gens, term));
        }
    }

    [Fact]
    public void CorrectsEveryTwoErrors()
    {
        // the (7, 5) code has free distance 5, so a terminated block corrects any two errors
        byte[] m = [1, 1, 0, 1, 0, 0, 1, 0];
        byte[] c = Coding.ConvolutionalEncode(m, 3, [7, 5]);
        for (int i = 0; i < c.Length; i++)
            for (int j = i + 1; j < c.Length; j++)
            {
                byte[] y = [.. c];
                y[i] ^= 1;
                y[j] ^= 1;
                Assert.Equal(m, Coding.ViterbiDecode(y, 3, [7, 5]));
            }
    }

    [Fact]
    public void CorrectsSpreadErrorsNasa()
    {
        var rng = new Random(11);
        byte[] m = RandomBits(rng, 500);
        byte[] y = Coding.ConvolutionalEncode(m, 7, Nasa);
        for (int i = 10; i < y.Length; i += 60)
            y[i] ^= 1;
        Assert.Equal(m, Coding.ViterbiDecode(y, 7, Nasa));
    }

    [Fact]
    public void TiesTakeTheSmallerPredecessor()
    {
        // 01 is at distance 1 from 00 (message 0) and 11 (message 1); the tie keeps message 0
        Assert.Equal([0], Coding.ViterbiDecode([0, 1], 3, [7, 5], terminate: false));
        Assert.Equal([0], Coding.ViterbiDecode([1, 0], 3, [7, 5], terminate: false));
        // 00 00 01 11 is at distance 3 from both 00 00 00 00 (message 00) and 11 01 01 11 (message 11);
        // the two paths meet in state 0 at the last step, from states 0 and 1, and state 0 wins
        Assert.Equal([0, 0], Coding.ViterbiDecode([0, 0, 0, 0, 0, 1, 1, 1], 3, [7, 5]));
    }

    public static TheoryData<byte[], int, int[], string> Bad => new()
    {
        { [0, 2], 3, [7, 5], "bits" },
        { [0, 1], 1, [1], "constraintLength" },
        { [0, 1], 17, [1], "constraintLength" },
        { [0, 1], 3, [], "generators" },
        { [0, 1], 3, [7, 0], "generators" },
        { [0, 1], 3, [8], "generators" },
        { [0, 1], 3, [-1], "generators" },
        { [5], 1, [1], "bits" },
        { [1], 0, [], "constraintLength" },
    };

    [Theory]
    [MemberData(nameof(Bad))]
    public void BadArguments(byte[] bits, int k, int[] gens, string name)
    {
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.ConvolutionalEncode(bits, k, gens)).ParamName);
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.ViterbiDecode(bits, k, gens)).ParamName);
    }

    [Fact]
    public void BadReceivedLength()
    {
        Assert.Equal("bits", Assert.ThrowsAny<ArgumentException>(() => Coding.ViterbiDecode([0, 1, 1], 3, [7, 5])).ParamName);
        Assert.Equal("bits", Assert.ThrowsAny<ArgumentException>(() => Coding.ViterbiDecode([0, 1], 3, [7, 5])).ParamName);
        Assert.Equal("bits", Assert.ThrowsAny<ArgumentException>(() => Coding.ViterbiDecode([0, 1, 1, 0, 1], 3, [7, 5])).ParamName);
        Assert.Equal("bits", Assert.ThrowsAny<ArgumentException>(() => Coding.ViterbiDecode(new byte[8], 3, [7, 5, 3])).ParamName);
        Assert.Equal(2, Coding.ViterbiDecode([0, 1, 1, 0], 3, [7, 5], terminate: false).Length);
    }

    [Fact]
    public void SoftWithUnitLlrsIsHard()
    {
        // LLRs of 1 - 2b make each branch cost the Hamming distance, so the two decoders agree, ties included
        var rng = new Random(8);
        foreach (var (k, gens) in new[] { (3, new[] { 7, 5 }), (4, new[] { 11, 13, 15 }), (5, new[] { 19, 29 }) })
            foreach (int size in new[] { 0, 4, 10, 40 })
            {
                byte[] y = RandomBits(rng, gens.Length * (size + k - 1));
                double[] llrs = [.. y.Select(b => 1.0 - (2.0 * b))];
                foreach (bool term in new[] { true, false })
                    Assert.Equal(Coding.ViterbiDecode(y, k, gens, term), Coding.ViterbiDecodeSoft(llrs, k, gens, term));
            }
    }

    [Fact]
    public void SoftScaleInvariant()
    {
        // scaling every LLR by a power of 2 scales every cost exactly, so the decisions stay the same,
        // also when the costs are far above any starting value but infinity
        var rng = new Random(12);
        foreach (bool term in new[] { true, false })
        {
            double[] y = [.. Enumerable.Range(0, 60).Select(_ => (rng.NextDouble() * 6) - 3)];
            byte[] want = Coding.ViterbiDecodeSoft(y, 4, [11, 15], term);
            foreach (int e in new[] { -40, 30, 900 })
                Assert.Equal(want, Coding.ViterbiDecodeSoft([.. y.Select(v => Math.ScaleB(v, e))], 4, [11, 15], term));
        }
    }

    [Fact]
    public void SoftCorrectsWhatHardCannot()
    {
        // three weak wrong signs in a (7, 5) block are too many for hard decisions, not for soft ones
        byte[] m = [1, 0, 1, 1, 0, 0, 1, 0];
        double[] y = [.. Coding.ConvolutionalEncode(m, 3, [7, 5]).Select(b => 4.0 * (1.0 - (2.0 * b)))];
        for (int i = 0; i < 3; i++)
            y[i] *= -0.1;
        Assert.NotEqual(m, Coding.ViterbiDecode([.. y.Select(v => (byte)(v < 0 ? 1 : 0))], 3, [7, 5]));
        Assert.Equal(m, Coding.ViterbiDecodeSoft(y, 3, [7, 5]));
    }

    [Fact]
    public void SoftZeroLlrsAddNothing()
    {
        byte[] m = [1, 1, 0, 1];
        double[] y = [.. Coding.ConvolutionalEncode(m, 3, [7, 5]).Select(b => 3.0 * (1.0 - (2.0 * b)))];
        y[1] = 0.0;
        y[6] = -0.0;
        Assert.Equal(m, Coding.ViterbiDecodeSoft(y, 3, [7, 5]));
    }

    public static TheoryData<double[], int, int[], string> SoftBad => new()
    {
        { [1.0, double.NaN, 1.0, 1.0], 3, [7, 5], "llrs" },
        { [double.NegativeInfinity, 1.0, 1.0, 1.0], 3, [7, 5], "llrs" },
        { [1.0, 1.0], 1, [1], "constraintLength" },
        { [1.0, 1.0], 17, [1], "constraintLength" },
        { [1.0, 1.0], 3, [], "generators" },
        { [1.0, 1.0], 3, [7, 8], "generators" },
        { [1.0, 1.0], 3, [7, 0], "generators" },
        { [1.0, 1.0, 1.0, 1.0, 1.0], 3, [7, 5], "llrs" },
        { [1.0, 1.0], 3, [7, 5], "llrs" },
        { [double.NaN], 1, [1], "llrs" },
    };

    [Theory]
    [MemberData(nameof(SoftBad))]
    public void SoftBadArguments(double[] llrs, int k, int[] gens, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Coding.ViterbiDecodeSoft(llrs, k, gens)).ParamName);
}
