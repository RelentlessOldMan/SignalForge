using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Morgan's generalized memory polynomial (conventions: Channel, Amplifier models,
/// Generalized memory polynomial; ADR 0796).</summary>
public class GeneralizedMemoryPolynomialTests
{
    private static Complex[] Noise(Random rng, int n) =>
        [.. Enumerable.Range(0, n).Select(_ => new Complex((2 * rng.NextDouble()) - 1, (2 * rng.NextDouble()) - 1))];

    private static Complex[][] Table(Random rng, int rows, int cols) => [.. Enumerable.Range(0, rows).Select(_ => Noise(rng, cols))];

    private static Complex[][][] Cube(Random rng, int k, int q, int m, double scale) =>
        [.. Enumerable.Range(0, k).Select(_ => Table(rng, q, m).Select(r => r.Select(c => c * scale).ToArray()).ToArray())];

    /// <summary>Each term on its own with a library power, straight from the definition.</summary>
    private static Complex[] ByTerms(Complex[] x, Complex[][] a, Complex[][][]? b, Complex[][][]? c)
    {
        Complex At(int i) => i >= 0 && i < x.Length ? x[i] : Complex.Zero;
        var y = new Complex[x.Length];
        for (int t = 0; t < x.Length; t++)
        {
            for (int k = 0; k < a.Length; k++)
                for (int q = 0; q < a[0].Length; q++)
                    y[t] += a[k][q] * At(t - q) * Math.Pow(Complex.Abs(At(t - q)), k);
            foreach ((Complex[][][]? table, int sign) in new[] { (b, 1), (c, -1) })
            {
                if (table is null)
                    continue;
                for (int k = 0; k < table.Length; k++)
                    for (int q = 0; q < table[0].Length; q++)
                        for (int m = 0; m < table[0][0].Length; m++)
                            y[t] += table[k][q][m] * At(t - q) * Math.Pow(Complex.Abs(At(t - q - (sign * (m + 1)))), k + 1);
            }
        }
        return y;
    }

    private static void Close(Complex[] want, Complex[] got, double rel, double abs = 0)
    {
        Assert.Equal(want.Length, got.Length);
        for (int i = 0; i < want.Length; i++)
            Assert.True(Complex.Abs(got[i] - want[i]) <= abs + (rel * Complex.Abs(want[i])), $"sample {i}: {got[i]} against {want[i]}");
    }

    [Fact]
    public void NoCrossTermsIsTheMemoryPolynomialExactly()
    {
        var rng = new Random(796);
        Complex[] x = Noise(rng, 40);
        Complex[][] a = Table(rng, 3, 4);
        Assert.Equal(Channel.MemoryPolynomial(x, a), Channel.GeneralizedMemoryPolynomial(x, a));
    }

    [Theory]
    [InlineData(0)]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void AgainstEachTermOnItsOwn(int seed)
    {
        var rng = new Random(seed);
        int k = rng.Next(1, 4), q = rng.Next(1, 4), m = rng.Next(1, 4);
        Complex[] x = Noise(rng, 25);
        Complex[][] a = Table(rng, 2, 3);
        Complex[][][] b = Cube(rng, k, q, m, 0.1), c = Cube(rng, m, q, k, 0.1);
        Close(ByTerms(x, a, b, null), Channel.GeneralizedMemoryPolynomial(x, a, b), 1e-12, 1e-12);
        Close(ByTerms(x, a, null, c), Channel.GeneralizedMemoryPolynomial(x, a, null, c), 1e-12, 1e-12);
        Close(ByTerms(x, a, b, c), Channel.GeneralizedMemoryPolynomial(x, a, b, c), 1e-12, 1e-12);
    }

    [Fact]
    public void ByHand()
    {
        Complex[] x = [new(1, 2), -3, new(0, 0.5), new(2, -1)];
        double r5 = Math.Sqrt(5);
        // x[n] + x[n]·|x[n−1]|
        Close([new(1, 2), -3 - (3 * r5), new(0, 2), new(3, -1.5)], Channel.GeneralizedMemoryPolynomial(x, [[1]], [[[1]]]), 1e-15);
        // x[n] + x[n]·|x[n+1]|, the sample after the record 0
        Close([new(4, 8), -4.5, new(0, 0.5 * (1 + r5)), new(2, -1)], Channel.GeneralizedMemoryPolynomial(x, [[1]], null, [[[1]]]), 1e-15);
        // 2j·x[n]·|x[n+1]|²: row 1 is the power 2
        Close([new Complex(0, 18) * new Complex(1, 2), new(0, -1.5), -5, 0],
            Channel.GeneralizedMemoryPolynomial(x, [[0]], null, [[[0]], [[new Complex(0, 2)]]]), 1e-15);
        // 0.5·x[n−1]·|x[n−3]|: column 1 is the delay 1, the last index 1 the shift 2
        Close([0, 0, 0, new(0, 0.25 * r5)], Channel.GeneralizedMemoryPolynomial(x, [[0]], [[[0, 0], [0, 0.5]]]), 1e-15);
    }

    [Fact]
    public void LaggingTermsAreCausalAndLeadingOnesLookMAhead()
    {
        var rng = new Random(17);
        Complex[] x = Noise(rng, 30);
        Complex[][] a = Table(rng, 2, 2);
        Complex[][][] b = Cube(rng, 2, 3, 2, 1), c = Cube(rng, 2, 3, 4, 1);
        Complex[] x2 = [.. x];
        x2[17] += 0.5;
        Complex[] y = Channel.GeneralizedMemoryPolynomial(x, a, b), y2 = Channel.GeneralizedMemoryPolynomial(x2, a, b);
        Assert.Equal(y[..17], y2[..17]);
        Assert.NotEqual(y[17], y2[17]);
        y = Channel.GeneralizedMemoryPolynomial(x, a, null, c);
        y2 = Channel.GeneralizedMemoryPolynomial(x2, a, null, c);
        Assert.Equal(y[..13], y2[..13]); // four shifts reach 4 samples ahead
        Assert.NotEqual(y[13], y2[13]);
    }

    [Fact]
    public void RealOneAndNoSamples()
    {
        Close([2 + (2 * 0.25), -1 - (1 * 0.5 * 2)], Channel.GeneralizedMemoryPolynomial([2, -1], [[1]], [[[0.5]]], [[[0.25]]]), 1e-15);
        Assert.Equal([new Complex(0.6, -0.8)], Channel.GeneralizedMemoryPolynomial([new Complex(0.6, -0.8)], [[1, 1]], [[[1]]], [[[1]]]));
        Assert.Empty(Channel.GeneralizedMemoryPolynomial([], [[1]], [[[1]]], [[[1]]]));
    }

    public static TheoryData<Complex[][], Complex[][][]?, Complex[][][]?, string> Bad => new()
    {
        { [], null, null, "aligned" },
        { [[1, double.PositiveInfinity]], null, null, "aligned" },
        { [[1], [1, 2]], null, null, "aligned" },
        { [[]], null, null, "aligned" },
        { [[1]], [], null, "lagging" },
        { [[1]], [[]], null, "lagging" },
        { [[1]], [[[]]], null, "lagging" },
        { [[1]], [[[1], [1, 2]]], null, "lagging" },
        { [[1]], [[[1]], [[1], [1]]], null, "lagging" },
        { [[1]], [[[1, 1]], [[1]]], null, "lagging" },
        { [[1]], [[[new Complex(0, double.NaN)]]], null, "lagging" },
        { [[1]], null, [], "leading" },
        { [[1]], null, [[[1]], [[1], [1]]], "leading" },
        { [[1]], null, [[[double.NegativeInfinity]]], "leading" },
        { [[1]], [[[1]]], [[[double.PositiveInfinity]]], "leading" },
    };

    [Theory]
    [MemberData(nameof(Bad))]
    public void Rejected(Complex[][] aligned, Complex[][][]? lagging, Complex[][][]? leading, string name)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Channel.GeneralizedMemoryPolynomial([1, new Complex(0, 0.5)], aligned, lagging, leading));
        Assert.Equal(name, e.ParamName);
    }

    [Fact]
    public void AFiniteCheckNamesItsTable()
    {
        var e = Assert.Throws<ArgumentException>(() => Channel.GeneralizedMemoryPolynomial([1], [[1]], [[[double.NaN]]]));
        Assert.StartsWith("lagging must be finite", e.Message, StringComparison.Ordinal);
        e = Assert.Throws<ArgumentException>(() => Channel.GeneralizedMemoryPolynomial([1], [[1]], null, [[[double.PositiveInfinity]]]));
        Assert.StartsWith("leading must be finite", e.Message, StringComparison.Ordinal);
        e = Assert.Throws<ArgumentException>(() => Channel.GeneralizedMemoryPolynomial([1], [[double.NaN]]));
        Assert.StartsWith("aligned must be finite", e.Message, StringComparison.Ordinal);
    }

    [Fact]
    public void NullTablesAndPlanes()
    {
        Assert.Equal("aligned", Assert.Throws<ArgumentNullException>(() => Channel.GeneralizedMemoryPolynomial([1], null!)).ParamName);
        Assert.Equal("lagging", Assert.Throws<ArgumentNullException>(() => Channel.GeneralizedMemoryPolynomial([1], [[1]], [null!])).ParamName);
        Assert.Equal("leading", Assert.Throws<ArgumentNullException>(() => Channel.GeneralizedMemoryPolynomial([1], [[1]], null, [[null!]])).ParamName);
    }

    [Fact]
    public void TheMemoryPolynomialStillNamesItsCoefficients()
    {
        var e = Assert.Throws<ArgumentException>(() => Channel.MemoryPolynomial([1], [[double.NaN]]));
        Assert.Equal("coefficients", e.ParamName);
        Assert.StartsWith("coefficients must be finite", e.Message, StringComparison.Ordinal);
        Assert.Equal("coefficients", Assert.Throws<ArgumentNullException>(() => Channel.MemoryPolynomial([1], null!)).ParamName);
    }

    private static readonly double T = Math.ScaleB(1.0, 700);

    public static TheoryData<Complex, Complex[][], Complex> PowersOutside => new()
    {
        { T, [[1], [0], [0]], T }, // 0 times |x|^2 past the doubles
        { Math.ScaleB(1.0, -600), [[0], [0], [Math.ScaleB(1.0, 1023)]], Math.ScaleB(1.0, -777) }, // |x|^2 below them
        { Math.ScaleB(1.0, 600), [[0], [0], [Math.ScaleB(1.0, -1000)]], Math.ScaleB(1.0, 800) }, // past them, the term inside
        { new Complex(0, T), [[-Complex.ImaginaryOne], [0], [0]], T },
        // a coefficient at the top of the doubles times a mantissa above 1 would overflow: 1.5·2^1023·(1.5·2^-600)³
        { 1.5 * Math.ScaleB(1.0, -600), [[0], [0], [1.5 * Math.ScaleB(1.0, 1023)]], 5.0625 * Math.ScaleB(1.0, -777) },
    };

    [Theory]
    [MemberData(nameof(PowersOutside))]
    public void MemoryTermsWhosePowersLeaveTheDoubles(Complex sample, Complex[][] table, Complex want)
    {
        // each term exactly a power of two; the old products gave NaN, 0 and ∞
        Assert.Equal(want, Channel.MemoryPolynomial([sample], table)[0]);
        Assert.Equal(want, Channel.MemoryPolynomial([sample, 0], [.. table.Select(row => new[] { 0, row[0] })])[1]);
    }

    [Fact]
    public void CrossTermsWhosePowersLeaveTheDoubles()
    {
        // x[1]·|x[0]|² = 2^-700·2^1400 = 2^700, and the leading mirror image
        Assert.Equal([0, T], Channel.GeneralizedMemoryPolynomial([T, 1 / T], [[0]], lagging: [[[0]], [[1]]]));
        Assert.Equal([T, 0], Channel.GeneralizedMemoryPolynomial([1 / T, T], [[0]], leading: [[[0]], [[1]]]));
        // a zero coefficient on 1·|2^700|² adds nothing
        Assert.Equal([0, T], Channel.GeneralizedMemoryPolynomial([T, 1], [[0]], lagging: [[[1]], [[0]]]));
    }

    [Fact]
    public void ASampleWhoseModulusIsPastTheDoubles()
    {
        // |x| = 1.5e308·√2 is not a double, but x itself is
        var x = new Complex(1.5e308, 1.5e308);
        Assert.Equal(x, Channel.MemoryPolynomial([x], [[1]])[0]);
        Assert.Equal(new Complex(0, 0.5) * x, Channel.GeneralizedMemoryPolynomial([x], [[new Complex(0, 0.5)]])[0]);
    }

    [Fact]
    public void ATermPastTheDoublesIsInfinite()
    {
        Assert.Equal(new Complex(double.PositiveInfinity, 0), Channel.MemoryPolynomial([T], [[0], [1]])[0]);
        Assert.Equal(new Complex(double.PositiveInfinity, 0), Channel.GeneralizedMemoryPolynomial([T, T], [[0]], lagging: [[[0]], [[1]]])[1]);
    }
}
