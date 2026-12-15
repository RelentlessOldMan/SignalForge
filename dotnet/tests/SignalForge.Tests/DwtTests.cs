using Xunit;

namespace SignalForge.Tests;

/// <summary>Discrete wavelet transform, periodic, one level and multilevel (ADRs 0736 and 0741), and the
/// stationary wavelet transform (ADR 0757).</summary>
public class DwtTests
{
    private static readonly double S2 = Math.Sqrt(2.0);
    private static readonly double S3 = Math.Sqrt(3.0);
    private static readonly double[] Db2 =
        [(1 + S3) / (4 * S2), (3 + S3) / (4 * S2), (3 - S3) / (4 * S2), (1 - S3) / (4 * S2)];

    private static void Near(double[] want, double[] got, double tol)
    {
        Assert.Equal(want.Length, got.Length);
        for (int i = 0; i < want.Length; i++)
            Assert.True(Math.Abs(got[i] - want[i]) <= tol * Math.Max(1.0, Math.Abs(want[i])), $"[{i}] {got[i]} != {want[i]}");
    }

    [Fact]
    public void HaarByHand()
    {
        Dwt w = Dsp.Dwt([1.0, 2.0, 3.0, 5.0], Wavelet.Haar);
        Near([3 / S2, 8 / S2], w.Approximation, 1e-15);
        Near([-1 / S2, -2 / S2], w.Detail, 1e-15);
    }

    [Fact]
    public void Db2OfAnImpulseWraps()
    {
        Dwt w = Dsp.Dwt([1.0, 0, 0, 0, 0, 0, 0, 0], Wavelet.Db2);
        Near([Db2[0], 0, 0, Db2[2]], w.Approximation, 1e-16);
        Near([Db2[3], 0, 0, Db2[1]], w.Detail, 1e-16);
    }

    [Fact]
    public void Db2DetailOfALineIsZeroAwayFromTheWrap()
    {
        double[] x = new double[32];
        for (int i = 0; i < x.Length; i++)
            x[i] = (0.37 * i) - 4.0;
        double[] d = Dsp.Dwt(x, Wavelet.Db2).Detail;
        for (int k = 0; k < 14; k++)
            Assert.True(Math.Abs(d[k]) < 1e-14);
        Assert.True(Math.Abs(d[15]) > 1.0);
    }

    [Theory]
    [InlineData(2, Wavelet.Db2)]
    [InlineData(3, Wavelet.Db3)]
    [InlineData(4, Wavelet.Db4)]
    [InlineData(5, Wavelet.Db5)]
    [InlineData(6, Wavelet.Db6)]
    [InlineData(7, Wavelet.Db7)]
    [InlineData(8, Wavelet.Db8)]
    [InlineData(9, Wavelet.Db9)]
    [InlineData(10, Wavelet.Db10)]
    public void DaubechiesNHasNVanishingMoments(int n, Wavelet wavelet)
    {
        // the detail of a polynomial of degree n - 1 is 0 where the filter does not wrap; of degree n
        // it is not (ADR 0756)
        int unwrapped = ((64 - (2 * n)) / 2) + 1;
        for (int p = 0; p <= n; p++)
        {
            double[] x = new double[64];
            for (int i = 0; i < 64; i++)
                x[i] = Math.Pow((i - 32.0) / 32.0, p);
            double[] d = Dsp.Dwt(x, wavelet).Detail;
            double top = 0;
            for (int k = 0; k < unwrapped; k++)
                top = Math.Max(top, Math.Abs(d[k]));
            Assert.True(p < n ? top < 1e-13 : top > 1e-9);
        }
    }

    [Theory]
    [InlineData(Wavelet.Haar, 2)]
    [InlineData(Wavelet.Haar, 6)]
    [InlineData(Wavelet.Haar, 64)]
    [InlineData(Wavelet.Db2, 2)]
    [InlineData(Wavelet.Db2, 4)]
    [InlineData(Wavelet.Db2, 10)]
    [InlineData(Wavelet.Db2, 64)]
    [InlineData(Wavelet.Db3, 6)]
    [InlineData(Wavelet.Db5, 4)]
    [InlineData(Wavelet.Db7, 64)]
    [InlineData(Wavelet.Db10, 2)]
    [InlineData(Wavelet.Db10, 10)]
    [InlineData(Wavelet.Db10, 64)]
    public void IdwtInvertsAndKeepsTheEnergy(Wavelet wavelet, int n)
    {
        var rng = new Random(n);
        double[] x = new double[n];
        for (int i = 0; i < n; i++)
            x[i] = (2 * rng.NextDouble()) - 1;
        Dwt w = Dsp.Dwt(x, wavelet);
        double ex = 0, ew = 0;
        foreach (double v in x)
            ex += v * v;
        for (int k = 0; k < n / 2; k++)
            ew += (w.Approximation[k] * w.Approximation[k]) + (w.Detail[k] * w.Detail[k]);
        Assert.True(Math.Abs(ew - ex) <= 1e-14 * ex);
        Near(x, Dsp.Idwt(w.Approximation, w.Detail, wavelet), 1e-14);
    }

    [Theory]
    [InlineData(Wavelet.Haar)]
    [InlineData(Wavelet.Db2)]
    public void APowerOfTwoScalesExactly(Wavelet wavelet)
    {
        var rng = new Random(5);
        double[] x = new double[12];
        for (int i = 0; i < x.Length; i++)
            x[i] = (2 * rng.NextDouble()) - 1;
        Dwt w = Dsp.Dwt(x, wavelet);
        double[] y = Dsp.Idwt(w.Approximation, w.Detail, wavelet);
        foreach (int k in new[] { -1000, 1000 })
        {
            Dwt v = Dsp.Dwt(x.Select(t => Math.ScaleB(t, k)).ToArray(), wavelet);
            Assert.Equal(w.Approximation.Select(t => Math.ScaleB(t, k)), v.Approximation);
            Assert.Equal(w.Detail.Select(t => Math.ScaleB(t, k)), v.Detail);
            double[] z = Dsp.Idwt(v.Approximation, v.Detail, wavelet);
            Assert.Equal(y.Select(t => Math.ScaleB(t, k)), z);
        }
    }

    [Fact]
    public void APartialSumPastTheDoublesDoesNotOverflow()
    {
        double big = double.MaxValue;
        Dwt w = Dsp.Dwt([big, big, -big, big], Wavelet.Db2);
        double want = big * (Db2[0] + Db2[1] - Db2[2] + Db2[3]);
        Assert.True(Math.Abs(w.Approximation[0] - want) <= 1e-15 * want);
        Assert.Equal(double.NegativeInfinity, w.Detail[0]); // -1.67 big, really past the doubles
    }

    public static TheoryData<double[]> BadSamples() =>
        [[], [1.0], [1.0, 2.0, 3.0], [1.0, double.NaN], [1.0, double.PositiveInfinity]];

    [Theory]
    [MemberData(nameof(BadSamples))]
    public void DwtRejectsBadSamples(double[] samples) =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Dwt(samples, Wavelet.Haar));

    [Fact]
    public void RejectsAnUnknownWavelet()
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Dwt([1.0, 2.0], (Wavelet)10));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Idwt([1.0], [2.0], (Wavelet)(-1)));
    }

    public static TheoryData<double[], double[]> BadCoefficients() => new()
    {
        { [], [] },
        { [1.0], [1.0, 2.0] },
        { [1.0, 2.0], [1.0] },
        { [double.NaN], [1.0] },
        { [1.0], [double.PositiveInfinity] },
    };

    [Theory]
    [MemberData(nameof(BadCoefficients))]
    public void IdwtRejectsBadCoefficients(double[] a, double[] d) =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Idwt(a, d, Wavelet.Haar));

    private static double[] Samples64()
    {
        var rng = new Random(741);
        return [.. Enumerable.Range(0, 64).Select(_ => (rng.NextDouble() * 2) - 1)];
    }

    [Theory]
    [InlineData(Wavelet.Haar, 1)]
    [InlineData(Wavelet.Haar, 3)]
    [InlineData(Wavelet.Db2, 2)]
    [InlineData(Wavelet.Db2, 6)]
    public void MultilevelIsDwtLevelByLevel(Wavelet wavelet, int levels)
    {
        double[] x = Samples64();
        double[][] got = Dsp.DwtMultilevel(x, wavelet, levels);
        Assert.Equal(levels + 1, got.Length);
        double[] a = x;
        var want = new List<double[]>();
        for (int l = 0; l < levels; l++)
        {
            Dwt t = Dsp.Dwt(a, wavelet);
            a = t.Approximation;
            want.Insert(0, t.Detail);
        }
        want.Insert(0, a);
        for (int i = 0; i < got.Length; i++)
            Assert.Equal(want[i], got[i]); // each level is Dwt exactly
    }

    [Theory]
    [InlineData(Wavelet.Haar, 1)]
    [InlineData(Wavelet.Db2, 6)]
    public void MultilevelInverseBringsTheSamplesBack(Wavelet wavelet, int levels)
    {
        double[] x = Samples64();
        double[][] c = Dsp.DwtMultilevel(x, wavelet, levels);
        double[] y = Dsp.IdwtMultilevel(c, wavelet);
        Near(x, y, 1e-14);
        double[] a = c[0];
        for (int i = 1; i < c.Length; i++)
            a = Dsp.Idwt(a, c[i], wavelet);
        Assert.Equal(a, y); // each step is Idwt exactly
    }

    [Theory]
    [InlineData(0)]
    [InlineData(-1)]
    public void MultilevelRejectsBadLevels(int levels) =>
        Assert.Equal("levels", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.DwtMultilevel([1.0, 2.0, 3.0, 4.0], Wavelet.Haar, levels)).ParamName);

    [Theory]
    [InlineData(3)]
    [InlineData(31)]
    [InlineData(32)]
    [InlineData(34)]
    [InlineData(int.MaxValue)]
    public void MultilevelRejectsHugeLevels(int levels)
    {
        // a shift uses levels mod 32, so without the guard 1 << 32 is 1 and 1 << 34 is 4, and a
        // later level refuses an odd length, less clearly
        Assert.Contains("divisible by 2", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.DwtMultilevel([1.0, 2.0, 3.0, 4.0], Wavelet.Haar, levels)).Message, StringComparison.Ordinal);
    }

    public static TheoryData<double[], int, string> BadMultilevelSamples() => new()
    {
        { [], 1, "divisible by 2" },
        { [1.0, 2.0, 3.0], 1, "divisible by 2" },
        { [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12], 3, "divisible by 2" },
        { [1.0, double.NaN, 3.0, 4.0], 2, "finite" },
    };

    [Theory]
    [MemberData(nameof(BadMultilevelSamples))]
    public void MultilevelRejectsBadSamples(double[] samples, int levels, string message) =>
        Assert.Contains(message, Assert.ThrowsAny<ArgumentException>(
            () => Dsp.DwtMultilevel(samples, Wavelet.Haar, levels)).Message, StringComparison.Ordinal);

    [Fact]
    public void MultilevelRoundsSubnormalLevelsOnce()
    {
        // haar of 7 ulps of the smallest subnormal, 3 levels: a_3 = 7/(2√2) = 2.47 ulps rounds to
        // 2; rounding each level to the subnormals gives 4.95 → 5, 3.54 → 4, 2.83 → 3
        double tiny = double.Epsilon;
        Assert.Equal(2 * tiny, Dsp.DwtMultilevel([7 * tiny, 0, 0, 0, 0, 0, 0, 0], Wavelet.Haar, 3)[0][0]);
        // the inverse likewise: each sample 7/(2√2) ulps
        double[] x = Dsp.IdwtMultilevel([[7 * tiny], [0.0], [0.0, 0.0], [0.0, 0.0, 0.0, 0.0]], Wavelet.Haar);
        Assert.Equal(Enumerable.Repeat(2 * tiny, 8), x);
    }

    [Fact]
    public void MultilevelReturnsAnIntermediateDetailPastTheDoubles()
    {
        // only an approximation feeds the next level, so only it is refused; d_1 is past the
        // doubles, as one Dwt gives it, and a_2, d_2 fit
        double big = double.MaxValue;
        double[][] c = Dsp.DwtMultilevel([big, -big, big, -big], Wavelet.Db2, 2);
        Assert.True(double.IsFinite(c[0][0]) && double.IsFinite(c[1][0]));
        Assert.Equal([double.PositiveInfinity, double.PositiveInfinity], c[2]);
    }

    [Fact]
    public void MultilevelRefusesAnIntermediateLevelPastTheDoubles()
    {
        double big = 0.9 * double.MaxValue;
        // without the check the next level would refuse infinite samples, less clearly
        Assert.Contains("past the doubles", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.DwtMultilevel([big, big, big, big], Wavelet.Haar, 2)).Message, StringComparison.Ordinal);
        Assert.Contains("past the doubles", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.IdwtMultilevel([[big], [big], [0.0, 0.0]], Wavelet.Haar)).Message, StringComparison.Ordinal);
        // the last level may be past the doubles, as one Dwt or Idwt may
        Assert.Equal(double.PositiveInfinity, Dsp.DwtMultilevel([big, big, big, big], Wavelet.Haar, 1)[0][0]);
        Assert.Equal(double.PositiveInfinity, Dsp.IdwtMultilevel([[big], [big]], Wavelet.Haar)[0]);
    }

    public static TheoryData<double[][]> BadMultilevelCoefficients() =>
    [
        [],
        [[1.0]],
        [[1.0], [2.0, 3.0]],
        [[1.0], [2.0], [3.0, 4.0, 5.0]],
        [[1.0], [2.0], [3.0, 4.0], [5.0, 6.0]],
        [[], []],
        [[1.0], [2.0], [3.0, double.NaN]],
    ];

    [Theory]
    [MemberData(nameof(BadMultilevelCoefficients))]
    public void IdwtMultilevelRejectsBadCoefficients(double[][] c) =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.IdwtMultilevel(c, Wavelet.Haar));

    [Fact]
    public void MultilevelNamesTheBadLength()
    {
        // without these checks a later level would refuse the lengths, but not say which
        Assert.Contains("divisible by 2", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.DwtMultilevel([1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12], Wavelet.Haar, 3)).Message, StringComparison.Ordinal);
        Assert.Contains("first two", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.IdwtMultilevel([[1.0], [2.0, 3.0], [4.0, 5.0, 6.0, 7.0]], Wavelet.Haar)).Message, StringComparison.Ordinal);
        // one array would otherwise fail on the indexer's ArgumentOutOfRangeException
        Assert.Contains("at least two", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.IdwtMultilevel([[1.0]], Wavelet.Haar)).Message, StringComparison.Ordinal);
        Assert.Contains("twice", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.IdwtMultilevel([[1.0], [2.0], [3.0, 4.0], [5.0, 6.0]], Wavelet.Haar)).Message, StringComparison.Ordinal);
    }

    [Fact]
    public void IdwtRejectsCoefficientsWhoseSamplesWouldNotFitInAnArray()
    {
        // 2·half would wrap past int.MaxValue; the guard refuses before reading a coefficient, so
        // a span longer than its one-element array is never read past its end
        double[] one = [1.0];
        int half = (Array.MaxLength / 2) + 1;
        var e = Assert.Throws<ArgumentException>(() => Dsp.Idwt(
            System.Runtime.InteropServices.MemoryMarshal.CreateReadOnlySpan(ref one[0], half),
            System.Runtime.InteropServices.MemoryMarshal.CreateReadOnlySpan(ref one[0], half), Wavelet.Haar));
        Assert.Equal("approximation", e.ParamName);
        Assert.Contains("fit", e.Message, StringComparison.Ordinal);
    }

    [Fact]
    public void IdwtMultilevelRejectsNullArrays()
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.IdwtMultilevel(null!, Wavelet.Haar));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.IdwtMultilevel([[1.0], null!], Wavelet.Haar));
    }

    [Fact]
    public void MultilevelRejectsAnUnknownWavelet()
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.DwtMultilevel([1.0, 2.0], (Wavelet)10, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.IdwtMultilevel([[1.0], [2.0]], (Wavelet)10));
    }
    private static double[] SwtSamples()
    {
        var rng = new Random(757);
        double[] x = new double[64];
        for (int i = 0; i < x.Length; i++)
            x[i] = (2 * rng.NextDouble()) - 1;
        return x;
    }

    private static double[] Roll(double[] x, int k)
    {
        double[] y = new double[x.Length];
        for (int i = 0; i < x.Length; i++)
            y[(i + k) % x.Length] = x[i];
        return y;
    }

    [Theory]
    [InlineData(Wavelet.Haar, 1)]
    [InlineData(Wavelet.Db2, 2)]
    [InlineData(Wavelet.Db5, 4)]
    [InlineData(Wavelet.Db10, 3)]
    public void IswtInvertsSwt(Wavelet wavelet, int levels)
    {
        double[] x = SwtSamples();
        double[][] c = Dsp.Swt(x, wavelet, levels);
        Assert.Equal(levels + 1, c.Length);
        Assert.All(c, v => Assert.Equal(x.Length, v.Length));
        Near(x, Dsp.Iswt(c, wavelet), 1e-14);
    }

    [Theory]
    [InlineData(Wavelet.Haar)]
    [InlineData(Wavelet.Db4)]
    [InlineData(Wavelet.Db10)]
    public void SwtKeepsTheWeightedEnergy(Wavelet wavelet)
    {
        // each level doubles the energy, |a_l|^2 + |d_l|^2 = 2 |a_(l-1)|^2, as H^T H + G^T G = 2I
        double[] x = SwtSamples();
        double[][] c = Dsp.Swt(x, wavelet, 3);
        double e = c[0].Sum(v => v * v) / 8;
        for (int i = 1; i < c.Length; i++)
            e += c[i].Sum(v => v * v) / Math.Pow(2, 4 - i);
        double want = x.Sum(v => v * v);
        Assert.True(Math.Abs(e - want) <= 1e-14 * want, $"{e} != {want}");
    }

    [Theory]
    [InlineData(Wavelet.Haar)]
    [InlineData(Wavelet.Db7)]
    public void SwtIsShiftInvariant(Wavelet wavelet)
    {
        // every coefficient is the same sum in the same order, so a shift moves them exactly
        double[] x = SwtSamples();
        double[][] c = Dsp.Swt(x, wavelet, 3);
        double[][] r = Dsp.Swt(Roll(x, 5), wavelet, 3);
        for (int i = 0; i < c.Length; i++)
            Assert.Equal(Roll(c[i], 5), r[i]);
    }

    [Theory]
    [InlineData(Wavelet.Haar)]
    [InlineData(Wavelet.Db2)]
    [InlineData(Wavelet.Db10)]
    public void SwtFirstLevelAtEvenIndicesIsDwt(Wavelet wavelet)
    {
        double[] x = SwtSamples();
        double[][] c = Dsp.Swt(x, wavelet, 1);
        Dwt w = Dsp.Dwt(x, wavelet);
        Near(w.Approximation, [.. c[0].Where((_, i) => i % 2 == 0)], 1e-15);
        Near(w.Detail, [.. c[1].Where((_, i) => i % 2 == 0)], 1e-15);
    }

    [Fact]
    public void SwtSecondLevelUsesStepTwo()
    {
        // haar at step 2: a_2[k] = (a_1[k] + a_1[k+2])/sqrt2, with a_1[k] = (x_k + x_(k+1))/sqrt2
        double[][] c = Dsp.Swt([1.0, 2.0, 4.0, 8.0], Wavelet.Haar, 2);
        Near([7.5, 7.5, 7.5, 7.5], c[0], 1e-15);
        Near([-4.5, -1.5, 4.5, 1.5], c[1], 1e-15);
    }

    [Theory]
    [InlineData(0)]
    [InlineData(-1)]
    [InlineData(3)]
    [InlineData(31)]
    [InlineData(int.MaxValue)]
    public void SwtRejectsBadLevels(int levels) =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Swt([1.0, 2.0, 3.0, 4.0], Wavelet.Haar, levels));

    [Fact]
    public void SwtRejectsBadSamples()
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Swt([], Wavelet.Haar, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Swt([1.0, 2.0, 3.0], Wavelet.Haar, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Swt([1.0, double.NaN, 3.0, 4.0], Wavelet.Haar, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Swt([1.0, 2.0], (Wavelet)10, 1));
    }

    public static TheoryData<double[][]> BadSwtCoefficients =>
    [
        [],
        [[1.0, 2.0]],
        [[1.0, 2.0], [3.0]],
        [[], []],
        [[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]],
        [[1.0, double.NaN], [3.0, 4.0]],
    ];

    [Theory]
    [MemberData(nameof(BadSwtCoefficients))]
    public void IswtRejectsBadCoefficients(double[][] c) =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Iswt(c, Wavelet.Haar));

    [Fact]
    public void IswtRejectsNullsAndAnUnknownWavelet()
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Iswt(null!, Wavelet.Haar));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Iswt([[1.0, 2.0], null!], Wavelet.Haar));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Iswt([[1.0, 2.0], [3.0, 4.0]], (Wavelet)10));
    }

    [Fact]
    public void SwtRefusesAnIntermediateLevelPastTheDoubles()
    {
        double big = 0.9 * double.MaxValue;
        Assert.Contains("past the doubles", Assert.Throws<ArgumentException>(
            () => Dsp.Swt([big, big, big, big], Wavelet.Haar, 2)).Message, StringComparison.Ordinal);
        // at step 2, x_0 = (a_0 + a_2 + d_0 - d_2)/(2 sqrt2) = 4 big/(2 sqrt2)
        Assert.Contains("past the doubles", Assert.Throws<ArgumentException>(
            () => Dsp.Iswt([[big, big, big, big], [big, big, -big, -big], [0.0, 0.0, 0.0, 0.0]], Wavelet.Haar)).Message,
            StringComparison.Ordinal);
        Assert.Equal(double.PositiveInfinity, Dsp.Swt([big, big, big, big], Wavelet.Haar, 1)[0][0]);
    }

    [Fact]
    public void SwtRoundsSubnormalLevelsOnce()
    {
        // haar of 7 ulps of the smallest subnormal at sample 0, 3 levels: a_3[0] = 7/(2 sqrt2) = 2.47
        // ulps rounds to 2 (each level rounded would give 5, 4, 3)
        double tiny = double.Epsilon;
        double[] x = new double[8];
        x[0] = 7 * tiny;
        Assert.Equal(2 * tiny, Dsp.Swt(x, Wavelet.Haar, 3)[0][0]);
    }

    [Theory]
    [InlineData(Wavelet.Haar, 1, PacketOrder.Natural)]
    [InlineData(Wavelet.Db2, 2, PacketOrder.Frequency)]
    [InlineData(Wavelet.Db5, 4, PacketOrder.Natural)]
    [InlineData(Wavelet.Db10, 3, PacketOrder.Frequency)]
    public void IwptInvertsWpt(Wavelet wavelet, int levels, PacketOrder order)
    {
        double[] x = SwtSamples();
        double[][] c = Dsp.Wpt(x, wavelet, levels, order);
        Assert.Equal(1 << levels, c.Length);
        Assert.All(c, v => Assert.Equal(x.Length >> levels, v.Length));
        Near(x, Dsp.Iwpt(c, wavelet, order), 1e-14);
    }

    [Theory]
    [InlineData(Wavelet.Haar)]
    [InlineData(Wavelet.Db4)]
    [InlineData(Wavelet.Db10)]
    public void WptKeepsTheEnergy(Wavelet wavelet)
    {
        double[] x = SwtSamples();
        double e = Dsp.Wpt(x, wavelet, 3).Sum(v => v.Sum(u => u * u));
        double want = x.Sum(v => v * v);
        Assert.True(Math.Abs(e - want) <= 1e-14 * want, $"{e} != {want}");
    }

    [Theory]
    [InlineData(Wavelet.Haar)]
    [InlineData(Wavelet.Db3)]
    [InlineData(Wavelet.Db8)]
    public void WptSplitsEveryNodeByDwt(Wavelet wavelet)
    {
        // level 3's nodes 2n and 2n + 1 are dwt of level 2's node n, the same sums in the same order
        double[] x = SwtSamples();
        double[][] upper = Dsp.Wpt(x, wavelet, 2), lower = Dsp.Wpt(x, wavelet, 3);
        for (int n = 0; n < upper.Length; n++)
        {
            Dwt t = Dsp.Dwt(upper[n], wavelet);
            Assert.Equal(t.Approximation, lower[2 * n]);
            Assert.Equal(t.Detail, lower[(2 * n) + 1]);
        }
    }

    [Theory]
    [InlineData(Wavelet.Haar)]
    [InlineData(Wavelet.Db7)]
    public void WptFirstNodesAreTheMultilevelCoarsest(Wavelet wavelet)
    {
        double[] x = SwtSamples();
        double[][] c = Dsp.Wpt(x, wavelet, 4);
        double[][] m = Dsp.DwtMultilevel(x, wavelet, 4);
        Assert.Equal(m[0], c[0]);
        Assert.Equal(m[1], c[1]);
    }

    [Fact]
    public void WptFrequencyOrderIsTheGrayCodeOfNatural()
    {
        double[] x = SwtSamples();
        double[][] natural = Dsp.Wpt(x, Wavelet.Db4, 4);
        double[][] frequency = Dsp.Wpt(x, Wavelet.Db4, 4, PacketOrder.Frequency);
        for (int p = 0; p < frequency.Length; p++)
            Assert.Equal(natural[p ^ (p >> 1)], frequency[p]);
    }

    [Theory]
    [InlineData(0)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(6)]
    public void WptFrequencyOrderPutsAToneInItsBand(int band)
    {
        // band b of 8 covers (b, b + 1)/16 cycles a sample; a tone at its centre lands there, at
        // least 0.96 of it except bands 3 and 4, which share 0.19 across a quarter of the rate
        double[] x = [.. Enumerable.Range(0, 512).Select(n => Math.Cos((2 * Math.PI * (band + 0.5) / 16 * n) + 0.3))];
        double[] e = [.. Dsp.Wpt(x, Wavelet.Db10, 3, PacketOrder.Frequency).Select(v => v.Sum(u => u * u))];
        Assert.Equal(band, Array.IndexOf(e, e.Max()));
        Assert.True(e[band] > 0.75 * e.Sum());
    }

    [Theory]
    [InlineData(0)]
    [InlineData(-1)]
    [InlineData(3)]
    [InlineData(31)]
    [InlineData(int.MaxValue)]
    public void WptRejectsBadLevels(int levels) =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Wpt([1.0, 2.0, 3.0, 4.0], Wavelet.Haar, levels));

    [Fact]
    public void WptRejectsBadSamplesAndOrders()
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Wpt([], Wavelet.Haar, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Wpt([1.0, 2.0, 3.0], Wavelet.Haar, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Wpt([1.0, double.NaN, 3.0, 4.0], Wavelet.Haar, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Wpt([1.0, 2.0], (Wavelet)10, 1));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Wpt([1.0, 2.0], Wavelet.Haar, 1, (PacketOrder)2));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Iwpt([[1.0], [2.0]], Wavelet.Haar, (PacketOrder)(-1)));
    }

    public static TheoryData<double[][]> BadWptCoefficients =>
    [
        [],
        [[1.0, 2.0]],
        [[1.0], [2.0], [3.0]],
        [[1.0], [1.0], [1.0], [1.0], [1.0], [1.0]],
        [[1.0], [2.0, 3.0]],
        [[], []],
        [[1.0], [double.NaN]],
    ];

    [Theory]
    [MemberData(nameof(BadWptCoefficients))]
    public void IwptRejectsBadCoefficients(double[][] c) =>
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Iwpt(c, Wavelet.Haar));

    [Fact]
    public void IwptRejectsNullsAndAnUnknownWavelet()
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Iwpt(null!, Wavelet.Haar));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Iwpt([[1.0], null!], Wavelet.Haar));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Iwpt([[1.0], [2.0]], (Wavelet)10));
    }

    [Fact]
    public void WptRefusesAnIntermediateNodePastTheDoubles()
    {
        double big = 0.9 * double.MaxValue;
        Assert.Contains("past the doubles", Assert.Throws<ArgumentException>(
            () => Dsp.Wpt([big, big, big, big], Wavelet.Haar, 2)).Message, StringComparison.Ordinal);
        // the detail node d = 2 big/sqrt2 is split too
        Assert.Contains("past the doubles", Assert.Throws<ArgumentException>(
            () => Dsp.Wpt([big, -big, big, -big], Wavelet.Haar, 2)).Message, StringComparison.Ordinal);
        Assert.Contains("past the doubles", Assert.Throws<ArgumentException>(
            () => Dsp.Iwpt([[0.0], [0.0], [double.MaxValue], [double.MaxValue]], Wavelet.Haar)).Message,
            StringComparison.Ordinal);
        Assert.Equal(double.PositiveInfinity, Dsp.Wpt([big, -big], Wavelet.Haar, 1)[1][0]);
    }

    [Fact]
    public void WptRoundsSubnormalLevelsOnce()
    {
        // haar of 7 ulps of the smallest subnormal at sample 0, 3 levels: node 0 = 7/(2 sqrt2) = 2.47
        // ulps rounds to 2 (each level rounded would give 5, 4, 3)
        double[] x = new double[8];
        x[0] = 7 * double.Epsilon;
        Assert.Equal(2 * double.Epsilon, Dsp.Wpt(x, Wavelet.Haar, 3)[0][0]);
    }

    private static double[][] RandomMatrix(int seed, int rows, int cols)
    {
        Random rng = new(seed);
        double[][] m = new double[rows][];
        for (int r = 0; r < rows; r++)
        {
            m[r] = new double[cols];
            for (int c = 0; c < cols; c++)
                m[r][c] = (2 * rng.NextDouble()) - 1;
        }
        return m;
    }

    private static double[][] Column(double[][] m, Func<double[], double[]> f)
    {
        // f applied to each column of m, the results as columns
        double[][] cols = new double[m[0].Length][];
        for (int c = 0; c < cols.Length; c++)
            cols[c] = f([.. m.Select(row => row[c])]);
        return [.. Enumerable.Range(0, cols[0].Length).Select(r => cols.Select(col => col[r]).ToArray())];
    }

    public static TheoryData<Wavelet> AllWavelets() =>
        [Wavelet.Haar, Wavelet.Db2, Wavelet.Db3, Wavelet.Db4, Wavelet.Db5, Wavelet.Db6, Wavelet.Db7, Wavelet.Db8,
            Wavelet.Db9, Wavelet.Db10];

    [Theory]
    [MemberData(nameof(AllWavelets))]
    public void Idwt2InvertsDwt2(Wavelet wavelet)
    {
        double[][] x = RandomMatrix(31, 8, 12);
        Dwt2 w = Dsp.Dwt2(x, wavelet);
        double[][] y = Dsp.Idwt2(w.Approximation, w.Horizontal, w.Vertical, w.Diagonal, wavelet);
        Assert.Equal(8, y.Length);
        for (int r = 0; r < 8; r++)
        {
            for (int c = 0; c < 12; c++)
                Assert.True(Math.Abs(y[r][c] - x[r][c]) < 2e-14, $"{r},{c}");
        }
    }

    [Theory]
    [MemberData(nameof(AllWavelets))]
    public void Dwt2KeepsTheEnergy(Wavelet wavelet)
    {
        double[][] x = RandomMatrix(32, 6, 10);
        Dwt2 w = Dsp.Dwt2(x, wavelet);
        double e = new[] { w.Approximation, w.Horizontal, w.Vertical, w.Diagonal }
            .Sum(m => m.Sum(row => row.Sum(v => v * v)));
        double want = x.Sum(row => row.Sum(v => v * v));
        Assert.True(Math.Abs(e - want) <= 1e-13 * want);
    }

    [Theory]
    [MemberData(nameof(AllWavelets))]
    public void Dwt2IsDwtAlongRowsThenColumns(Wavelet wavelet)
    {
        double[][] x = RandomMatrix(33, 10, 6);
        double[][] lo = [.. x.Select(r => Dsp.Dwt(r, wavelet).Approximation)];
        double[][] hi = [.. x.Select(r => Dsp.Dwt(r, wavelet).Detail)];
        Dwt2 w = Dsp.Dwt2(x, wavelet);
        Assert.Equal(Column(lo, c => Dsp.Dwt(c, wavelet).Approximation), w.Approximation);
        Assert.Equal(Column(lo, c => Dsp.Dwt(c, wavelet).Detail), w.Horizontal);
        Assert.Equal(Column(hi, c => Dsp.Dwt(c, wavelet).Approximation), w.Vertical);
        Assert.Equal(Column(hi, c => Dsp.Dwt(c, wavelet).Detail), w.Diagonal);
    }

    [Fact]
    public void Dwt2OfAnOuterProductNamesTheDetails()
    {
        // x = u v^T: approximation a_u a_v^T, horizontal (high down the columns) d_u a_v^T, vertical a_u d_v^T,
        // diagonal d_u d_v^T
        double[] u = RandomMatrix(34, 1, 8)[0], v = RandomMatrix(35, 1, 6)[0];
        double[][] x = [.. u.Select(p => v.Select(q => p * q).ToArray())];
        Dwt wu = Dsp.Dwt(u, Wavelet.Db3), wv = Dsp.Dwt(v, Wavelet.Db3);
        Dwt2 w = Dsp.Dwt2(x, Wavelet.Db3);
        (double[][] Got, double[] Rows, double[] Cols)[] checks =
        [
            (w.Approximation, wu.Approximation, wv.Approximation),
            (w.Horizontal, wu.Detail, wv.Approximation),
            (w.Vertical, wu.Approximation, wv.Detail),
            (w.Diagonal, wu.Detail, wv.Detail),
        ];
        foreach ((double[][] got, double[] rows, double[] cols) in checks)
        {
            for (int r = 0; r < rows.Length; r++)
            {
                for (int c = 0; c < cols.Length; c++)
                    Assert.True(Math.Abs(got[r][c] - (rows[r] * cols[c])) < 1e-14, $"{r},{c}");
            }
        }
    }

    public static TheoryData<double[][]> BadMatrices() =>
    [
        [[1.0, 2.0], [1.0, 2.0], [1.0, 2.0]],
        [[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]],
        [],
        [[], []],
        [[1.0, 2.0], [3.0]],
        [[1.0, double.NaN], [3.0, 4.0]],
    ];

    [Theory]
    [MemberData(nameof(BadMatrices))]
    public void Dwt2RejectsBadSamples(double[][] x)
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Dwt2(x, Wavelet.Haar));
    }

    [Fact]
    public void Dwt2RejectsNullsAndUnknownWavelets()
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Dwt2(null!, Wavelet.Haar));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Dwt2([[1.0, 2.0], null!], Wavelet.Haar));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Dwt2([[1.0, 2.0], [3.0, 4.0]], (Wavelet)10));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Idwt2([[1.0]], [[2.0]], [[3.0]], [[4.0]], (Wavelet)(-1)));
    }

    public static TheoryData<double[][], double[][], double[][], double[][]> BadCoefficients2() => new()
    {
        { [[1.0]], [[2.0]], [[3.0]], [[4.0, 5.0]] },
        { [[1.0]], [[2.0]], [[3.0], [3.0]], [[4.0]] },
        { [], [], [], [] },
        { [[1.0]], [[double.PositiveInfinity]], [[3.0]], [[4.0]] },
        { [[1.0], [1.0, 2.0]], [[2.0]], [[3.0]], [[4.0]] },
    };

    [Theory]
    [MemberData(nameof(BadCoefficients2))]
    public void Idwt2RejectsBadCoefficients(double[][] a, double[][] h, double[][] v, double[][] d)
    {
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Idwt2(a, h, v, d, Wavelet.Haar));
    }

    [Fact]
    public void Dwt2ScalesNearTheLargestDouble()
    {
        double big = double.MaxValue;
        double a = Dsp.Dwt2([[0.4 * big, 0.4 * big], [0.4 * big, 0.4 * big]], Wavelet.Haar).Approximation[0][0];
        Assert.True(Math.Abs(a - (0.8 * big)) <= 1e-15 * 0.8 * big);
        foreach (double[] row in Dsp.Idwt2([[0.8 * big]], [[0.0]], [[0.0]], [[0.0]], Wavelet.Haar))
        {
            foreach (double y in row)
                Assert.True(Math.Abs(y - (0.4 * big)) <= 1e-15 * 0.4 * big);
        }
        Assert.Equal(double.PositiveInfinity,
            Dsp.Dwt2([[0.6 * big, 0.6 * big], [0.6 * big, 0.6 * big]], Wavelet.Haar).Approximation[0][0]);
    }

    [Fact]
    public void Dwt2RoundsSubnormalsOnce()
    {
        // haar of [[5, 0], [5, 0]] ulps of the smallest subnormal: approximation and vertical 10/2 = 5 ulps exactly;
        // rounding each pass gives 5/sqrt2 = 3.54 -> 4, then 8/sqrt2 = 5.66 -> 6
        double t = double.Epsilon;
        Dwt2 w = Dsp.Dwt2([[5 * t, 0.0], [5 * t, 0.0]], Wavelet.Haar);
        Assert.Equal(5 * t, w.Approximation[0][0]);
        Assert.Equal(5 * t, w.Vertical[0][0]);
        Assert.Equal(0.0, w.Horizontal[0][0]);
        Assert.Equal(0.0, w.Diagonal[0][0]);
    }

    [Fact]
    public void Dwt2PartialSumsPastTheDoublesAreNotLost()
    {
        // t p q^T with db10, q the signs of the taps, p the same for 5 rows and opposite after: down column 0 the
        // partial sums reach 1.71 sum|h| t > the largest double, the sum 0.89 sum|h| t; the taps are idwt of an
        // impulse approximation
        double[] unit = new double[10];
        unit[0] = 1;
        double[] h = Dsp.Idwt(unit, new double[10], Wavelet.Db10);
        double[] q = [.. h.Select(v => (double)Math.Sign(v))];
        double[] p = [.. q.Select((v, j) => j < 5 ? v : -v)];
        double t = 0.99 * Math.ScaleB(1.0, 1022);
        double[][] x = [.. p.Select(pr => q.Select(qc => t * pr * qc).ToArray())];
        double want = Dsp.Dwt([.. p.Select(v => t * v)], Wavelet.Db10).Approximation[0]
            * Dsp.Dwt(q, Wavelet.Db10).Approximation[0];
        double got = Dsp.Dwt2(x, Wavelet.Db10).Approximation[0][0];
        Assert.True(Math.Abs(got - want) <= 1e-14 * Math.Abs(want), $"{got} {want}");
    }

    [Theory]
    [MemberData(nameof(AllWavelets))]
    public void Idwt2MultilevelInverts(Wavelet wavelet)
    {
        double[][] x = RandomMatrix(41, 16, 24);
        Dwt2Multilevel w = Dsp.Dwt2Multilevel(x, wavelet, 3);
        double[][] y = Dsp.Idwt2Multilevel(w.Approximation, w.Horizontal, w.Vertical, w.Diagonal, wavelet);
        Assert.Equal(16, y.Length);
        for (int r = 0; r < 16; r++)
        {
            for (int c = 0; c < 24; c++)
                Assert.True(Math.Abs(y[r][c] - x[r][c]) < 4e-14, $"{r},{c}");
        }
    }

    [Theory]
    [MemberData(nameof(AllWavelets))]
    public void Dwt2MultilevelKeepsTheEnergy(Wavelet wavelet)
    {
        double[][] x = RandomMatrix(42, 8, 16);
        Dwt2Multilevel w = Dsp.Dwt2Multilevel(x, wavelet, 3);
        double e = new[] { w.Approximation }.Concat(w.Horizontal).Concat(w.Vertical).Concat(w.Diagonal)
            .Sum(m => m.Sum(row => row.Sum(v => v * v)));
        double want = x.Sum(row => row.Sum(v => v * v));
        Assert.True(Math.Abs(e - want) <= 1e-13 * want);
    }

    [Theory]
    [MemberData(nameof(AllWavelets))]
    public void Dwt2MultilevelIsDwt2LevelByLevel(Wavelet wavelet)
    {
        double[][] x = RandomMatrix(43, 16, 8);
        x[0][0] = 1.5; // the top at least 1, so nothing is scaled
        Dwt2Multilevel w = Dsp.Dwt2Multilevel(x, wavelet, 3);
        double[][] a = x;
        for (int level = 0; level < 3; level++)
        {
            Dwt2 t = Dsp.Dwt2(a, wavelet);
            Assert.Equal(t.Horizontal, w.Horizontal[2 - level]);
            Assert.Equal(t.Vertical, w.Vertical[2 - level]);
            Assert.Equal(t.Diagonal, w.Diagonal[2 - level]);
            a = t.Approximation;
        }
        Assert.Equal(a, w.Approximation);
    }

    [Theory]
    [InlineData(0)]
    [InlineData(-1)]
    [InlineData(31)]
    [InlineData(3)]
    public void Dwt2MultilevelRejectsBadLevels(int levels)
    {
        double[][] x = [.. Enumerable.Range(0, 4).Select(_ => new double[4])];
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Dwt2Multilevel(x, Wavelet.Haar, levels));
    }

    [Theory]
    [InlineData(4, 6)]
    [InlineData(6, 4)]
    public void Dwt2MultilevelNeedsShapesDivisible(int rows, int cols)
    {
        double[][] x = [.. Enumerable.Range(0, rows).Select(_ => new double[cols])];
        Assert.Contains("divisible by 2", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.Dwt2Multilevel(x, Wavelet.Haar, 2)).Message, StringComparison.Ordinal);
    }

    [Fact]
    public void Idwt2MultilevelRejectsBadCoefficients()
    {
        double[][] a = [[1.0]], one = [[2.0]], two = [[2.0, 2.0], [2.0, 2.0]];
        double[][][] good = [one, two];
        (double[][][] H, double[][][] V, double[][][] D, string Message)[] bad =
        [
            ([one], good, good, "same nonzero count"),
            ([], [], [], "same nonzero count"),
            (good, [one, [[2.0, 2.0], [2.0, 2.0], [2.0, 2.0]]], good, "times 2"),
            (good, good, [[[2.0, 2.0]], two], "times 2"),
            (good, good, [one, [[2.0, double.NaN], [2.0, 2.0]]], "finite"),
        ];
        foreach ((double[][][] h, double[][][] v, double[][][] d, string message) in bad)
        {
            Assert.Contains(message, Assert.ThrowsAny<ArgumentException>(
                () => Dsp.Idwt2Multilevel(a, h, v, d, Wavelet.Haar)).Message, StringComparison.Ordinal);
        }
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Idwt2Multilevel(a, null!, good, good, Wavelet.Haar));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Idwt2Multilevel(a, good, good, good, (Wavelet)(-1)));
    }

    [Fact]
    public void Dwt2MultilevelRefusesAnApproximationPastTheDoubles()
    {
        double big = double.MaxValue;
        double[][] Fill(double v, int n) => [.. Enumerable.Range(0, n).Select(_ => Enumerable.Repeat(v, n).ToArray())];
        Assert.Contains("past the doubles", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.Dwt2Multilevel(Fill(0.6 * big, 4), Wavelet.Haar, 2)).Message, StringComparison.Ordinal);
        double[][] z = Fill(0, 2);
        Assert.Contains("past the doubles", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.Idwt2Multilevel([[big]], [[[big]], z], [[[big]], z], [[[big]], z], Wavelet.Haar)).Message,
            StringComparison.Ordinal);
        Assert.Equal(double.PositiveInfinity, Dsp.Dwt2Multilevel(Fill(0.3 * big, 4), Wavelet.Haar, 2).Approximation[0][0]);
    }

    private static double[][][] Swt2Arrays(Swt2 w) =>
        [w.Approximation, .. w.Horizontal, .. w.Vertical, .. w.Diagonal];

    [Theory]
    [MemberData(nameof(AllWavelets))]
    public void Iswt2Inverts(Wavelet wavelet)
    {
        double[][] x = RandomMatrix(51, 8, 16);
        Swt2 w = Dsp.Swt2(x, wavelet, 3);
        double[][] y = Dsp.Iswt2(w.Approximation, w.Horizontal, w.Vertical, w.Diagonal, wavelet);
        for (int r = 0; r < 8; r++)
        {
            for (int c = 0; c < 16; c++)
                Assert.True(Math.Abs(y[r][c] - x[r][c]) < 4e-14, $"{r},{c}");
        }
    }

    [Theory]
    [MemberData(nameof(AllWavelets))]
    public void Swt2KeepsTheWeightedEnergy(Wavelet wavelet)
    {
        // 4 times each approximation's energy is the next level's four arrays' energy
        double[][] x = RandomMatrix(52, 8, 8);
        Swt2 w = Dsp.Swt2(x, wavelet, 3);
        static double Energy(double[][] m) => m.Sum(row => row.Sum(v => v * v));
        double e = Energy(w.Approximation) / 64;
        for (int i = 0; i < 3; i++)
            e += (Energy(w.Horizontal[i]) + Energy(w.Vertical[i]) + Energy(w.Diagonal[i])) / Math.Pow(4, 3 - i);
        double want = Energy(x);
        Assert.True(Math.Abs(e - want) <= 1e-13 * want);
    }

    [Theory]
    [MemberData(nameof(AllWavelets))]
    public void Swt2LevelOneIsDwt2AtTheEvenPlaces(Wavelet wavelet)
    {
        double[][] x = RandomMatrix(53, 8, 12);
        x[0][0] = 1.5; // the top at least 1, so nothing is scaled
        Swt2 w = Dsp.Swt2(x, wavelet, 1);
        Dwt2 d = Dsp.Dwt2(x, wavelet);
        static double[][] Even(double[][] m) =>
            [.. m.Where((_, r) => r % 2 == 0).Select(row => row.Where((_, c) => c % 2 == 0).ToArray())];
        Assert.Equal(d.Approximation, Even(w.Approximation));
        Assert.Equal(d.Horizontal, Even(w.Horizontal[0]));
        Assert.Equal(d.Vertical, Even(w.Vertical[0]));
        Assert.Equal(d.Diagonal, Even(w.Diagonal[0]));
    }

    [Theory]
    [MemberData(nameof(AllWavelets))]
    public void Swt2LevelOneIsSwtByRowsThenColumns(Wavelet wavelet)
    {
        double[][] x = RandomMatrix(54, 4, 6);
        x[0][0] = 2.5;
        Swt2 w = Dsp.Swt2(x, wavelet, 1);
        double[][][] rows = [.. x.Select(r => Dsp.Swt(r, wavelet, 1))];
        double[][] lo = [.. rows.Select(r => r[0])], hi = [.. rows.Select(r => r[1])];
        foreach ((double[][] m, double[][] a, double[][] d) in new[]
            { (lo, w.Approximation, w.Horizontal[0]), (hi, w.Vertical[0], w.Diagonal[0]) })
        {
            for (int c = 0; c < 6; c++)
            {
                double[][] col = Dsp.Swt(m.Select(r => r[c]).ToArray(), wavelet, 1);
                for (int r = 0; r < 4; r++)
                {
                    Assert.Equal(col[0][r], a[r][c]);
                    Assert.Equal(col[1][r], d[r][c]);
                }
            }
        }
    }

    [Theory]
    [InlineData(Wavelet.Haar)]
    [InlineData(Wavelet.Db2)]
    [InlineData(Wavelet.Db7)]
    public void Swt2IsShiftInvariant(Wavelet wavelet)
    {
        double[][] x = RandomMatrix(55, 8, 8);
        static double[][] Roll(double[][] m) =>
            [.. Enumerable.Range(0, 8).Select(r => Enumerable.Range(0, 8).Select(c => m[(r + 5) % 8][(c + 3) % 8]).ToArray())];
        double[][][] w = Swt2Arrays(Dsp.Swt2(x, wavelet, 3));
        double[][][] v = Swt2Arrays(Dsp.Swt2(Roll(x), wavelet, 3));
        for (int i = 0; i < w.Length; i++)
            Assert.Equal(Roll(w[i]), v[i]);
    }

    [Theory]
    [InlineData(0)]
    [InlineData(-1)]
    [InlineData(31)]
    [InlineData(3)]
    public void Swt2RejectsBadLevels(int levels)
    {
        double[][] x = [.. Enumerable.Range(0, 4).Select(_ => new double[4])];
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Swt2(x, Wavelet.Haar, levels));
    }

    [Theory]
    [InlineData(4, 6)]
    [InlineData(6, 4)]
    [InlineData(2, 4)]
    public void Swt2NeedsShapesDivisible(int rows, int cols)
    {
        double[][] x = [.. Enumerable.Range(0, rows).Select(_ => new double[cols])];
        Assert.Contains("divisible by 2", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.Swt2(x, Wavelet.Haar, 2)).Message, StringComparison.Ordinal);
    }

    [Fact]
    public void Iswt2RejectsBadCoefficients()
    {
        static double[][] Ones(int r, int c, double v = 1) =>
            [.. Enumerable.Range(0, r).Select(_ => Enumerable.Repeat(v, c).ToArray())];
        double[][] a = Ones(4, 4);
        double[][][] good = [a, a];
        (double[][][] H, double[][][] V, double[][][] D, string Message)[] bad =
        [
            ([a], good, good, "same nonzero count"),
            ([], [], [], "same nonzero count"),
            (good, [a, Ones(4, 2)], good, "approximation's shape"),
            (good, good, [a, Ones(2, 4)], "approximation's shape"),
            (good, good, [a, Ones(4, 4, double.PositiveInfinity)], "finite"),
        ];
        foreach ((double[][][] h, double[][][] v, double[][][] d, string message) in bad)
        {
            Assert.Contains(message, Assert.ThrowsAny<ArgumentException>(
                () => Dsp.Iswt2(a, h, v, d, Wavelet.Haar)).Message, StringComparison.Ordinal);
        }
        double[][][] small = [Ones(2, 4), Ones(2, 4)];
        Assert.Contains("divisible by 2", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.Iswt2(Ones(2, 4), small, small, small, Wavelet.Haar)).Message, StringComparison.Ordinal);
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Iswt2(a, null!, good, good, Wavelet.Haar));
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Iswt2(a, good, good, good, (Wavelet)(-1)));
    }

    [Fact]
    public void Swt2RefusesAnApproximationPastTheDoubles()
    {
        double big = double.MaxValue;
        double[] s = [1, 1, -1, -1];
        double[][] Make(Func<int, int, double> f) =>
            [.. Enumerable.Range(0, 4).Select(r => Enumerable.Range(0, 4).Select(c => f(r, c)).ToArray())];
        Assert.Contains("past the doubles", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.Swt2(Make((_, _) => 0.6 * big), Wavelet.Haar, 2)).Message, StringComparison.Ordinal);
        double[][] z = Make((_, _) => 0);
        Assert.Contains("past the doubles", Assert.ThrowsAny<ArgumentException>(
            () => Dsp.Iswt2(Make((_, _) => big), [Make((r, _) => s[r] * big), z], [Make((_, c) => s[c] * big), z],
                [Make((r, c) => s[r] * s[c] * big), z], Wavelet.Haar)).Message, StringComparison.Ordinal);
        Assert.Equal(double.PositiveInfinity, Dsp.Swt2(Make((_, _) => 0.3 * big), Wavelet.Haar, 2).Approximation[0][0]);
    }

    [Fact]
    public void ErrorsNameThePublicParameter()
    {
        // ADR 0839: the error named a helper's parameter, not the public method's
        double big = 0.9 * double.MaxValue;
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Dsp.DwtMultilevel([big, big, big, big], Wavelet.Haar, 2)).ParamName);
        Assert.Equal("coefficients", Assert.ThrowsAny<ArgumentException>(() => Dsp.IdwtMultilevel([[big], [big], [0.0, 0.0]], Wavelet.Haar)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Dsp.Swt([big, big, big, big], Wavelet.Haar, 2)).ParamName);
        Assert.Equal("coefficients", Assert.ThrowsAny<ArgumentException>(() => Dsp.Iswt([[big, big, big, big], [big, big, big, -big], [0.0, 0.0, 0.0, 0.0]], Wavelet.Haar)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Dsp.Wpt([big, big, big, big], Wavelet.Haar, 2)).ParamName);
    }

    [Fact]
    public void TwoDimensionalErrorsNameThePublicParameter()
    {
        // ADR 0839: the error named a helper's parameter, not the public method's
        double big = 0.9 * double.MaxValue;
        double[][] b1 = [[big]], z2 = [[0.0, 0.0], [0.0, 0.0]], z4 = [new double[4], new double[4], new double[4], new double[4]];
        double[][] b4 = [[big, big, big, big], [big, big, big, big], [big, big, big, big], [big, big, big, big]];
        Assert.Equal("coefficients", Assert.ThrowsAny<ArgumentException>(() => Dsp.Iwpt([[big], [big], [0.0], [0.0]], Wavelet.Haar)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Dsp.Dwt2Multilevel(b4, Wavelet.Haar, 2)).ParamName);
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Dsp.Swt2(b4, Wavelet.Haar, 2)).ParamName);
        Assert.Equal("approximation", Assert.ThrowsAny<ArgumentException>(() => Dsp.Idwt2Multilevel(b1, [b1, z2], [b1, z2], [b1, z2], Wavelet.Haar)).ParamName);
        // signs (1 for +big) that a search found to overflow the first of two levels
        double[][] h = Signs([[1, 0, 0, 0], [1, 1, 0, 0], [1, 1, 0, 1], [1, 0, 1, 1]], big);
        double[][] v = Signs([[0, 0, 1, 1], [0, 0, 0, 0], [0, 1, 1, 0], [1, 1, 1, 1]], big);
        double[][] d = Signs([[0, 1, 1, 1], [0, 1, 0, 1], [1, 0, 1, 1], [1, 1, 1, 0]], big);
        Assert.Equal("approximation", Assert.ThrowsAny<ArgumentException>(() => Dsp.Iswt2(b4, [h, z4], [v, z4], [d, z4], Wavelet.Haar)).ParamName);
    }

    private static double[][] Signs(int[][] plus, double big)
    {
        return [.. plus.Select(row => row.Select(p => p == 1 ? big : -big).ToArray())];
    }
}
