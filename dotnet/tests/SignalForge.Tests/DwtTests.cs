using Xunit;

namespace SignalForge.Tests;

/// <summary>Discrete wavelet transform, one level, periodic (ADR 0736).</summary>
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
    [InlineData(Wavelet.Haar, 2)]
    [InlineData(Wavelet.Haar, 6)]
    [InlineData(Wavelet.Haar, 64)]
    [InlineData(Wavelet.Db2, 2)]
    [InlineData(Wavelet.Db2, 4)]
    [InlineData(Wavelet.Db2, 10)]
    [InlineData(Wavelet.Db2, 64)]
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
        Assert.ThrowsAny<ArgumentException>(() => Dsp.Dwt([1.0, 2.0], (Wavelet)7));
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
}
