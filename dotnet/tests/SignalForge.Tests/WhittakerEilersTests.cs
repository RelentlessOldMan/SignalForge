using Xunit;

namespace SignalForge.Tests;

/// <summary>Whittaker–Eilers smoother (ADR 0715).</summary>
public class WhittakerEilersTests
{
    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    [InlineData(6)]
    public void KeepsPolynomialsBelowTheOrder(int order)
    {
        // D_d of a polynomial of degree d − 1 is 0, so integer samples come back exactly
        double[] x = [.. Enumerable.Range(0, 20).Select(k =>
        {
            double v = 0;
            for (int j = 0; j < order; j++)
                v = v * k + (j + 1) * (j % 2 == 0 ? 1 : -1);
            return v;
        })];
        Assert.Equal(x, Dsp.WhittakerEilers(x, 1e6, order));
    }

    [Fact]
    public void CycleHasNoMomentsBelowTheOrder()
    {
        // kᵖD_dᵀ = 0 for p < d, so the cycle is orthogonal to 1, k and k² at order 3
        var rng = new Random(5);
        double[] x = [.. Enumerable.Range(0, 100).Select(_ => rng.NextDouble() - 0.5)];
        double[] t = Dsp.WhittakerEilers(x, 50.0, 3);
        for (int p = 0; p < 3; p++)
        {
            double m = 0;
            for (int k = 0; k < x.Length; k++)
                m += Math.Pow(k / 100.0, p) * (x[k] - t[k]);
            Assert.True(Math.Abs(m) < 1e-11, $"moment {p}: {m}");
        }
    }

    [Fact]
    public void OrderTwoIsHodrickPrescott()
    {
        var rng = new Random(2);
        double[] x = [.. Enumerable.Range(0, 50).Select(_ => rng.NextDouble() - 0.5)];
        foreach (double lam in new[] { 0.25, 1.0, 1600.0 })
            Assert.Equal(Dsp.HodrickPrescott(x, lam), Dsp.WhittakerEilers(x, lam));
    }

    [Theory]
    [InlineData(1000)]
    [InlineData(-1000)]
    [InlineData(-1070)]
    public void ScalesWithTheSamples(int shift)
    {
        double[] x = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5, 3.0];
        double[] plain = Dsp.WhittakerEilers(x, 3.0, 4);
        double[] scaled = Dsp.WhittakerEilers([.. x.Select(v => Math.ScaleB(v, shift))], 3.0, 4);
        Assert.Equal(plain.Select(v => Math.ScaleB(v, shift)).ToArray(), scaled);
    }

    [Fact]
    public void ShortInputsAndNoSmoothingComeBack()
    {
        Assert.Equal([1.0, 4.0, 2.0], Dsp.WhittakerEilers([1.0, 4.0, 2.0], 10.0, 3));
        Assert.Equal([1.0, 4.0, 2.0, 5.0], Dsp.WhittakerEilers([1.0, 4.0, 2.0, 5.0], 0.0, 1));
        Assert.Equal(new double[6], Dsp.WhittakerEilers(new double[6], 9.0, 5));
    }

    [Theory]
    [InlineData(0)]
    [InlineData(7)]
    public void RejectsBadOrder(int order) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.WhittakerEilers([1.0, 2.0, 3.0], 1.0, order));

    [Theory]
    [InlineData(-1.0)]
    [InlineData(double.NaN)]
    [InlineData(double.PositiveInfinity)]
    public void RejectsBadSmoothing(double smoothing) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => Dsp.WhittakerEilers([1.0, 2.0, 3.0], smoothing, 1));

    [Fact]
    public void RejectsBadSamples()
    {
        Assert.Throws<ArgumentException>(() => Dsp.WhittakerEilers([], 1.0, 1));
        Assert.Throws<ArgumentException>(() => Dsp.WhittakerEilers([1.0, double.NaN, 3.0], 1.0, 1));
    }
}
