using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Saleh, Rapp and Ghorbani amplifier models (conventions: Channel, Amplifier models;
/// ADRs 0114 and 0646).</summary>
public class AmplifierTests
{
    private const double Aa = 2.1587, Ba = 1.1517, Ap = 4.0033, Bp = 9.1040;

    private static (double[] Edges, Complex[] X) Sweep(double loDb, int bins, double step)
    {
        double[] edges = [.. Enumerable.Range(0, bins + 1).Select(i => loDb + step * i)];
        double[] th = [0.2, 1.9, -2.4];
        Complex[] x = [.. Enumerable.Range(0, bins).SelectMany(i =>
            th.Select(t => Complex.FromPolarCoordinates(Math.Pow(10, (edges[i] + edges[i + 1]) / 2 / 20), t)))];
        return (edges, x);
    }

    [Fact]
    public void AmAmPmReadsTheSalehCurvesBack()
    {
        var (edges, x) = Sweep(-30.0, 80, 0.5);
        AmAmPm r = Measurements.AmAmPm(x, Channel.SalehAmplifier(x, Aa, Ba, Ap, Bp), edges);
        for (int i = 0; i < r.LevelsDb.Length; i++)
        {
            double rad = Math.Pow(10, r.LevelsDb[i] / 20);
            Assert.Equal(20 * Math.Log10(Aa / (1 + Ba * rad * rad)), r.GainDb[i], 1e-10);
            Assert.Equal(Ap * rad * rad / (1 + Bp * rad * rad) * 180 / Math.PI, r.PhaseDeg[i], 1e-10);
        }
    }

    [Theory]
    [InlineData(0.5)]
    [InlineData(1.0)]
    [InlineData(2.0)]
    [InlineData(5.0)]
    public void GainCompressionFindsRappsOneDbPoint(double p)
    {
        const double g = 3.0, aSat = 0.5;
        var (edges, x) = Sweep(-160.0, 9000, 0.02);
        AmAmPm r = Measurements.AmAmPm(x, Channel.RappAmplifier(x, g, aSat, p), edges);
        GainCompression c = Measurements.GainCompression(r.LevelsDb, [.. r.LevelsDb.Zip(r.GainDb, (l, gdb) => l + gdb)]);
        double expected = 20 * Math.Log10(aSat / g * Math.Pow(Math.Pow(10, p / 10) - 1, 1 / (2 * p)));
        Assert.Equal(expected, c.InputPointDb, 1e-3);
        Assert.Equal(20 * Math.Log10(g), c.SmallSignalGainDb, 1e-5);
    }

    [Fact]
    public void RappIsContinuousAtTheKneeAndSaturates()
    {
        const double g = 2.0, aSat = 1.0, p = 1.5;
        double knee = aSat / g;
        Complex[] y = Channel.RappAmplifier([knee * (1 - 1e-12), knee, knee * (1 + 1e-12)], g, aSat, p);
        Assert.All(y, v => Assert.Equal(aSat / Math.Pow(2, 1 / (2 * p)), Complex.Abs(v), 1e-11));
        Complex[] big = Channel.RappAmplifier([new Complex(0, 1e200), new Complex(-1e300, 0)], g, aSat, p);
        Assert.Equal(new Complex(0, aSat), big[0]);
        Assert.Equal(new Complex(-aSat, 0), big[1]);
    }

    [Fact]
    public void ZeroStaysZeroAndEmptyStaysEmpty()
    {
        Assert.Equal(Complex.Zero, Channel.SalehAmplifier([Complex.Zero], Aa, Ba, Ap, Bp)[0]);
        Assert.Equal(Complex.Zero, Channel.RappAmplifier([Complex.Zero], 1, 1, 1)[0]);
        Assert.Empty(Channel.RappAmplifier([], 1, 1, 1));
    }

    [Theory]
    [InlineData(0.0, 1.0, 1.0, 1.0)]
    [InlineData(1.0, -1.0, 1.0, 1.0)]
    [InlineData(1.0, 1.0, 1.0, -1.0)]
    [InlineData(1.0, 1.0, double.PositiveInfinity, 1.0)]
    [InlineData(1.0, double.NaN, 1.0, 1.0)]
    public void SalehBadArgumentsThrow(double aa, double ba, double ap, double bp) =>
        Assert.ThrowsAny<ArgumentException>(() => Channel.SalehAmplifier([Complex.One], aa, ba, ap, bp));

    [Theory]
    [InlineData(0.0, 1.0, 1.0)]
    [InlineData(1.0, -1.0, 1.0)]
    [InlineData(1.0, 1.0, 0.0)]
    [InlineData(1.0, 1.0, double.NaN)]
    public void RappBadArgumentsThrow(double g, double aSat, double p) =>
        Assert.ThrowsAny<ArgumentException>(() => Channel.RappAmplifier([Complex.One], g, aSat, p));

    private static readonly double[] Gh = [8.1081, 1.5413, 6.5202, -0.0718, 4.6645, 2.0965, 10.88, -0.003];

    private static Complex[] Ghorbani(Complex[] x, double[] p) =>
        Channel.GhorbaniAmplifier(x, p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7]);

    private static double Direct(double r, double s, double power, double knee, double slope) =>
        s * Math.Pow(r, power) / (1 + knee * Math.Pow(r, power)) + slope * r;

    [Fact]
    public void AmAmPmReadsTheGhorbaniCurvesBack()
    {
        var (edges, x) = Sweep(-30.0, 80, 0.5);
        AmAmPm r = Measurements.AmAmPm(x, Ghorbani(x, Gh), edges);
        for (int i = 0; i < r.LevelsDb.Length; i++)
        {
            double rad = Math.Pow(10, r.LevelsDb[i] / 20);
            Assert.Equal(20 * Math.Log10(Direct(rad, Gh[0], Gh[1], Gh[2], Gh[3]) / rad), r.GainDb[i], 1e-10);
            Assert.Equal(Direct(rad, Gh[4], Gh[5], Gh[6], Gh[7]) * 180 / Math.PI, r.PhaseDeg[i], 1e-8);
        }
    }

    [Fact]
    public void GhorbaniBranchesMeetTheDirectFormEitherSideOfOne()
    {
        double[] radii = [1 - 1e-12, 1.0, 1 + 1e-12, 1.5, 40.0, 1e3];
        Complex[] x = [.. radii.Select(r => Complex.FromPolarCoordinates(r, 0.7))];
        Complex[] y = Ghorbani(x, Gh);
        for (int i = 0; i < x.Length; i++)
        {
            Complex want = Complex.FromPolarCoordinates(Direct(radii[i], Gh[0], Gh[1], Gh[2], Gh[3]),
                0.7 + Direct(radii[i], Gh[4], Gh[5], Gh[6], Gh[7]));
            Assert.True(Complex.Abs(y[i] - want) <= 1e-14 * Complex.Abs(want), $"r = {radii[i]}");
        }
    }

    [Fact]
    public void GhorbaniHugeDriveReadsTheLimit()
    {
        // r^2 overflows; A -> x1/x3 = 1.5 and Phi -> y1/y3 = 0.25
        Complex[] y = Channel.GhorbaniAmplifier([new Complex(1e300, 0)], 3, 2, 2, 0, 1, 2, 4, 0);
        Assert.Equal(1.5 * Math.Cos(0.25), y[0].Real, 1e-15);
        Assert.Equal(1.5 * Math.Sin(0.25), y[0].Imaginary, 1e-15);
    }

    [Fact]
    public void GhorbaniPowerLawPastTheDoublesIsNotFinite()
    {
        Complex[] y = Channel.GhorbaniAmplifier([new Complex(1e200, 0), new Complex(1e-100, 0)], 2, 3, 0, 0, 0, 1, 0, 0);
        Assert.False(double.IsFinite(y[0].Real) && double.IsFinite(y[0].Imaginary));
        Assert.Equal(2e-300, y[1].Real, 2e-315);
    }

    [Fact]
    public void GhorbaniZeroInZeroOut() =>
        Assert.Equal(Complex.Zero, Ghorbani([Complex.Zero], Gh)[0]);

    [Theory]
    [InlineData(0.0, 1.0, 1.0, 1.0, 1.0)]
    [InlineData(-1.0, 1.0, 1.0, 1.0, 1.0)]
    [InlineData(1.0, 0.0, 1.0, 1.0, 1.0)]
    [InlineData(1.0, 1.0, -0.5, 1.0, 1.0)]
    [InlineData(1.0, 1.0, 1.0, -1.0, 1.0)]
    [InlineData(1.0, 1.0, 1.0, 1.0, -0.5)]
    [InlineData(1.0, 1.0, double.PositiveInfinity, 1.0, 1.0)]
    [InlineData(double.NaN, 1.0, 1.0, 1.0, 1.0)]
    public void GhorbaniBadArgumentsThrow(double x1, double x2, double x3, double y2, double y3) =>
        Assert.ThrowsAny<ArgumentException>(() => Channel.GhorbaniAmplifier([Complex.One], x1, x2, x3, 0, 1, y2, y3, 0));

    [Theory]
    [InlineData(double.NaN, 0.0, 0.0)]
    [InlineData(0.0, double.PositiveInfinity, 0.0)]
    [InlineData(0.0, 0.0, double.NegativeInfinity)]
    public void GhorbaniNonFiniteLinearTermsThrow(double x4, double y1, double y4) =>
        Assert.ThrowsAny<ArgumentException>(() => Channel.GhorbaniAmplifier([Complex.One], 1, 1, 1, x4, y1, 1, 1, y4));

    [Fact]
    public void MemoryPolynomialOneCoefficientIsAComplexGain()
    {
        Complex[] x = [new(0.3, -0.1), new(-2, 0), Complex.ImaginaryOne];
        Complex a = new(0.5, 0.25);
        Assert.Equal(x.Select(v => a * v), Channel.MemoryPolynomial(x, [[a]]));
    }

    [Fact]
    public void MemoryPolynomialOneColumnIsMemoryless()
    {
        Complex[] x = [new(0.7, 0.2), new(0, -1.1), new(0.05, 0), new(1.4, -0.9)];
        Complex[][] a = [[new(1, 0.1)], [new(0.2, -0.05)], [new(-0.3, 0.02)]];
        Complex[] y = Channel.MemoryPolynomial(x, a);
        for (int n = 0; n < x.Length; n++)
        {
            double r = Complex.Abs(x[n]);
            Complex want = (a[0][0] * x[n]) + (a[1][0] * x[n] * r) + (a[2][0] * x[n] * r * r);
            Assert.True(Complex.Abs(y[n] - want) <= 1e-15 * Complex.Abs(want));
        }
    }

    [Fact]
    public void MemoryPolynomialIsCausal()
    {
        Complex[][] a = [[1, new(-0.2, 0.1), 0.05], [new(0, 0.01), 0.02, 0], [-0.1, 0, new(0.03, -0.01)]];
        Complex[] x = [.. Enumerable.Range(0, 10).Select(n => Complex.FromPolarCoordinates(0.2 + (n * 1.3 / 9), n))];
        Complex[] z = [.. x];
        z[6] += 0.5;
        Complex[] y = Channel.MemoryPolynomial(x, a), w = Channel.MemoryPolynomial(z, a);
        Assert.Equal(y[..6], w[..6]);
        Assert.All(Enumerable.Range(6, 3), n => Assert.NotEqual(y[n], w[n]));
        Assert.Equal(y[9], w[9]);
    }

    [Fact]
    public void MemoryPolynomialRejectsBadTables()
    {
        Complex[] x = [Complex.One];
        Assert.ThrowsAny<ArgumentException>(() => Channel.MemoryPolynomial(x, []));
        Assert.ThrowsAny<ArgumentException>(() => Channel.MemoryPolynomial(x, [[]]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.MemoryPolynomial(x, [[1, 0.5], [0.1]]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.MemoryPolynomial(x, [[1], null!]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.MemoryPolynomial(x, [[new Complex(double.NaN, 0)]]));
        Assert.ThrowsAny<ArgumentException>(() => Channel.MemoryPolynomial(x, null!));
    }
    [Fact]
    public void SubnormalSamples()
    {
        // ADR 0888: Python's complex x/r took 1/r, past the doubles for a subnormal r
        Complex[] x = [new(3, -4), new(0, 2), new(-5, 0)];
        Complex[] t = [.. x.Select(v => new Complex(Math.ScaleB(v.Real, -1070), Math.ScaleB(v.Imaginary, -1070)))];
        Complex[] y = Channel.GhorbaniAmplifier(t, 2, 1, 0, 0, 0, 1, 0, 0);
        Assert.Equal([.. t.Select(v => v * 2)], y);
        y = Channel.RappAmplifier(t, 1e300, 1e-30, 1);
        for (int i = 0; i < x.Length; i++)
        {
            Complex want = x[i] / Complex.Abs(x[i]) * 1e-30;
            Assert.True(Complex.Abs(y[i] - want) <= 1e-14 * 1e-30, $"sample {i}");
        }
    }
}
