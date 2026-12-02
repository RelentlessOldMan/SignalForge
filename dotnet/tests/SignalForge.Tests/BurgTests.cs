using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Burg AR fit (conventions: Burg AR fit; ADR 0205).</summary>
public class BurgTests
{
    [Fact]
    public void RecoversARealAr1Model()
    {
        var rng = new Random(54);
        var x = new double[20000];
        for (int i = 1; i < x.Length; i++)
        {
            double u1 = 1.0 - rng.NextDouble(), u2 = rng.NextDouble();
            x[i] = (0.7 * x[i - 1]) + (Math.Sqrt(-2 * Math.Log(u1)) * Math.Cos(2 * Math.PI * u2));
        }
        var fit = Dsp.Burg(x, 1);
        Assert.Equal(-0.7, fit.Coefficients[1], 0.02);
        Assert.Equal(1.0, fit.Error, 0.05);
    }

    private static Complex[] Ar1(int n, Complex phi, int seed)
    {
        var rng = new Random(seed);
        var x = new Complex[n];
        for (int i = 1; i < n; i++)
            x[i] = (phi * x[i - 1]) + new Complex(rng.NextDouble() - 0.5, phi.Imaginary == 0 ? 0 : rng.NextDouble() - 0.5);
        double top = x.Max(v => Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        return [.. x.Select(v => v / top * 1.5)];
    }

    [Theory]
    [InlineData(1000, false)]
    [InlineData(-900, false)]
    [InlineData(1000, true)]
    [InlineData(-900, true)]
    public void ARecordPastTheSquaresFitsAsAtUnitScale(int shift, bool isComplex)
    {
        // The squares of samples at 2^1000 or 2^-900 leave the doubles, but the fit does not depend
        // on scale: the same filter and reflections, the error times 2^(2 shift), +inf or 0 (ADR 0686)
        Complex[] x = Ar1(64, isComplex ? Complex.FromPolarCoordinates(0.6, 0.8) : 0.5, 58);
        Complex[] big = [.. x.Select(v => new Complex(Math.ScaleB(v.Real, shift), Math.ScaleB(v.Imaginary, shift)))];
        ComplexLevinson baseFit = Dsp.Burg(x, 3), fit = Dsp.Burg(big, 3);
        Assert.Equal(baseFit.Coefficients, fit.Coefficients);
        Assert.Equal(baseFit.Reflection, fit.Reflection);
        Assert.Equal(shift > 0 ? double.PositiveInfinity : 0.0, fit.Error);
        if (!isComplex)
        {
            Levinson real = Dsp.Burg([.. big.Select(v => v.Real)], 3);
            Assert.Equal(shift > 0 ? double.PositiveInfinity : 0.0, real.Error);
        }
    }
}
