using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Linear prediction by Levinson-Durbin (conventions: Pulse shaping, Linear prediction; ADR 0149).</summary>
public class LevinsonTests
{
    private static double[] Ar2(int n)
    {
        var rng = new Random(149);
        var x = new double[n];
        for (int i = 2; i < n; i++)
        {
            double w = Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());
            x[i] = 0.75 * x[i - 1] - 0.5 * x[i - 2] + w;
        }
        return x;
    }

    [Fact]
    public void RecoversAnAr2Process()
    {
        var lev = Dsp.Levinson(Dsp.Autocorrelation(Ar2(100_000), 2), 2);
        Assert.Equal(1.0, lev.Coefficients[0]);
        Assert.Equal(-0.75, lev.Coefficients[1], 0.02);
        Assert.Equal(0.5, lev.Coefficients[2], 0.02);
        Assert.Equal(1.0, lev.Error, 0.03);
    }

    [Fact]
    public void ErrorIsTheResidualMeanSquare()
    {
        double[] x = Ar2(500);
        var lev = Dsp.Levinson(Dsp.Autocorrelation(x, 4), 4);
        double[] residual = Dsp.Convolve(x, lev.Coefficients);
        double meanSquare = residual.Sum(v => v * v) / x.Length;
        Assert.Equal(meanSquare, lev.Error, 1e-10 * meanSquare);
    }

    [Theory]
    [InlineData(1003, new[] { 1048576.0, 983040.0, 802560.0, 536175.0 })]
    [InlineData(-1054, new[] { 1048576.0, 983040.0, 802560.0, 536175.0 })]
    [InlineData(-1072, new[] { 5.0, 3.0, 1.0 })]
    public void ScaledLagsGiveTheSameFilter(int j, double[] r)
    {
        // ADR 0821: the filter and reflections do not change with scale, and the error scales
        // exactly; a1·r2 passed the doubles at 2^1003, and subnormal products lost digits
        var want = Dsp.Levinson(r, r.Length - 1);
        var got = Dsp.Levinson([.. r.Select(v => Math.ScaleB(v, j))], r.Length - 1);
        Assert.Equal(want.Coefficients, got.Coefficients);
        Assert.Equal(want.Reflection, got.Reflection);
        Assert.Equal(Math.ScaleB(want.Error, j), got.Error);
        var wantC = Dsp.Levinson([.. r.Select(v => new Complex(v, 0))], r.Length - 1);
        var gotC = Dsp.Levinson([.. r.Select(v => new Complex(Math.ScaleB(v, j), 0))], r.Length - 1);
        Assert.Equal(wantC.Coefficients, gotC.Coefficients);
        Assert.Equal(wantC.Reflection, gotC.Reflection);
        Assert.Equal(Math.ScaleB(wantC.Error, j), gotC.Error);
    }

    [Fact]
    public void ComplexErrorSquaresTheParts()
    {
        // ADR 0835: |k|^2 is re^2 + im^2 in both languages, so E = 2 (1 - 1/2) = 1 exactly
        Assert.Equal(1.0, Dsp.Levinson([new System.Numerics.Complex(2, 0), new System.Numerics.Complex(1, 1)], 1).Error);
    }
}
