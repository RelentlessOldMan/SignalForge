using Xunit;

namespace SignalForge.Tests;

/// <summary>AR order selection (conventions: AR order selection; ADR 0206).</summary>
public class ArOrderSelectionTests
{
    [Fact]
    public void PicksTheOrderOfAnAr2Process()
    {
        var rng = new Random(57);
        var x = new double[5000];
        for (int i = 2; i < x.Length; i++)
        {
            double u1 = 1.0 - rng.NextDouble(), u2 = rng.NextDouble();
            double w = Math.Sqrt(-2 * Math.Log(u1)) * Math.Cos(2 * Math.PI * u2);
            x[i] = (1.2 * x[i - 1]) - (0.6 * x[i - 2]) + w;
        }
        var s = Dsp.ArOrderSelection(x, 10);
        Assert.Equal(2, s.AicOrder);
        Assert.InRange(s.FpeOrder, 2, 4);
    }

    private static double[] Ar2(int n, int seed)
    {
        var rng = new Random(seed);
        var x = new double[n];
        for (int i = 2; i < n; i++)
            x[i] = (1.2 * x[i - 1]) - (0.6 * x[i - 2]) + rng.NextDouble() - 0.5;
        double top = x.Max(Math.Abs);
        return [.. x.Select(v => v / top * 1.5)];
    }

    [Theory]
    [InlineData(1000)]
    [InlineData(-900)]
    [InlineData(-520)]
    public void ARecordPastTheSquaresSelectsAsAtUnitScale(int shift)
    {
        // errors and FPE times 2^(2 shift): +inf, 0 or subnormal; the AIC shifted by N 2 shift ln 2,
        // still finite; the same orders (ADR 0686)
        double[] x = Ar2(40, 59);
        var b = Dsp.ArOrderSelection(x, 5);
        Assert.True(b.FpeOrder > 0 && b.AicOrder > 0);
        var r = Dsp.ArOrderSelection([.. x.Select(v => Math.ScaleB(v, shift))], 5);
        Assert.Equal(b.Errors.Select(v => Math.ScaleB(v, 2 * shift)), r.Errors);
        Assert.Equal(b.Fpe.Select(v => Math.ScaleB(v, 2 * shift)), r.Fpe);
        for (int p = 0; p <= 5; p++)
        {
            double expected = b.Aic[p] + (40 * 2 * shift * Math.Log(2));
            Assert.True(Math.Abs(r.Aic[p] - expected) <= 1e-15 * Math.Abs(expected), $"order {p}");
        }
        Assert.Equal((b.FpeOrder, b.AicOrder), (r.FpeOrder, r.AicOrder));
    }

    [Fact]
    public void ANormalErrorGivesTheAicOfItsOwnLog()
    {
        var r = Dsp.ArOrderSelection([.. Ar2(40, 59).Select(v => Math.ScaleB(v, 300))], 5);
        Assert.Equal(Enumerable.Range(0, 6).Select(p => (40 * Math.Log(r.Errors[p])) + (2 * p)), r.Aic);
    }
}
