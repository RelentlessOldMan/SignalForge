using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Ambiguity function (conventions: Ambiguity function; ADR 0916).</summary>
public class AmbiguityTests
{
    private static Complex[] Noise(int seed, int n)
    {
        var rng = new Random(seed);
        return [.. Enumerable.Range(0, n).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
    }

    [Fact]
    public void ZeroDopplerIsTheAutocorrelation()
    {
        Complex[] x = Noise(1, 20);
        Complex[][] a = Dsp.AmbiguityFunction(x, [0.0]);
        Assert.Single(a);
        Complex[] want = Dsp.CrossCorrelation(x, x);
        Assert.Equal(39, a[0].Length);
        for (int k = 0; k < want.Length; k++)
            Assert.True(Complex.Abs(a[0][k] - want[k]) < 1e-12);
    }

    [Fact]
    public void RectangleDirichlet()
    {
        const int n = 16;
        double[] f = [0.03, 0.2, 1.0 / 16];
        Complex[][] a = Dsp.AmbiguityFunction(Enumerable.Repeat(1.0, n).ToArray(), f);
        for (int i = 0; i < f.Length; i++)
        {
            double want = Math.Abs(Math.Sin(Math.PI * f[i] * n) / Math.Sin(Math.PI * f[i]));
            Assert.True(Math.Abs(Complex.Abs(a[i][n - 1]) - want) < 1e-12);
        }
    }

    [Fact]
    public void PeakAndSymmetry()
    {
        Complex[] x = Noise(3, 12);
        double[] f = [.. Enumerable.Range(0, 21).Select(i => -0.5 + (i / 20.0))];
        Complex[][] a = Dsp.AmbiguityFunction(x, f);
        double energy = x.Sum(v => v.Magnitude * v.Magnitude);
        Assert.True(Math.Abs(a[10][11].Magnitude - energy) < 1e-12);
        for (int r = 0; r < 21; r++)
        {
            for (int k = 0; k < 23; k++)
            {
                Assert.True(a[r][k].Magnitude <= energy + 1e-12);
                Assert.True(Math.Abs(a[r][k].Magnitude - a[20 - r][22 - k].Magnitude) < 1e-12);
            }
        }
    }

    [Fact]
    public void DopplerIsPeriodic()
    {
        Complex[][] a = Dsp.AmbiguityFunction([1.0, -2.0, 0.5, 3.0], [0.3, 1.3, -0.7]);
        for (int k = 0; k < 7; k++)
        {
            Assert.True(Complex.Abs(a[0][k] - a[1][k]) < 1e-12);
            Assert.True(Complex.Abs(a[0][k] - a[2][k]) < 1e-12);
        }
    }

    [Fact]
    public void HugeDopplerKeepsItsPhase()
    {
        // 2^40 + 0.25 is exact, and so is its product with each n; only the reduction to turns
        // keeps the angle exact
        double[] x = [.. Enumerable.Range(1, 15).Select(i => (double)i)];
        Complex[][] a = Dsp.AmbiguityFunction(x, [0.25, Math.ScaleB(1, 40) + 0.25]);
        for (int k = 0; k < 29; k++)
            Assert.True(Complex.Abs(a[0][k] - a[1][k]) < 1e-12);
    }

    [Fact]
    public void InfiniteImaginaryPart() =>
        Assert.Equal("samples", Assert.ThrowsAny<ArgumentException>(() => Dsp.AmbiguityFunction([Complex.One, new Complex(0, double.PositiveInfinity)], [0.0])).ParamName);

    [Fact]
    public void BarkerZeroDoppler()
    {
        Complex[] a = Dsp.AmbiguityFunction(Waveforms.BarkerCode(13), [0.0])[0];
        Assert.Equal(13, a[12].Real, 12);
        Assert.True(a.Where((_, i) => i != 12).All(v => v.Magnitude < 1 + 1e-12));
    }

    public static TheoryData<double[], double[], string> Bad => new()
    {
        { [], [0.0], "samples" },
        { [1.0, double.NaN], [0.0], "samples" },
        { [1.0], [], "frequencies" },
        { [1.0], [double.PositiveInfinity], "frequencies" },
        { [], [], "samples" },
    };

    [Theory]
    [MemberData(nameof(Bad))]
    public void BadArguments(double[] samples, double[] frequencies, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Dsp.AmbiguityFunction(samples, frequencies)).ParamName);
}
