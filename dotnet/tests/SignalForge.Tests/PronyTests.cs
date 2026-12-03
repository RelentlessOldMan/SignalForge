using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Prony's method (ADR 0711).</summary>
public class PronyTests
{
    [Fact]
    public void RecoversADampedCosine()
    {
        Complex z = Complex.FromPolarCoordinates(0.95, 0.7);
        double[] x = [.. Enumerable.Range(0, 20).Select(n => 3.0 * (Complex.Pow(z, n) * Complex.FromPolarCoordinates(1, 0.4)).Real)];
        PronyModel m = Spectral.Prony(x, 2);
        AssertNear([Complex.Conjugate(z), z], m.Poles, 1e-12);
        AssertNear([Complex.FromPolarCoordinates(1.5, -0.4), Complex.FromPolarCoordinates(1.5, 0.4)], m.Amplitudes, 1e-12);
    }

    [Fact]
    public void RealPolesAreRealAndOrderedByMagnitude()
    {
        double[] x = [.. Enumerable.Range(0, 10).Select(n => 2.0 * Math.Pow(0.9, n) + Math.Pow(0.3, n) - 0.5 * Math.Pow(0.6, n))];
        PronyModel m = Spectral.Prony(x, 3);
        Assert.All(m.Poles, p => Assert.Equal(0.0, p.Imaginary));
        AssertNear([0.3, 0.6, 0.9], m.Poles, 1e-10);
        AssertNear([1.0, -0.5, 2.0], m.Amplitudes, 1e-9);
    }

    [Fact]
    public void RecoversComplexModes()
    {
        Complex[] poles = [new(0.6, -0.8), new(1.1, 0), Complex.FromPolarCoordinates(0.7, 2.0)];
        Complex[] amps = [new(1, 2), new(-0.5, 0.25), new(0, -1)];
        Complex[] x = [.. Enumerable.Range(0, 11).Select(n => Enumerable.Range(0, 3).Aggregate(Complex.Zero, (s, k) => s + amps[k] * Complex.Pow(poles[k], n)))];
        PronyModel m = Spectral.Prony(x, 3);
        AssertNear(poles, m.Poles, 1e-10);
        AssertNear(amps, m.Amplitudes, 1e-9);
    }

    [Theory]
    [InlineData(1000)]
    [InlineData(-1000)]
    public void ScalesExactly(int shift)
    {
        double[] x = [1.0, 0.25, 1.5, -0.5, 0.75, 1.25, -1.0, 0.5];
        PronyModel plain = Spectral.Prony(x, 3);
        PronyModel scaled = Spectral.Prony([.. x.Select(v => Math.ScaleB(v, shift))], 3);
        Assert.Equal(plain.Poles, scaled.Poles);
        Assert.Equal(plain.Amplitudes.Select(h => new Complex(Math.ScaleB(h.Real, shift), Math.ScaleB(h.Imaginary, shift))), scaled.Amplitudes);
    }

    [Fact]
    public void RejectsBadArguments()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => Spectral.Prony([1.0, 0.5, 0.25], 0));
        Assert.Throws<ArgumentException>(() => Spectral.Prony([1.0, 0.5, 0.25], 2));
        Assert.Throws<ArgumentException>(() => Spectral.Prony(ReadOnlySpan<double>.Empty, 1));
        Assert.Throws<ArgumentException>(() => Spectral.Prony([1.0, double.NaN, 0.25, 0.125], 1));
        Assert.Throws<ArgumentException>(() => Spectral.Prony([0.0, 0.0, 0.0, 0.0], 1));
        Assert.Throws<ArgumentException>(() => Spectral.Prony(new Complex[5], 2));
        Assert.Throws<ArgumentException>(() => Spectral.Prony([Complex.One, new Complex(0, double.PositiveInfinity)], 1));
    }

    private static void AssertNear(Complex[] want, Complex[] got, double tol)
    {
        Assert.Equal(want.Length, got.Length);
        for (int k = 0; k < want.Length; k++)
            Assert.True(Complex.Abs(want[k] - got[k]) <= tol, $"{k}: {got[k]} against {want[k]}");
    }
}
