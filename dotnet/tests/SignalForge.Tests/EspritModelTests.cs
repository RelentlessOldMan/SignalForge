using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>ESPRIT model of damped exponentials (ADR 0712).</summary>
public class EspritModelTests
{
    private static readonly Complex[] Poles = [Complex.FromPolarCoordinates(0.97, 0.6), Complex.FromPolarCoordinates(0.9, -1.7)];
    private static readonly Complex[] Amps = [new(1.0, 0.5), new(0, -0.8)];

    private static Complex[] Modes(int n) =>
        [.. Enumerable.Range(0, n).Select(i => Amps[0] * Complex.Pow(Poles[0], i) + Amps[1] * Complex.Pow(Poles[1], i))];

    [Fact]
    public void IsLessBiasedThanPronyWithNoise()
    {
        var rng = new Random(712);
        Complex[] x0 = Modes(64);
        double esprit = 0, prony = 0;
        for (int trial = 0; trial < 40; trial++)
        {
            Complex[] x = [.. x0.Select(v => v + 0.05 * new Complex(Gaussian(rng), Gaussian(rng)))];
            esprit += MaxError(Spectral.EspritModel(x, 2, 24).Poles);
            prony += MaxError(Spectral.Prony(x, 2).Poles);
        }
        esprit /= 40;
        prony /= 40;
        Assert.True(esprit < 0.01, $"esprit {esprit}");
        Assert.True(esprit < prony / 3, $"esprit {esprit}, prony {prony}");
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void AnglesAreEspritFrequencies(bool tls)
    {
        var rng = new Random(3);
        Complex[] x = [.. Modes(40).Select(v => v + 0.01 * Gaussian(rng))];
        PronyModel m = Spectral.EspritModel(x, 2, 12, tls);
        double[] f = Spectral.EspritFrequencies(x, 8.0, 2, 12, totalLeastSquares: tls);
        double[] got = [.. m.Poles.Select(z => 8.0 * (Math.Atan2(z.Imaginary, z.Real) / (2.0 * Math.PI))).Order()];
        Assert.Equal(f, got);
    }

    [Fact]
    public void AgreesWithPronyOnExactModes()
    {
        Complex[] x = Modes(30);
        PronyModel e = Spectral.EspritModel(x, 2, 10);
        PronyModel p = Spectral.Prony(x, 2);
        for (int k = 0; k < 2; k++)
        {
            Assert.True(Complex.Abs(e.Poles[k] - p.Poles[k]) < 1e-12);
            Assert.True(Complex.Abs(e.Amplitudes[k] - p.Amplitudes[k]) < 1e-11);
        }
    }

    [Fact]
    public void RealSamplesGiveConjugatePairsAndRealPoles()
    {
        double[] x = [.. Enumerable.Range(0, 30).Select(n => 2.0 * Math.Pow(0.95, n) * Math.Cos(0.4 * n + 0.3) + 0.5 * Math.Pow(0.8, n))];
        PronyModel m = Spectral.EspritModel(x, 3, 8);
        Complex[] poles = [Complex.FromPolarCoordinates(0.95, -0.4), 0.8, Complex.FromPolarCoordinates(0.95, 0.4)];
        Complex[] amps = [Complex.FromPolarCoordinates(1, -0.3), 0.5, Complex.FromPolarCoordinates(1, 0.3)];
        for (int k = 0; k < 3; k++)
        {
            Assert.True(Complex.Abs(m.Poles[k] - poles[k]) < 1e-12, $"{k}: {m.Poles[k]}");
            Assert.True(Complex.Abs(m.Amplitudes[k] - amps[k]) < 1e-11, $"{k}: {m.Amplitudes[k]}");
        }
        Assert.Equal(0.0, m.Poles[1].Imaginary);
    }

    [Fact]
    public void RejectsBadArguments()
    {
        double[] x = [1.0, 0.5, 0.25, 0.125];
        Assert.ThrowsAny<ArgumentException>(() => Spectral.EspritModel(x, 1, 1));
        Assert.ThrowsAny<ArgumentException>(() => Spectral.EspritModel(x, 1, 5));
        Assert.ThrowsAny<ArgumentException>(() => Spectral.EspritModel(x, 0, 2));
        Assert.ThrowsAny<ArgumentException>(() => Spectral.EspritModel(x, 2, 2));
        Assert.ThrowsAny<ArgumentException>(() => Spectral.EspritModel([1.0, double.NaN, 0.25, 0.125], 1, 2));
        Assert.ThrowsAny<ArgumentException>(() => Spectral.EspritModel(new double[4], 1, 2));
    }

    private static double MaxError(Complex[] got)
    {
        // match each true pole to the nearest estimate
        return Poles.Max(z => got.Min(g => Complex.Abs(g - z)));
    }

    private static double Gaussian(Random rng) =>
        Math.Sqrt(-2.0 * Math.Log(1.0 - rng.NextDouble())) * Math.Cos(2.0 * Math.PI * rng.NextDouble());
}
