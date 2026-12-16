using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>The blind multimodulus equalizer (conventions: Synchronization, Multimodulus
/// equalizer; ADR 0929).</summary>
public sealed class MmaEqualizerTests
{
    private static readonly Complex[] H = [1, new(0.35, -0.2), new(-0.1, 0.05)];

    private static Complex[] Symbols(int seed, int n, int bitsPerSymbol)
    {
        var rng = new Random(seed);
        var bits = new byte[bitsPerSymbol * n];
        for (int i = 0; i < bits.Length; i++)
            bits[i] = (byte)rng.Next(2);
        return bitsPerSymbol == 2 ? Modulation.QpskMap(bits) : Modulation.Qam16Map(bits);
    }

    private static Complex[] Channel(Complex[] a, double turn)
    {
        var x = new Complex[a.Length];
        for (int k = 0; k < a.Length; k++)
        {
            Complex s = Complex.Zero;
            for (int j = 0; j < H.Length; j++)
                if (k - j >= 0)
                    s += H[j] * a[k - j];
            x[k] = s * Complex.FromPolarCoordinates(1, turn);
        }
        return x;
    }

    // the multimodulus output is left with only a quarter-turn ambiguity
    private static double QuarterTurnMse(Complex[] y, Complex[] a, int from)
    {
        double best = double.PositiveInfinity;
        for (int q = 0; q < 4; q++)
        {
            Complex turn = Complex.Pow(Complex.ImaginaryOne, q);
            double e = 0;
            for (int k = from; k < a.Length; k++)
                e += Math.Pow((y[k] * turn - a[k]).Magnitude, 2);
            best = Math.Min(best, e / (a.Length - from));
        }
        return best;
    }

    [Theory]
    [InlineData(2, 0.5, 0.025)]
    [InlineData(4, 0.82, 0.04)]
    public void OpensTheEyeAndTakesOutTheTurn(int bitsPerSymbol, double modulus, double limit)
    {
        Complex[] a = Symbols(2, 3000, bitsPerSymbol);
        Complex[] x = Channel(a, 0.7);
        Equalization r = Sync.MmaEqualizer(x, 7, 0.03, modulus: modulus);
        Assert.True(QuarterTurnMse(r.Symbols, a, 2000) < limit);
        Assert.True(QuarterTurnMse(x, a, 2000) > 0.5);
    }

    [Fact]
    public void OneTapTurnsBackARotation()
    {
        Complex[] a = Symbols(3, 600, 2);
        Complex[] x = [.. a.Select(z => z * Complex.FromPolarCoordinates(1, 0.3))];
        Complex w = Sync.MmaEqualizer(x, 1, 0.2).Taps[0] * Complex.FromPolarCoordinates(1, 0.3);
        double best = double.PositiveInfinity;
        for (int q = 0; q < 4; q++)
            best = Math.Min(best, (w * Complex.Pow(Complex.ImaginaryOne, q) - 1).Magnitude);
        Assert.True(best < 1e-6, $"{w}");
    }

    [Fact]
    public void OneTapRealGain()
    {
        Complex[] a = Symbols(4, 20, 2);
        Equalization r = Sync.MmaEqualizer([.. a.Select(z => 1.7 * z)], 1, 0.5);
        double w = 1;
        for (int k = 0; k < a.Length; k++)
            w *= 1 + (0.25 * (1 - Math.Pow(w * 1.7, 2)));
        Assert.True((r.Taps[0] - w).Magnitude < 1e-13);
        Assert.True((r.Taps[0] - (1 / 1.7)).Magnitude < 1e-6);
    }

    [Fact]
    public void ErrorIsPerAxis()
    {
        Complex[] x = [new(0.9, 0.2), new(-0.3, -1.1)];
        Equalization r = Sync.MmaEqualizer(x, 1, 0);
        for (int k = 0; k < x.Length; k++)
        {
            var want = new Complex(x[k].Real * (0.5 - (x[k].Real * x[k].Real)), x[k].Imaginary * (0.5 - (x[k].Imaginary * x[k].Imaginary)));
            Assert.True((r.Errors[k] - want).Magnitude < 1e-16);
            Assert.Equal(x[k], r.Symbols[k]);
        }
    }

    [Fact]
    public void Rejects()
    {
        Complex[] x = [1, Complex.ImaginaryOne, -1];
        Assert.ThrowsAny<ArgumentException>(() => Sync.MmaEqualizer(x, 3, 0.5, modulus: 0));
        Assert.ThrowsAny<ArgumentException>(() => Sync.MmaEqualizer(x, 3, 0.5, modulus: double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Sync.MmaEqualizer(x, 3, 2.5));
        Assert.ThrowsAny<ArgumentException>(() => Sync.MmaEqualizer(x, 3, -0.1));
        Assert.ThrowsAny<ArgumentException>(() => Sync.MmaEqualizer(x, 3, 0.5, initialTaps: [1, 0]));
        Assert.ThrowsAny<ArgumentException>(() => Sync.MmaEqualizer([1, double.NaN], 3, 0.5));
    }
}
