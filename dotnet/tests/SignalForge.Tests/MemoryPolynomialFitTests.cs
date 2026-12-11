using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>The memory polynomial's least-squares fit (conventions: Channel, Amplifier models, Memory polynomial
/// fit; ADR 0797).</summary>
public class MemoryPolynomialFitTests
{
    private static Complex[] Noise(Random rng, int n) =>
        [.. Enumerable.Range(0, n).Select(_ => new Complex((2 * rng.NextDouble()) - 1, (2 * rng.NextDouble()) - 1))];

    private static Complex[][] Table(Random rng, int rows, int cols) => [.. Enumerable.Range(0, rows).Select(_ => Noise(rng, cols))];

    private static void Close(Complex[][] want, Complex[][] got, double rel, double abs = 0)
    {
        Assert.Equal(want.Length, got.Length);
        for (int k = 0; k < want.Length; k++)
        {
            Assert.Equal(want[k].Length, got[k].Length);
            for (int q = 0; q < want[k].Length; q++)
                Assert.True(Complex.Abs(got[k][q] - want[k][q]) <= abs + (rel * Complex.Abs(want[k][q])), $"[{k}][{q}]: {got[k][q]} against {want[k][q]}");
        }
    }

    private static double Norm(Complex[] v) => Math.Sqrt(v.Sum(c => (c.Real * c.Real) + (c.Imaginary * c.Imaginary)));

    private static Complex[] Minus(Complex[] a, Complex[] b) => [.. a.Zip(b, (u, v) => u - v)];

    private static Complex S(Complex v, int e) => new(Math.ScaleB(v.Real, e), Math.ScaleB(v.Imaginary, e));

    [Theory]
    [InlineData(0)]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(7)]
    public void RecoversTheTableThatMadeTheOutput(int seed)
    {
        var rng = new Random(seed);
        int k = rng.Next(1, 5), d = rng.Next(1, 5);
        Complex[] x = Noise(rng, 80);
        Complex[][] a = Table(rng, k, d);
        Close(a, Channel.MemoryPolynomialFit(x, Channel.MemoryPolynomial(x, a), k, d), 1e-9, 1e-9);
    }

    [Fact]
    public void OneCoefficientByHand()
    {
        // a = Σ conj(x)·y / Σ |x|² = (1 + 6)/5
        Close([[1.4]], Channel.MemoryPolynomialFit([1, 2], [1, 3], 1, 1), 1e-15);
        // conj(j)·2 + conj(1)·j = −2j + j = −j, over 2
        Close([[new Complex(0, -0.5)]], Channel.MemoryPolynomialFit([Complex.ImaginaryOne, 1], [2, Complex.ImaginaryOne], 1, 1), 1e-15, 1e-16);
    }

    [Fact]
    public void TwoDelaysAndTwoOrdersByHand()
    {
        // columns [2, 0, 0, 0, 0] and [0, 2, 0, 0, 0]: each coefficient 1/2
        Close([[0.5, 0.5]], Channel.MemoryPolynomialFit([2, 0, 0, 0, 0], [1, 1, 1, 1, 1], 1, 2), 1e-15);
        // columns x and x·|x| with x = [1, 2, 3], y = x + x·|x|
        Close([[1], [1]], Channel.MemoryPolynomialFit([1, 2, 3], [2, 6, 12], 2, 1), 1e-14, 1e-14);
    }

    [Fact]
    public void TheResidualIsOrthogonalToEveryColumn()
    {
        var rng = new Random(797);
        Complex[] x = Noise(rng, 50), y = Noise(rng, 50);
        Complex[] residual = Minus(y, Channel.MemoryPolynomial(x, Channel.MemoryPolynomialFit(x, y, 3, 3)));
        for (int q = 0; q < 3; q++)
        {
            for (int k = 0; k < 3; k++)
            {
                var c = new Complex[50];
                for (int n = q; n < 50; n++)
                    c[n] = x[n - q] * Math.Pow(Complex.Abs(x[n - q]), k);
                Complex dot = Complex.Zero;
                for (int n = 0; n < 50; n++)
                    dot += Complex.Conjugate(c[n]) * residual[n];
                Assert.True(Complex.Abs(dot) <= 1e-12 * Norm(c) * Norm(y), $"delay {q}, order {k}: {dot}");
            }
        }
    }

    [Fact]
    public void NoTableFitsBetter()
    {
        var rng = new Random(11);
        Complex[] x = Noise(rng, 60);
        Complex[][] a = Table(rng, 2, 3);
        Complex[] y = Minus(Channel.MemoryPolynomial(x, a), [.. Noise(rng, 60).Select(v => v * 0.1)]);
        Complex[][] fit = Channel.MemoryPolynomialFit(x, y, 2, 3);
        double best = Norm(Minus(y, Channel.MemoryPolynomial(x, fit)));
        Assert.True(best <= Norm(Minus(y, Channel.MemoryPolynomial(x, a))));
        for (int i = 0; i < 20; i++)
        {
            Complex[][] step = Table(rng, 2, 3);
            Complex[][] near = [.. fit.Select((row, k) => row.Select((v, q) => v + (1e-3 * step[k][q])).ToArray())];
            Assert.True(best <= Norm(Minus(y, Channel.MemoryPolynomial(x, near))));
        }
    }

    [Fact]
    public void ASquareSystemInterpolates()
    {
        var rng = new Random(5);
        Complex[] x = Noise(rng, 6), y = Noise(rng, 6);
        Complex[] got = Channel.MemoryPolynomial(x, Channel.MemoryPolynomialFit(x, y, 2, 3));
        for (int n = 0; n < 6; n++)
            Assert.True(Complex.Abs(got[n] - y[n]) <= 1e-10, $"sample {n}");
    }

    [Fact]
    public void RealSamplesAndOutputGiveARealTable()
    {
        var rng = new Random(3);
        Complex[] x = [.. Enumerable.Range(0, 40).Select(_ => new Complex((2 * rng.NextDouble()) - 1, 0))];
        Complex[] y = [.. x.Select(v => new Complex(Math.Tanh(v.Real), 0))];
        Complex[][] fit = Channel.MemoryPolynomialFit(x, y, 3, 2);
        double top = fit.SelectMany(r => r).Max(Complex.Abs);
        Assert.All(fit.SelectMany(r => r), v => Assert.True(Math.Abs(v.Imaginary) <= 1e-14 * top));
    }

    [Theory]
    [InlineData(-300)]
    [InlineData(300)]
    public void ScalingByAPowerOfTwoIsExact(int p)
    {
        var rng = new Random(2);
        Complex[] x = Noise(rng, 40);
        Complex[][] a = Table(rng, 3, 2);
        Complex[] y = Channel.MemoryPolynomial(x, a);
        Complex[][] want = [.. a.Select((row, k) => row.Select(v => S(v, -p * k)).ToArray())];
        Close(want, Channel.MemoryPolynomialFit([.. x.Select(v => S(v, p))], [.. y.Select(v => S(v, p))], 3, 2), 1e-12);
    }

    [Fact]
    public void AnOutputAtTheTopOfTheDoubles()
    {
        // a = 2^1023 by hand; the unscaled Qᴴy would be √5·2^1023, past the doubles
        double top = Math.ScaleB(1.0, 1023);
        Close([[top]], Channel.MemoryPolynomialFit([1, 1, 1, 1, 1], [top, top, top, top, top], 1, 1), 1e-15);
    }

    [Theory]
    [InlineData(350)]
    [InlineData(-370)]
    public void EnvelopesWhosePowersLeaveTheDoubles(int p)
    {
        // x = c [1, 2, 3], y = x (1 + t + t²) with t = |x|/c: the table is [1, 1/c, 1/c²] exactly,
        // though x |x|² = c³ t³ is past the doubles (c = 2^350) or below them (c = 2^-370)
        double c = Math.ScaleB(1.0, p);
        Complex[][] fit = Channel.MemoryPolynomialFit([c, 2 * c, 3 * c], [3 * c, 14 * c, 39 * c], 3, 1);
        Close([[1], [Math.ScaleB(1.0, -p)], [Math.ScaleB(1.0, -2 * p)]], fit, 1e-13);
    }

    [Fact]
    public void OrdersWhosePowersWouldOverflowUnscaled()
    {
        // moduli in [1.9, 1.99): |x|^1099 passes 2^1024, but |u| < 1/√2 keeps every power in
        // range, and so high an order is ill-conditioned: rejected, not overflowed
        var x = new Complex[1100];
        for (int i = 0; i < x.Length; i++)
            x[i] = Complex.FromPolarCoordinates(1.9 + (0.09 * (i % 7) / 7), 0.7 * i);
        var e = Assert.Throws<ArgumentException>(() => Channel.MemoryPolynomialFit(x, x, 1100, 1));
        Assert.StartsWith("the samples do not determine", e.Message);
    }

    [Theory]
    [InlineData(0.0, 1.0)]
    [InlineData(1.0, 1.0)]
    [InlineData(-1.0, 0.0)]
    public void ACoefficientPastTheDoubles(double re, double im)
    {
        // y = a 2^1620 x: the coefficient's nonzero parts are infinite, a zero part stays 0
        Complex[] shape = [1, new Complex(0, 0.5), new Complex(0.6, 0.8)];
        Complex a = new(re, im);
        Complex[][] fit = Channel.MemoryPolynomialFit([.. shape.Select(v => S(v, -600))],
            [.. shape.Select(v => S(a * v, 1020))], 1, 1);
        Assert.Equal(re == 0 ? 0 : re * double.PositiveInfinity, fit[0][0].Real);
        Assert.Equal(im == 0 ? 0 : double.PositiveInfinity, fit[0][0].Imaginary);
    }

    [Fact]
    public void AZeroOutputFitsZero()
    {
        Complex[][] fit = Channel.MemoryPolynomialFit(Noise(new Random(1), 10), new Complex[10], 2, 2);
        Assert.All(fit.SelectMany(r => r), v => Assert.Equal(Complex.Zero, v));
    }

    public static TheoryData<Complex[], Complex[], int, int, string, string> Bad => new()
    {
        { [1, 2], [1], 1, 1, "output", "output must have the same length" },
        { [1, 2, 3], [1, 2, 3], 2, 2, "samples", "there must be at least orders * delays" },
        { [], [], 1, 1, "samples", "there must be at least orders * delays" },
        { [1, double.NaN], [1, 2], 1, 1, "samples", "samples and output must be finite" },
        { [1, 2], [1, new Complex(0, double.PositiveInfinity)], 1, 1, "output", "samples and output must be finite" },
        // x |x| spans 1e400: its x = 1 entry is below 2^-1074 of the column's largest
        { [1e200, 1], [1, 2], 2, 1, "samples", "the samples do not determine" },
        { [new Complex(0, 1e200), 1], [1, 2], 2, 1, "samples", "the samples do not determine" },
        { [0, 0, 0], [1, 2, 3], 1, 1, "samples", "the samples do not determine" },
        { [1, -1, 1, 1], [1, 2, 3, 4], 2, 1, "samples", "the samples do not determine" },
        { [0, 0, 0, 0, 2], [1, 1, 1, 1, 1], 1, 2, "samples", "the samples do not determine" },
    };

    [Theory]
    [MemberData(nameof(Bad))]
    public void Rejected(Complex[] samples, Complex[] output, int orders, int delays, string name, string message)
    {
        var e = Assert.Throws<ArgumentException>(() => Channel.MemoryPolynomialFit(samples, output, orders, delays));
        Assert.Equal(name, e.ParamName);
        Assert.StartsWith(message, e.Message, StringComparison.Ordinal);
    }

    [Theory]
    [InlineData(0, 1, "orders")]
    [InlineData(1, 0, "delays")]
    [InlineData(-1, 1, "orders")]
    public void CountsBelowOne(int orders, int delays, string name) =>
        Assert.Equal(name, Assert.Throws<ArgumentOutOfRangeException>(() => Channel.MemoryPolynomialFit([1, 2], [1, 2], orders, delays)).ParamName);

    [Fact]
    public void AConstantEnvelopeDoesNotDetermineTheOrders()
    {
        Complex[] x = [.. Enumerable.Range(0, 30).Select(n => Complex.FromPolarCoordinates(1, 0.7 * n))];
        Assert.Throws<ArgumentException>(() => Channel.MemoryPolynomialFit(x, Noise(new Random(4), 30), 2, 1));
        Assert.Equal(3, Channel.MemoryPolynomialFit(x, x, 1, 3)[0].Length);
    }
}
