using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Zadoff–Chu sequences (conventions: Zadoff–Chu sequences; ADR 0905).</summary>
public class ZadoffChuTests
{
    private static void Near(Complex want, Complex got, double tol)
    {
        Assert.Equal(want.Real, got.Real, tol);
        Assert.Equal(want.Imaginary, got.Imaginary, tol);
    }

    [Fact]
    public void ByHand()
    {
        var w = new Complex(Math.Cos(Math.PI / 4), -Math.Sin(Math.PI / 4));
        Complex[][] want =
        [
            [1, -Complex.ImaginaryOne],
            [1, w, -1, w],
            [1, w, 1, Complex.Pow(w, 5)],
            [1, Complex.Exp(new Complex(0, -2 * Math.PI / 3)), 1],
        ];
        Complex[][] got = [Waveforms.ZadoffChu(1, 2), Waveforms.ZadoffChu(1, 4), Waveforms.ZadoffChu(3, 4, 1), Waveforms.ZadoffChu(1, 3)];
        for (int c = 0; c < want.Length; c++)
        {
            Assert.Equal(want[c].Length, got[c].Length);
            for (int i = 0; i < want[c].Length; i++)
                Near(want[c][i], got[c][i], 1e-15);
        }
    }

    [Theory]
    [InlineData(1, 2)]
    [InlineData(3, 8)]
    [InlineData(25, 63)]
    [InlineData(7, 12)]
    [InlineData(129, 839)]
    [InlineData(5, 16)]
    public void ConstantAmplitudeZeroAutocorrelation(int u, int n)
    {
        // Chu (1972): |x| = 1 and the cyclic autocorrelation is 0 at every nonzero lag
        Complex[] x = Waveforms.ZadoffChu(u, n);
        Assert.All(x, v => Assert.Equal(1, v.Magnitude, 1e-14));
        for (int lag = 1; lag < n; lag++)
        {
            Complex r = 0;
            for (int i = 0; i < n; i++)
                r += x[i] * Complex.Conjugate(x[(i + lag) % n]);
            Assert.True(r.Magnitude < 1e-11 * n, $"lag {lag}: {r}");
        }
    }

    [Theory]
    [InlineData(2, 9, 3)]
    [InlineData(4, 13, -5)]
    [InlineData(1, 7, 100)]
    public void QIsACyclicShiftForOddLength(int u, int n, int q)
    {
        // n(n + 1 + 2q) = (n + q)(n + q + 1) − q(q + 1), so x_q[n] = x[n + q]·exp(jπ·u·q(q + 1)/N)
        Complex[] x = Waveforms.ZadoffChu(u, n), y = Waveforms.ZadoffChu(u, n, q);
        Complex c = Complex.Exp(new Complex(0, Math.PI * u * q * (q + 1) / n));
        for (int i = 0; i < n; i++)
            Near(x[(((i + q) % n) + n) % n] * c, y[i], 1e-12);
    }

    [Fact]
    public void QByItsResidue()
    {
        // q enters as 2q mod 2N, so q and q + N give the same sequence, bit for bit
        Assert.Equal(Waveforms.ZadoffChu(5, 12, 5), Waveforms.ZadoffChu(5, 12, -7));
        Assert.Equal(Waveforms.ZadoffChu(2, 9, int.MaxValue % 9), Waveforms.ZadoffChu(2, 9, int.MaxValue));
        Assert.Equal(Waveforms.ZadoffChu(2, 9, ((int.MinValue % 9) + 9) % 9), Waveforms.ZadoffChu(2, 9, int.MinValue));
    }

    [Fact]
    public void LtePss()
    {
        // 3GPP TS 36.211 6.11.1.1, written as there: the length-63 sequence less element 31
        foreach (int u in new[] { 25, 29, 34 })
        {
            Complex[] x = Waveforms.ZadoffChu(u, 63);
            for (int n = 0; n < 62; n++)
            {
                int k = (n < 31 ? u * n * (n + 1) : u * (n + 1) * (n + 2)) % 126;
                Near(Complex.Exp(new Complex(0, -Math.PI * k / 63)), x[n < 31 ? n : n + 1], 1e-12);
            }
        }
    }

    [Theory]
    [InlineData(1, 1, "length")]
    [InlineData(1, 0, "length")]
    [InlineData(1, -3, "length")]
    [InlineData(1, (1 << 30) + 1, "length")]
    [InlineData(0, 5, "root")]
    [InlineData(-1, 5, "root")]
    [InlineData(5, 5, "root")]
    [InlineData(2, 4, "root")]
    [InlineData(3, 9, "root")]
    [InlineData(0, 1, "length")]
    public void BadArguments(int root, int length, string name)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Waveforms.ZadoffChu(root, length));
        Assert.Equal(name, e.ParamName);
    }
}
