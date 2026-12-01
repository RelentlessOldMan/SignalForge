using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Covariance-method AR PSD (ADR 0680).</summary>
public class CovarianceMethodTests
{
    private static double Gauss(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());

    /// <summary>Least squares by the normal equations and Gauss-Jordan, independent of the library's QR.</summary>
    private static (Complex[] A, double Sigma2) Fit(Complex[] x, int p, bool modified)
    {
        int n = x.Length;
        var rows = new List<(Complex[] Row, Complex Rhs)>();
        for (int k = p; k < n; k++)
            rows.Add(([.. Enumerable.Range(1, p).Select(j => x[k - j])], -x[k]));
        if (modified)
        {
            for (int k = p; k < n; k++)
                rows.Add(([.. Enumerable.Range(1, p).Select(j => Complex.Conjugate(x[k - p + j]))], -Complex.Conjugate(x[k - p])));
        }
        var g = new Complex[p, p + 1];
        foreach (var (row, rhs) in rows)
        {
            for (int i = 0; i < p; i++)
            {
                for (int j = 0; j < p; j++)
                    g[i, j] += Complex.Conjugate(row[i]) * row[j];
                g[i, p] += Complex.Conjugate(row[i]) * rhs;
            }
        }
        for (int c = 0; c < p; c++)
        {
            for (int i = 0; i < p; i++)
            {
                if (i == c)
                    continue;
                Complex f = g[i, c] / g[c, c];
                for (int j = c; j <= p; j++)
                    g[i, j] -= f * g[c, j];
            }
        }
        Complex[] a = [Complex.One, .. Enumerable.Range(0, p).Select(i => g[i, p] / g[i, i])];
        double energy = rows.Sum(r =>
        {
            Complex s = -r.Rhs;
            for (int j = 0; j < p; j++)
                s += r.Row[j] * a[j + 1];
            return s.Magnitude * s.Magnitude;
        });
        return (a, energy / rows.Count);
    }

    [Theory]
    [InlineData(false, false)]
    [InlineData(true, false)]
    [InlineData(false, true)]
    [InlineData(true, true)]
    public void MatchesTheNormalEquations(bool modified, bool cx)
    {
        var rng = new Random(1);
        for (int draw = 0; draw < 100; draw++)
        {
            int p = rng.Next(1, 6), n = rng.Next(2 * p + 1, 40), m = rng.Next(p + 1, 70);
            Complex[] x = [.. Enumerable.Range(0, n).Select(_ => new Complex(Gauss(rng), cx ? Gauss(rng) : 0))];
            var (a, s2) = Fit(x, p, modified);
            SpectralDensity d = cx
                ? Spectral.CovarianceMethodPsd(x, 3.0, p, modified, m)
                : Spectral.CovarianceMethodPsd([.. x.Select(v => v.Real)], 3.0, p, modified, m, oneSided: false);
            for (int i = 0; i < m; i++)
            {
                int k = (i + m - (m / 2)) % m; // the shifted order
                Complex big = Complex.Zero;
                for (int j = 0; j <= p; j++)
                    big += a[j] * Complex.Exp(new Complex(0, -2 * Math.PI * j * k / m));
                double want = s2 / (3.0 * big.Magnitude * big.Magnitude);
                Assert.True(Math.Abs(d.Psd[i] - want) <= 1e-8 * want, $"{draw} {i}: {d.Psd[i]} {want}");
            }
        }
    }

    [Fact]
    public void OrderOneModifiedHasBurgsCoefficient()
    {
        // the same a1 as Burg's k1, so the same shape; σ² is normalized differently
        var rng = new Random(2);
        for (int draw = 0; draw < 50; draw++)
        {
            double[] x = [.. Enumerable.Range(0, rng.Next(3, 30)).Select(_ => Gauss(rng))];
            double[] a = Spectral.CovarianceMethodPsd(x, 1.0, 1, modified: true).Psd;
            double[] b = Spectral.BurgPsd(x, 1.0, 1).Psd;
            for (int i = 0; i < a.Length; i++)
                Assert.True(Math.Abs(a[i] / a[0] - b[i] / b[0]) <= 1e-10 * (b[i] / b[0]), $"{draw} {i}");
        }
    }

    [Fact]
    public void ResolvesTwoCloseTones()
    {
        var rng = new Random(3);
        double[] x = [.. Enumerable.Range(0, 64).Select(k =>
            Math.Cos(2 * Math.PI * 0.20 * k) + Math.Cos(2 * Math.PI * 0.23 * k) + 0.01 * Gauss(rng))];
        SpectralDensity d = Spectral.CovarianceMethodPsd(x, 1.0, 12, modified: true, nfft: 2000);
        var peaks = Enumerable.Range(1, d.Psd.Length - 2)
            .Where(i => d.Frequencies[i] > 0.15 && d.Frequencies[i] < 0.28 && d.Psd[i] > d.Psd[i - 1] && d.Psd[i] > d.Psd[i + 1])
            .ToArray();
        Assert.Equal(2, peaks.Length);
        Assert.Equal(0.20, d.Frequencies[peaks[0]], 0.005);
        Assert.Equal(0.23, d.Frequencies[peaks[1]], 0.005);
    }

    [Theory]
    [InlineData(1, false)]
    [InlineData(-1, true)]
    [InlineData(500, false)]
    [InlineData(-540, true)]
    public void ScalesWithTheSquareOfTheSamples(int k, bool modified)
    {
        var rng = new Random(4);
        Complex[] x = [.. Enumerable.Range(0, 20).Select(_ => new Complex(Gauss(rng), Gauss(rng)))];
        double[] a = Spectral.CovarianceMethodPsd(x, 1.0, 4, modified).Psd;
        Complex[] y = [.. x.Select(v => new Complex(Math.ScaleB(v.Real, k), Math.ScaleB(v.Imaginary, k)))];
        Assert.Equal(a.Select(v => Math.ScaleB(v, 2 * k)), Spectral.CovarianceMethodPsd(y, 1.0, 4, modified).Psd);
    }

    [Fact]
    public void FuzzNeverGivesNaN()
    {
        var rng = new Random(6);
        for (int draw = 0; draw < 2000; draw++)
        {
            int n = rng.Next(2, 12);
            double[] x = [.. Enumerable.Range(0, n).Select(_ =>
                rng.NextDouble() < 0.3 ? 0 : Math.ScaleB(Gauss(rng), rng.Next(-500, 500)))];
            SpectralDensity d;
            try
            {
                d = Spectral.CovarianceMethodPsd(x, 1.0, rng.Next(1, n), rng.NextDouble() < 0.5);
            }
            catch (ArgumentException)
            {
                continue;
            }
            Assert.All(d.Psd, v => Assert.True(v >= 0, $"{v}"));
        }
    }

    [Fact]
    public void ExactlyOrderErrorsIsRejected()
    {
        var rng = new Random(7);
        for (int p = 1; p < 6; p++)
        {
            double[] x = [.. Enumerable.Range(0, 2 * p).Select(_ => Gauss(rng))];
            var ex = Assert.ThrowsAny<ArgumentException>(() => Spectral.CovarianceMethodPsd(x, 1.0, p));
            Assert.Contains("more prediction errors than order", ex.Message, StringComparison.Ordinal);
        }
    }

    [Fact]
    public void AnAllZeroColumnIsRankDeficient()
    {
        var ex = Assert.ThrowsAny<ArgumentException>(() => Spectral.CovarianceMethodPsd([1.0, 0, 0, 0, 0], 1.0, 2));
        Assert.Contains("rank below order", ex.Message, StringComparison.Ordinal);
        ex = Assert.ThrowsAny<ArgumentException>(() => Spectral.CovarianceMethodPsd([1.0, 0, 0, 0], 1.0, 2, modified: true));
        Assert.Contains("rank below order", ex.Message, StringComparison.Ordinal);
    }
}
