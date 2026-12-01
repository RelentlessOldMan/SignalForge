using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Correlation eigenvalues (ADR 0672).</summary>
public class CorrelationEigenvaluesTests
{
    private static Complex[] Record(int n, bool complex)
    {
        var rng = new Random(4);
        return [.. Enumerable.Range(0, n).Select(_ => new Complex(rng.NextDouble() - 0.5, complex ? rng.NextDouble() - 0.5 : 0))];
    }

    [Theory]
    [InlineData(false, false)]
    [InlineData(false, true)]
    [InlineData(true, false)]
    [InlineData(true, true)]
    public void DescendingAndSumToTheTrace(bool complex, bool forwardBackward)
    {
        Complex[] x = Record(30, complex);
        const int m = 7;
        double[] lam = complex ? Spectral.CorrelationEigenvalues(x, m, forwardBackward)
            : Spectral.CorrelationEigenvalues([.. x.Select(v => v.Real)], m, forwardBackward);
        Assert.Equal(m, lam.Length);
        for (int i = 1; i < m; i++)
            Assert.True(lam[i] <= lam[i - 1]);
        // trace R = the sum over snapshots of |x_n|²; forward-backward doubles it.
        double trace = 0;
        for (int k = 0; k + m <= x.Length; k++)
        {
            for (int i = 0; i < m; i++)
                trace += x[k + i].Real * x[k + i].Real + x[k + i].Imaginary * x[k + i].Imaginary;
        }
        trace *= forwardBackward ? 2 : 1;
        Assert.Equal(trace, lam.Sum(), trace * 1e-12);
        Assert.True(lam[^1] > 0);
    }

    [Fact]
    public void ScaleByTwoToTheK()
    {
        Complex[] x = Record(20, true);
        double[] lam = Spectral.CorrelationEigenvalues(x, 5);
        double[] big = Spectral.CorrelationEigenvalues([.. x.Select(v => new Complex(Math.ScaleB(v.Real, 300), Math.ScaleB(v.Imaginary, 300)))], 5);
        Assert.Equal(lam.Select(v => Math.ScaleB(v, 600)), big);
    }

    [Fact]
    public void OverflowThrows()
    {
        var ex = Assert.Throws<ArgumentException>(() => Spectral.CorrelationEigenvalues([0.0, Math.ScaleB(1.0, 600), 0.0], 2));
        Assert.Contains("overflow", ex.Message, StringComparison.Ordinal);
    }
}
