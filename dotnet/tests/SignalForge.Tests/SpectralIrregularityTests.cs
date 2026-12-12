using Xunit;

namespace SignalForge.Tests;

/// <summary>Spectral irregularity (conventions: Spectra, Spectral irregularity; ADR 0132).</summary>
public class SpectralIrregularityTests
{
    private static readonly double[] Ten = [.. Enumerable.Range(0, 10).Select(k => (double)k)];
    private static readonly double[] P = [3, 1, 3, 2, 5, 0.5, 0, 4, 1, 0.2];

    [Fact]
    public void ScalingThePsdChangesNothing()
    {
        double want = Spectral.SpectralIrregularity(Ten, P);
        Assert.Equal(want, Spectral.SpectralIrregularity(Ten, [.. P.Select(v => 1e-4 * v)]), 1e-12 * want);
    }

    [Fact]
    public void StretchingTheAxisChangesNothing()
    {
        double want = Spectral.SpectralIrregularity(Ten, P);
        Assert.Equal(want, Spectral.SpectralIrregularity([.. Ten.Select(f => 1000 + 37.5 * f)], P), 1e-12 * want);
    }

    [Fact]
    public void ReversingThePsdChangesNothing()
    {
        double want = Spectral.SpectralIrregularity(Ten, P, (0.25, 8.0));
        double got = Spectral.SpectralIrregularity(Ten, [.. P.Reverse()], (1.0, 8.75));
        Assert.Equal(want, got, 1e-12 * want);
    }

    [Fact]
    public void UncutBinsMatchJensensForm()
    {
        double num = 0, den = 0;
        for (int k = 0; k < P.Length; k++)
        {
            den += P[k] * P[k];
            if (k + 1 < P.Length)
                num += (P[k + 1] - P[k]) * (P[k + 1] - P[k]);
        }
        Assert.Equal(num / den, Spectral.SpectralIrregularity(Ten, P), 1e-12 * num / den);
    }

    private static double[] Scaled(double[] v, int e) => [.. v.Select(x => Math.ScaleB(x, e))];

    [Theory]
    [InlineData(-60, -1000, false)]
    [InlineData(-20, -1015, false)]
    [InlineData(-200, -900, false)]
    [InlineData(-60, -1000, true)]
    [InlineData(-20, -1015, true)]
    [InlineData(-200, -900, true)]
    [InlineData(-10, 1021, false)]
    [InlineData(-10, 1021, true)]
    [InlineData(-1068, 0, false)]
    [InlineData(-1068, 0, true)]
    public void TinyBinsOnATinyPsdChangeNothing(int j, int k, bool banded)
    {
        // ADR 0814: the bin powers psd·Δ are subnormal or 0, but the densities are not
        double a = Spectral.SpectralIrregularity(Ten, P, banded ? (0.25, 8.75) : null);
        double b = Spectral.SpectralIrregularity(Scaled(Ten, j), Scaled(P, k),
            banded ? (Math.ScaleB(0.25, j), Math.ScaleB(8.75, j)) : null);
        Assert.Equal(a, b);
    }
}
