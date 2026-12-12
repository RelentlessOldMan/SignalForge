using Xunit;

namespace SignalForge.Tests;

/// <summary>Spectral decrease (conventions: Spectra, Spectral decrease; ADR 0130).</summary>
public class SpectralDecreaseTests
{
    private static readonly double[] Ten = [.. Enumerable.Range(0, 10).Select(k => (double)k)];
    private static readonly double[] P = [3, 1, 3, 2, 5, 0.5, 0, 4, 1, 0.2];

    [Fact]
    public void ScalingThePsdChangesNothing()
    {
        double want = Spectral.SpectralDecrease(Ten, P);
        Assert.Equal(want, Spectral.SpectralDecrease(Ten, [.. P.Select(v => 1e-4 * v)]), 1e-12 * Math.Abs(want));
    }

    [Fact]
    public void StretchingTheAxisChangesNothing()
    {
        double want = Spectral.SpectralDecrease(Ten, P);
        Assert.Equal(want, Spectral.SpectralDecrease([.. Ten.Select(f => 1000 + 37.5 * f)], P), 1e-12 * Math.Abs(want));
    }

    [Fact]
    public void UncutBinsMatchTheLibraryForm()
    {
        double num = 0, den = 0;
        for (int k = 1; k < P.Length; k++)
        {
            num += (P[k] - P[0]) / k;
            den += P[k];
        }
        double want = num / den;
        Assert.Equal(want, Spectral.SpectralDecrease(Ten, P), 1e-12 * Math.Abs(want));
    }

    [Theory]
    [InlineData(-1000, 0)]
    [InlineData(-600, 0)]
    [InlineData(600, 0)]
    [InlineData(1000, 0)]
    [InlineData(0, -1000)]
    [InlineData(0, 1000)]
    [InlineData(600, -900)]
    public void PowersOfTwoChangeNothing(int k, int j)
    {
        // axis and PSD each over a power of 2 of their own, exactly, so no product leaves the
        // doubles: the unit-scale decrease to the bit (ADR 0808)
        double want = Spectral.SpectralDecrease(Ten, P);
        Assert.Equal(want, Spectral.SpectralDecrease([.. Ten.Select(v => Math.ScaleB(v, k))], [.. P.Select(v => Math.ScaleB(v, j))]));
    }

    private static double[] Scaled(double[] v, int e) => [.. v.Select(x => Math.ScaleB(x, e))];

    [Theory]
    [InlineData(-60, -1000)]
    [InlineData(-20, -1015)]
    [InlineData(-200, -900)]
    [InlineData(-1068, 0)]
    [InlineData(-10, 1021)]
    public void TinyBinsOnATinyPsdScaleExactly(int j, int k)
    {
        // ADR 0816: the bin powers psd·Δ are subnormal or 0, but the densities are not
        foreach (bool banded in new[] { false, true })
        {
            (double, double)? band = banded ? (0.25, 8.75) : null, scaled = banded ? (Math.ScaleB(0.25, j), Math.ScaleB(8.75, j)) : null;
            Assert.Equal(Spectral.SpectralDecrease(Ten, P, band), Spectral.SpectralDecrease(Scaled(Ten, j), Scaled(P, k), scaled));
        }
    }
}
