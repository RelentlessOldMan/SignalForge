using Xunit;

namespace SignalForge.Tests;

/// <summary>Spectral variation (conventions: Spectra, Spectral variation; ADR 0131).</summary>
public class SpectralVariationTests
{
    private static readonly double[] Ten = [.. Enumerable.Range(0, 10).Select(k => (double)k)];
    private static readonly double[] A = [0, 1, 3, 2, 5, 0.5, 0, 4, 1, 0.2];
    private static readonly double[] B = [1, 0.5, 2, 4, 1, 0, 2, 3, 0.1, 0.7];

    [Fact]
    public void SwappingTheFramesChangesNothing()
    {
        double want = Spectral.SpectralVariation(Ten, A, B);
        Assert.Equal(want, Spectral.SpectralVariation(Ten, B, A), 1e-13 * want);
    }

    [Fact]
    public void ScalingAFrameChangesNothing()
    {
        double want = Spectral.SpectralVariation(Ten, A, B, (1.25, 8.0));
        double got = Spectral.SpectralVariation(Ten, [.. A.Select(v => 3e5 * v)], [.. B.Select(v => 0.01 * v)], (1.25, 8.0));
        Assert.Equal(want, got, 1e-12 * want);
    }

    [Fact]
    public void RandomFramesStayInRange()
    {
        var rng = new Random(5);
        double[] Frame() => [.. Enumerable.Range(0, 10).Select(_ => -Math.Log(1 - rng.NextDouble()))];
        for (int i = 0; i < 50; i++)
        {
            double v = Spectral.SpectralVariation(Ten, Frame(), Frame());
            Assert.InRange(v, 0.0, 1.0);
        }
    }

    [Theory]
    [InlineData(1015, 1015)]
    [InlineData(-1000, -1000)]
    [InlineData(1015, -1000)]
    public void FramesPastTheSquaresVaryAsAtUnitScale(int s0, int s1)
    {
        // each frame divided by a power of 2 of its own, exactly, so the squares stay finite and
        // nonzero: the same value to the bit (ADR 0690)
        double want = Spectral.SpectralVariation(Ten, A, B);
        Assert.Equal(want, Spectral.SpectralVariation(Ten, [.. A.Select(v => Math.ScaleB(v, s0))], [.. B.Select(v => Math.ScaleB(v, s1))]));
    }

    [Theory]
    [InlineData(-1000)]
    [InlineData(-600)]
    [InlineData(600)]
    [InlineData(1000)]
    public void AxisScaleChangesNothing(int k)
    {
        // the widths divided by a power of 2 of the widest, exactly, so the product of the squared
        // norms stays finite and nonzero: the same value to the bit (ADR 0805)
        double want = Spectral.SpectralVariation(Ten, A, B);
        Assert.Equal(want, Spectral.SpectralVariation([.. Ten.Select(v => Math.ScaleB(v, k))], A, B));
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
            Assert.Equal(Spectral.SpectralVariation(Ten, A, B, band), Spectral.SpectralVariation(Scaled(Ten, j), Scaled(A, k), Scaled(B, k), scaled));
        }
    }
}
