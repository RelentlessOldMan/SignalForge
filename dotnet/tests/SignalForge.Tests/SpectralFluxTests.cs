using Xunit;

namespace SignalForge.Tests;

/// <summary>Spectral flux (conventions: Spectra, Spectral flux; ADR 0129).</summary>
public class SpectralFluxTests
{
    private static readonly double[] Ten = [.. Enumerable.Range(0, 10).Select(k => (double)k)];
    private static readonly double[] A = [0, 1, 3, 2, 5, 0.5, 0, 4, 1, 0.2];
    private static readonly double[] B = [1, 0.5, 2, 4, 1, 0, 2, 3, 0.1, 0.7];

    [Fact]
    public void UnrectifiedIsSymmetric()
    {
        double there = Spectral.SpectralFlux(Ten, A, B, rectify: false);
        double back = Spectral.SpectralFlux(Ten, B, A, rectify: false);
        Assert.Equal(there, back, 1e-13 * there);
    }

    [Fact]
    public void RisesAndFallsAddInSquares()
    {
        double up = Spectral.SpectralFlux(Ten, A, B);
        double down = Spectral.SpectralFlux(Ten, B, A);
        double both = Spectral.SpectralFlux(Ten, A, B, rectify: false);
        Assert.Equal(both * both, up * up + down * down, 1e-12 * both * both);
    }

    [Fact]
    public void ScalingAFrameChangesNothingNormalized()
    {
        double want = Spectral.SpectralFlux(Ten, A, B, (1.25, 8.0));
        double got = Spectral.SpectralFlux(Ten, [.. A.Select(v => 3e5 * v)], [.. B.Select(v => 0.01 * v)], (1.25, 8.0));
        Assert.Equal(want, got, 1e-12 * want);
    }

    [Fact]
    public void LengthsMustMatch() =>
        Assert.ThrowsAny<ArgumentException>(() => Spectral.SpectralFlux(Ten, A, B.AsSpan(0, 9)));

    public static TheoryData<int, int, bool, bool> Scales()
    {
        var data = new TheoryData<int, int, bool, bool>();
        foreach (var (k, j) in new[] { (-1000, 0), (-600, 0), (600, 0), (1000, 0), (0, -1000), (0, 1000), (600, -900), (-10, 1021) })
        {
            foreach (bool normalize in new[] { false, true })
            {
                data.Add(k, j, normalize, false);
                data.Add(k, j, normalize, true);
            }
        }
        return data;
    }

    [Theory]
    [MemberData(nameof(Scales))]
    public void PowersOfTwoScaleTheFluxExactly(int k, int j, bool normalize, bool rectify)
    {
        // widths, densities and rises over powers of 2 before any square, exactly: the axis times
        // 2^k and the frames times 2^j scale the unit-scale flux by 2^(j + k/2), or by 2^(-k/2)
        // normalized, to the bit (ADR 0807)
        double want = Spectral.SpectralFlux(Ten, A, B, normalize: normalize, rectify: rectify);
        double got = Spectral.SpectralFlux([.. Ten.Select(v => Math.ScaleB(v, k))],
            [.. A.Select(v => Math.ScaleB(v, j))], [.. B.Select(v => Math.ScaleB(v, j))],
            normalize: normalize, rectify: rectify);
        Assert.Equal(Math.ScaleB(want, normalize ? -k / 2 : j + k / 2), got);
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void SubnormalWidthsScaleTheFluxExactly(bool normalize)
    {
        // bins 2^-1060 Hz wide, with frames whose bin powers are still exact: a rise squared
        // times such a width loses bits, a scaled one does not (ADR 0807)
        double[] p0 = [1, 2, 1.5, 1], p1 = [2 + Math.ScaleB(1.0, -10), 1, 1.75, 3], f = [0, 1, 2, 3];
        double want = Spectral.SpectralFlux(f, p0, p1, normalize: normalize, rectify: false);
        double got = Spectral.SpectralFlux([.. f.Select(v => Math.ScaleB(v, -1060))], p0, p1,
            normalize: normalize, rectify: false);
        Assert.Equal(Math.ScaleB(want, normalize ? 530 : -530), got);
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
        // ADR 0816: the bin powers psd·Δ are subnormal or 0, but the densities are not; j is even,
        // so the flux scales by a power of 2
        foreach (bool banded in new[] { false, true })
        {
            (double, double)? band = banded ? (0.25, 8.75) : null, scaled = banded ? (Math.ScaleB(0.25, j), Math.ScaleB(8.75, j)) : null;
            foreach (bool normalize in new[] { true, false })
            {
                double a = Spectral.SpectralFlux(Ten, A, B, band, normalize: normalize);
                double b = Spectral.SpectralFlux(Scaled(Ten, j), Scaled(A, k), Scaled(B, k), scaled, normalize: normalize);
                Assert.Equal(Math.ScaleB(a, normalize ? -j / 2 : k + j / 2), b);
            }
        }
    }

    [Fact]
    public void ABadFrameIsNamedBeforeABadBand()
    {
        // both frames are checked before the band, as in Python
        double[] bad = [.. B];
        bad[3] = -1;
        Assert.Equal("psd", Assert.ThrowsAny<ArgumentException>(() => Spectral.SpectralFlux(Ten, A, bad, (5.0, 1.0))).ParamName);
    }
}
