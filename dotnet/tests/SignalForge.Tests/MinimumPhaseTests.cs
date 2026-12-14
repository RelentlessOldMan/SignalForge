using Xunit;

namespace SignalForge.Tests;

/// <summary>Minimum phase from the cepstrum (conventions: Minimum phase; ADR 0153).</summary>
public class MinimumPhaseTests
{
    // Zeros 0.5, −2, ±1.6j, 0.7 ± 0.3j: radii 0.5 to 2, none near the unit circle.
    private static readonly double[] X = [1.0, 0.1, 0.04, 2.526, -7.0312, 5.8112, -1.4848];

    [Fact]
    public void MagnitudeIsKept()
    {
        double[] y = Spectral.MinimumPhase(X, 1024);
        var padded = new double[1024];
        X.CopyTo(padded, 0);
        var a = Spectral.Fft(y);
        var b = Spectral.Fft(padded);
        for (int k = 0; k < 1024; k++)
            Assert.Equal(b[k].Magnitude, a[k].Magnitude, 1e-10);
    }

    [Fact]
    public void PartialEnergiesAreAtLeastTheInputs()
    {
        double[] y = Spectral.MinimumPhase(X, 1024);
        double ey = 0, ex = 0;
        for (int n = 0; n < X.Length; n++)
        {
            ey += y[n] * y[n];
            ex += X[n] * X[n];
            Assert.True(ey >= ex - 1e-10, $"n = {n}");
        }
        for (int n = X.Length; n < y.Length; n++)
            Assert.True(Math.Abs(y[n]) < 1e-10);
    }

    [Fact]
    public void RejectsARecordWhoseDefaultNfftPassesTwoToTheThirty()
    {
        // past 2^27 samples the default, a power of two at least 8N, would be 2^31, which wraps
        // negative in an int and was blamed on an nfft the caller never passed; the array is
        // never read, so its 1 GB is never touched
        double[] x = GC.AllocateUninitializedArray<double>((1 << 27) + 1);
        var e = Assert.ThrowsAny<ArgumentException>(() => Spectral.MinimumPhase(x));
        Assert.Equal("samples", e.ParamName);
    }

    [Theory]
    [InlineData(1022)]
    [InlineData(-1040)]
    public void ScaledSamplesScaleTheResult(int j)
    {
        // ADR 0822: near the largest double a bin passed it, and subnormal bins lost digits
        // dyadic, so exact at every scale used
        double[] x = [0.25, -1.25, 0.75, 2.125, -0.375, 0.0625, 1.75, -0.875, 0.625];
        double[] y = Spectral.MinimumPhase(x, 256);
        double[] got = Spectral.MinimumPhase([.. x.Select(v => Math.ScaleB(v, j))], 256);
        // a result below 2^-1022 rounds to a multiple of 2^-1074
        double tol = Math.Max(1e-12 * 2.125, Math.ScaleB(1, -1074 - j));
        for (int i = 0; i < y.Length; i++)
            Assert.Equal(y[i], Math.ScaleB(got[i], -j), tol);
    }
}
