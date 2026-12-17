using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>The normalized equalizer step at the ends of the doubles (conventions: Synchronization,
/// LMS equalizer; ADR 0942).</summary>
public sealed class EqualizerRangeTests
{
    private static readonly Complex[] A = Modulation.QpskMap(Waveforms.Prbs(15, 240));

    private static Complex[] Received()
    {
        Complex[] h = [1, new(0.35, -0.2), new(-0.1, 0.05)];
        var x = new Complex[A.Length];
        for (int n = 0; n < x.Length; n++)
        {
            for (int j = 0; j < h.Length && j <= n; j++)
                x[n] += h[j] * A[n - j];
            x[n] *= new Complex(0.6, -0.8);
        }
        return x;
    }

    private static Complex[] Scaled(Complex[] v, int k) =>
        [.. v.Select(z => new Complex(Math.ScaleB(z.Real, k), Math.ScaleB(z.Imaginary, k)))];

    // Samples and references times 2^k leave the taps as they were and scale the output by 2^k.
    [Theory]
    [InlineData(-530)]
    [InlineData(530)]
    public void LmsAndDfeScaleExactly(int k)
    {
        Complex[] x = Received();
        Equalization r = Sync.LmsEqualizer(x, A, 5, 0.1);
        Equalization q = Sync.LmsEqualizer(Scaled(x, k), Scaled(A, k), 5, 0.1);
        Assert.Equal(r.Taps, q.Taps);
        Assert.Equal(Scaled(r.Symbols, k), q.Symbols);
        DfeEqualization d = Sync.DfeEqualizer(x, A, 5, 2, 0.1);
        DfeEqualization f = Sync.DfeEqualizer(Scaled(x, k), Scaled(A, k), 5, 2, 0.1);
        Assert.Equal(d.Taps, f.Taps);
        Assert.Equal(d.FeedbackTaps, f.FeedbackTaps);
        Assert.Equal(Scaled(d.Errors, k), f.Errors);
    }

    // By hand: with one tap and μ = 1 an update makes w·x = d, so from w = 0 the tap is 1/g (from w = 1
    // at k = 540 the update's 1 − 1 cancels 2^-540, as the recurrence does).
    [Theory]
    [InlineData(-540)]
    [InlineData(540)]
    public void LmsOneTapAtMuOne(int k)
    {
        Complex g = Math.ScaleB(1, k) * new Complex(0.6, -0.8);
        Complex[] a = A[..6];
        Equalization r = Sync.LmsEqualizer([.. a.Select(z => z * g)], a, 1, 1.0, initialTaps: [0]);
        Assert.True((r.Taps[0] * g - 1).Magnitude < 1e-15, $"{r.Taps[0]}");
        for (int n = 1; n < 6; n++)
            Assert.True((r.Symbols[n] - a[n]).Magnitude < 1e-15, $"{n}: {r.Symbols[n]}");
    }

    // By hand: one tap on x = g·a goes w → w·(1 + μ·(R − |w·g|²)) for CMA on |a| = 1, and
    // w → w·(1 + μ·(R − (w·g)²/2)) for MMA on real g and QPSK; |w·g|² is under 2^-1000 here.
    [Fact]
    public void BlindOneTapTinyGain()
    {
        Complex[] x = [.. A[..40].Select(z => z * Math.ScaleB(1, -540))];
        Complex c = Sync.CmaEqualizer(x, 1, 0.1).Taps[0];
        Complex m = Sync.MmaEqualizer(x, 1, 0.1).Taps[0];
        Assert.True(Math.Abs((c.Real / Math.Pow(1.1, 40)) - 1) < 1e-12 && c.Imaginary == 0, $"{c}");
        Assert.True(Math.Abs((m.Real / Math.Pow(1.05, 40)) - 1) < 1e-12 && m.Imaginary == 0, $"{m}");
    }

    // By hand: x = 2^-1074, d = −1, from w = 0 at step 1: w = d/x = −2^1074, past the doubles, so its
    // real part is −∞ (the imaginary part is ∞ times 0).
    [Fact]
    public void StepPastTheDoublesKeepsItsSign() =>
        Assert.Equal(double.NegativeInfinity, Sync.LmsEqualizer([double.Epsilon], [-1], 1, 1.0, initialTaps: [0]).Taps[0].Real);

    // By hand: one tap each from 0 at step 1; x₀ = 0 gives no update and p₁ = d₀ = j; at n = 1,
    // u = −2^-540 and P = 1 + 2^-1080 = 1, so e = d₁ = −1 gives w = −conj(u) = 2^-540 and
    // b = −conj(j) = j; a scale taken over u alone would put |p₁|² past the doubles.
    [Fact]
    public void DfeScalesForwardAndFeedbackTogether()
    {
        DfeEqualization r = Sync.DfeEqualizer([0, -Math.ScaleB(1, -540)], [Complex.ImaginaryOne, -1], 1, 1, 1.0,
            initialTaps: [0], initialFeedback: [0]);
        Assert.Equal(Math.ScaleB(1, -540), r.Taps[0]);
        Assert.Equal(Complex.ImaginaryOne, r.FeedbackTaps[0]);
    }

    // By hand: one tap from 1 at step 2, x = 2^996, d = 1.7e308: e = d − 2^996 and the update is 2e/2^996, so
    // w = 2d/2^996 − 1, though (μ/P′)·e alone is past the doubles; the DFE's feedback tap meets no past
    // decision and stays 0 (ADR 0948).
    [Fact]
    public void ErrorPastHalfTheDoubles()
    {
        double x = Math.ScaleB(1, 996);
        double want = Math.ScaleB((double)(((2 * (BigInteger)1.7e308) - (BigInteger)x) >> 40), 40 - 996);
        Complex w = Sync.LmsEqualizer([x], [1.7e308], 1, 2.0).Taps[0];
        Assert.True(Math.Abs((w.Real / want) - 1) < 1e-15 && w.Imaginary == 0, $"{w}");
        DfeEqualization d = Sync.DfeEqualizer([x], [1.7e308], 1, 1, 2.0);
        Assert.True(Math.Abs((d.Taps[0].Real / want) - 1) < 1e-15 && d.Taps[0].Imaginary == 0, $"{d.Taps[0]}");
        Assert.Equal(Complex.Zero, d.FeedbackTaps[0]);

        // The imaginary part alone: d = 1.7e308·j gives e = −2^996 + 1.7e308·j and, exactly,
        // w = 1 + 2e/2^996 = −1 + (1.7e308/2^995)·j.
        Complex dj = new(0, 1.7e308);
        Complex wantJ = new(-1, Math.ScaleB(1.7e308, -995));
        Assert.Equal(wantJ, Sync.LmsEqualizer([x], [dj], 1, 2.0).Taps[0]);
        Assert.Equal(wantJ, Sync.DfeEqualizer([x], [dj], 1, 1, 2.0).Taps[0]);
    }

    // By hand: one tap from 1, x and d subnormal: e = d − x and w = 1 + μ·(d − x)/x; (μ/P′)·e alone is
    // subnormal and lost bits before the 2^−k scale put it back (ADR 0952). The values are worked in
    // exact fractions.
    [Theory]
    [InlineData(5e-320, 1.7e-319, 0.3, 1.72, 1.02)]
    [InlineData(1e-315, 3.3e-315, 0.7, 2.610000003804305, 2.3100000038043054)]
    public void ErrorUnderTheNormalDoubles(double x, double d, double mu, double want, double wantJ)
    {
        Complex w = Sync.LmsEqualizer([x], [d], 1, mu).Taps[0];
        Assert.True(Math.Abs((w.Real / want) - 1) < 1e-15 && w.Imaginary == 0, $"{w}");
        Complex f = Sync.DfeEqualizer([x], [d], 1, 1, mu).Taps[0];
        Assert.True(Math.Abs((f.Real / want) - 1) < 1e-15 && f.Imaginary == 0, $"{f}");
        Complex j = Sync.LmsEqualizer([x], [new Complex(x, d)], 1, mu).Taps[0];
        Assert.True(Math.Abs(j.Real - 1) < 1e-15 && Math.Abs((j.Imaginary / wantJ) - 1) < 1e-15, $"{j}");
    }
}
