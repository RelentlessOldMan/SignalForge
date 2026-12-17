using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Middleton Class A noise (conventions: Channel, Impulsive noise; ADR 0934).</summary>
public sealed class ClassANoiseTests
{
    // every variance is P·(m/A + G)/(1 + G), within 1e-12 of P while the weights hold
    [Fact]
    public void LargeGaussianRatioIsGaussian()
    {
        Complex[] z = [0, 0.3, Complex.ImaginaryOne, new(1, -1), 2.5];
        double[] got = Channel.ClassAPdf(z, 2, 1e-3, 1e12);
        for (int i = 0; i < z.Length; i++)
        {
            double want = Math.Exp(-z[i].Magnitude * z[i].Magnitude / 2) / (2 * Math.PI);
            Assert.True(Math.Abs(got[i] / want - 1) < 1e-9, $"{i}: {got[i]} against {want}");
        }
    }

    // A = 1e-9: the m = 0 term, variance P·G/(1 + G), holds all but 1e-9 of the weight
    [Fact]
    public void SmallIndexIsTheBackground()
    {
        Complex[] z = [0, 0.01, new(0, 0.05)];
        double s0 = 0.01 / 1.01;
        double[] got = Channel.ClassAPdf(z, 1, 1e-9, 0.01);
        for (int i = 0; i < z.Length; i++)
        {
            double want = Math.Exp(-z[i].Magnitude * z[i].Magnitude / s0) / (Math.PI * s0);
            Assert.True(Math.Abs(got[i] / want - 1) < 2e-9, $"{i}: {got[i]} against {want}");
        }
    }

    // P(|n|² > t) = Σ w_m·e^(−t/s_m); 2·10⁵ draws leave a standard error under 0.002
    [Fact]
    public void NoisePowerAndTail()
    {
        const double power = 1.5, a = 0.1, g = 0.01;
        Complex[] n = Channel.ClassANoise(new Complex[200_000], power, a, g, 3);
        double[] p2 = [.. n.Select(v => v.Magnitude * v.Magnitude)];
        Assert.True(Math.Abs(p2.Average() / power - 1) < 0.05, $"{p2.Average()}");
        var w = new List<double>();
        var s = new List<double>();
        double wm = Math.Exp(-a);
        for (int m = 0; ; m++)
        {
            if (m > 0)
                wm *= a / m;
            w.Add(wm);
            s.Add(power * ((m / a) + g) / (1 + g));
            if (m > a && wm < 1e-20)
                break;
        }
        foreach (double t in new[] { 0.01, 0.1, 1.0, 5.0, 20.0 })
        {
            double want = w.Select((wi, i) => wi * Math.Exp(-t / s[i])).Sum();
            double got = p2.Count(v => v > t) / (double)p2.Length;
            Assert.True(Math.Abs(got - want) < 0.005, $"{t}: {got} against {want}");
        }
    }

    [Fact]
    public void NoiseIsAdded()
    {
        Complex[] x = [.. Enumerable.Range(0, 50).Select(k => Complex.FromPolarCoordinates(1, 0.2 * k))];
        Complex[] y = Channel.ClassANoise(x, 1, 0.3, 0.1, 8);
        Complex[] n = Channel.ClassANoise(new Complex[50], 1, 0.3, 0.1, 8);
        for (int k = 0; k < x.Length; k++)
            Assert.True((y[k] - x[k] - n[k]).Magnitude < 1e-12, $"{k}");
    }

    [Fact]
    public void SeededRunsRepeat() =>
        Assert.Equal(Channel.ClassANoise(new Complex[40], 1, 0.5, 0.1, 6), Channel.ClassANoise(new Complex[40], 1, 0.5, 0.1, 6));

    [Fact]
    public void Rejects()
    {
        Complex[] x = [1, Complex.ImaginaryOne];
        double inf = double.PositiveInfinity;
        foreach ((double p, double a, double g) in new[] { (0.0, 0.1, 0.01), (inf, 0.1, 0.01), (1, 0, 0.01), (1, 100.5, 0.01), (1, double.NaN, 0.01), (1, 0.1, 0), (1, 0.1, inf) })
        {
            Assert.ThrowsAny<ArgumentException>(() => Channel.ClassAPdf(x, p, a, g));
            Assert.ThrowsAny<ArgumentException>(() => Channel.ClassANoise(x, p, a, g, 1));
        }
        Assert.ThrowsAny<ArgumentException>(() => Channel.ClassAPdf([1, double.NaN], 1, 0.1, 0.01));
        Assert.ThrowsAny<ArgumentException>(() => Channel.ClassAPdf([1, new Complex(1, double.NaN)], 1, 0.1, 0.01));
        Assert.ThrowsAny<ArgumentException>(() => Channel.ClassANoise(x, 1, 0.1, 0.01, -1));
    }

    // P·G overflows but P·(G/(1 + G)) does not: z scaled by 2^506 and P by 2^1012 scale the
    // density by 2^-1012, every term a normal double (ADR 0941).
    [Fact]
    public void VarianceDividesBeforeScaling()
    {
        double big = Math.ScaleB(1, 1012);
        Complex[] z = [0, 0.3, Complex.ImaginaryOne, new(0.8, -0.6), 1.2];
        double[] want = Channel.ClassAPdf(z, 1, 1, 1e5);
        double[] got = Channel.ClassAPdf([.. z.Select(v => v * Math.ScaleB(1, 506))], big, 1, 1e5);
        for (int i = 0; i < z.Length; i++)
            Assert.True(Math.Abs((got[i] / Math.ScaleB(want[i], -1012)) - 1) < 1e-15, $"{i}: {got[i]}");
        Complex[] y = Channel.ClassANoise(new Complex[4000], big, 1, 1e5, 3);
        Assert.All(y, v => Assert.True(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)));
        double power = y.Average(v => (v / Math.ScaleB(1, 506)).Magnitude * (v / Math.ScaleB(1, 506)).Magnitude);
        Assert.InRange(power, 0.9, 1.1);
    }

    // G = 1e-320 makes s₀ subnormal and w₀/(π·s₀) infinite; at r² ≥ 1 its term is 0 and sₘ = m
    // otherwise, so the density is the sum of the Rayleigh terms.
    [Fact]
    public void SubnormalVarianceDensity()
    {
        Complex[] z = [1, Complex.ImaginaryOne, 3];
        double[] got = Channel.ClassAPdf(z, 1, 1, 1e-320);
        for (int i = 0; i < z.Length; i++)
        {
            double r2 = z[i].Magnitude * z[i].Magnitude, want = 0, f = 1;
            for (int m = 1; m < 30; m++)
            {
                f *= m;
                want += Math.Exp(-1) / f / (Math.PI * m) * Math.Exp(-r2 / m);
            }
            Assert.True(Math.Abs((got[i] / want) - 1) < 1e-13, $"{i}: {got[i]} against {want}");
        }
        // s₀ = 1e-310 at r²/s₀ = 20.25: the term is finite though its factor is not; the value is
        // e^-1/(π·1e-310)·e^-20.25 worked in 40-digit decimal arithmetic.
        const double peakWant = 1.879716643784451e+300;
        double peak = Channel.ClassAPdf([4.5e-155], 1, 1, 1e-310)[0];
        Assert.True(Math.Abs((peak / peakWant) - 1) < 1e-12, $"{peak}");
    }

    // P = 1, A = 1e-30, G = 1e-300: s₀ = 1e-300 and w₀/(π·s₀) is finite, but at r²/s₀ = 740 e^(−r²/s₀) is
    // subnormal and the product kept 3 digits; the term in logs keeps them (ADR 0950). The value is both
    // terms worked in 40-digit decimal arithmetic.
    [Fact]
    public void TermUnderTheNormalDoubles()
    {
        double got = Channel.ClassAPdf([Math.Sqrt(740e-300)], 1, 1e-30, 1e-300)[0];
        Assert.True(Math.Abs((got / 1.333317314471558e-22) - 1) < 1e-12, $"{got}");
    }

    // P = 1e308, A = 1, G = 1e10: |z|² = 1.96e308 is past the doubles though |z|²/sₘ is not; the density is
    // subnormal, not 0 (ADR 0951). The value is all 22 terms worked in 40-digit decimal arithmetic.
    [Theory]
    [InlineData(1.4e154, 0)]
    [InlineData(0, 1.4e154)]
    public void SquarePastTheDoubles(double re, double im)
    {
        double got = Channel.ClassAPdf([new Complex(re, im)], 1e308, 1, 1e10)[0];
        Assert.True(Math.Abs((got / 4.483662793140632e-310) - 1) < 1e-12, $"{got}");
    }

    // s₀ = P·(G/(1 + G)) is subnormal: sₘ, π·sₘ and |z|² rounded there cost up to 2.7e-4; taken at
    // P·2^−2h, z·2^−h, and a subnormal |z|² at 2^−2k, the density is right to the doubles (ADR 0953); at
    // P ≥ 1/2 (h = 0 or more) sₘ is the convention's double, and the term in logs keeps about 1e-13
    // (ln s₀ = −736). P = 0.25 takes the term in logs with h = −1, and P = 1e-300 at z = 1.2e-148 a last
    // term that at P·2^−2h is under the normal doubles though its exponential is not; P = 0.4 and 0.3 a
    // ratio so small that s₀ at P·2^−2h is still subnormal, taken at 2^600 (ADR 0954). A term in logs keeps
    // (|ln sₘ| + t)·2^−53, 1.6e-13 at t = 720. The values are the
    // sum with sₘ = P times the ratio (that double at P ≥ 1/2) and |z|² exact, worked in 40-digit
    // decimal arithmetic.
    [Theory]
    [InlineData(1e-300, 30, 1e-20, 0, 0, 2.978624231872068e306)]
    [InlineData(1e-300, 30, 1e-20, 1.3e-160, 0, 5.4961459429086165e305)]
    [InlineData(1e-300, 30, 1e-20, 0, 1.3e-160, 5.4961459429086165e305)]
    [InlineData(1e-307, 50, 1e-14, 1e-170, 0, 3.249473784954913e306)]
    [InlineData(1e-307, 50, 1e-14, 2e-161, 0, 3.249473764714523e306)]
    [InlineData(1, 1, 1e-320, 5.5e-160, 0, 8.531121845227036e305)]
    [InlineData(1, 1, 1e-320, 0, 5.8e-160, 2.8756197688492255e304)]
    [InlineData(3, 1, 9.995e-321, 1e-159, 0, 1.2818993503954135e304)]
    [InlineData(0.25, 1, 4e-310, 2.2e-155, 0, 9.259133651489518e306)]
    [InlineData(1e-300, 1, 1e-20, 1.2e-148, 0, 1.722114371725715e-20)]
    [InlineData(0.4, 1, 1e-320, 1.697e-159, 0, 6190563.120957214)]
    [InlineData(0.3, 1, 1e-320, 0, 1.47e-159, 5829634.364230144)]
    public void VarianceUnderTheNormalDoubles(double p, double a, double g, double re, double im, double want)
    {
        double got = Channel.ClassAPdf([new Complex(re, im)], p, a, g)[0];
        Assert.True(Math.Abs((got / want) - 1) < 3e-13, $"{got}");
    }

    // P = 1e-300 takes z at 2^−h, h = −498 (ADR 0953): z = 1e300 or 1.7e308 goes past the doubles there;
    // |z|²/sₘ is past them too, so the density is 0.
    [Fact]
    public void FarOutAtSmallPowerIsZero() =>
        Assert.Equal([0.0, 0.0, 0.0], Channel.ClassAPdf([1e300, new Complex(0, 1.7e308), -1.7e308], 1e-300, 1, 1e-20));

    [Fact]
    public void PastTheDoublesThrows()
    {
        foreach ((double p, double a, double g) in new[] { (1e308, 1e-3, 1e-3), (1e-300, 1.0, 1e-300) })
        {
            Assert.ThrowsAny<ArgumentException>(() => Channel.ClassAPdf([1], p, a, g));
            Assert.ThrowsAny<ArgumentException>(() => Channel.ClassANoise([1], p, a, g, 1));
        }
        Assert.ThrowsAny<ArgumentException>(() => Channel.ClassAPdf([1, 0], 1, 1, 1e-320));
    }
}
