using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Rapp's amplifier with AM/PM (conventions: Channel, Amplifier models, Modified Rapp;
/// ADR 0795).</summary>
public class ModifiedRappTests
{
    // a set of the kind published for 60 GHz amplifiers, its −345 degrees in radians
    private const double G = 4.65, Sat = 0.58, P = 0.81, B = 0.17, Q = 4;
    private static readonly double A = -345 * Math.PI / 180;

    private static double Phase(double r, double a, double b, double q) => a * Math.Pow(r, q) / (1 + Math.Pow(r / b, q));

    [Fact]
    public void TheAmplitudeIsRappsAndThePhaseTheFormula()
    {
        Complex[] x = [.. Enumerable.Range(0, 50).Select(i => Complex.FromPolarCoordinates(1e-3 * Math.Pow(3e4, i / 49.0), i))];
        Complex[] y = Channel.ModifiedRappAmplifier(x, G, Sat, P, A, B, Q);
        Complex[] rapp = Channel.RappAmplifier(x, G, Sat, P);
        for (int i = 0; i < x.Length; i++)
        {
            Assert.True(Math.Abs(y[i].Magnitude - rapp[i].Magnitude) <= 1e-15 * rapp[i].Magnitude, $"sample {i}");
            double want = Phase(x[i].Magnitude, A, B, Q);
            Assert.True(Math.Abs((y[i] / rapp[i]).Phase - want) <= 1e-15 + 1e-13 * Math.Abs(want), $"sample {i}");
        }
    }

    [Fact]
    public void ByHand()
    {
        // at r = b the phase is half its limit a·b^q; far below, a·r^q; far above, the limit
        Complex[] y = Channel.ModifiedRappAmplifier([0.17, 1e-4, 1e300], G, Sat, P, A, B, Q);
        double limit = A * Math.Pow(0.17, 4);
        Assert.True(Math.Abs(y[0].Phase - limit / 2) <= 1e-14 * Math.Abs(limit));
        Assert.True(Math.Abs(y[1].Phase - A * 1e-16) <= 1e-12 * Math.Abs(A * 1e-16)); // (r/b)^q = 1.2e-13
        Assert.True(Math.Abs(y[2].Phase - limit) <= 1e-14 * Math.Abs(limit));
        Assert.True(Math.Abs(y[2].Magnitude - Sat) <= 1e-15 * Sat);
        // −345 degrees times 0.17^4/2 = 0.000835210/2: −0.144074 degrees
        Assert.Equal(-0.14407373, y[0].Phase * 180 / Math.PI, 7);
    }

    [Fact]
    public void NoPhaseIsRappExactly()
    {
        Complex[] x = [0.1, new(0, 0.3), new(2, -1), 1e300];
        Assert.Equal(Channel.RappAmplifier(x, G, Sat, P), Channel.ModifiedRappAmplifier(x, G, Sat, P, 0, B, Q));
    }

    [Theory]
    [InlineData(1e250, 1e200, 2)]
    [InlineData(1e200, 1e300, 2)]
    [InlineData(1e250, 1e300, 40)]
    public void NoPhaseIsRappEvenWhereThePowersOverflow(double x, double b, double q) =>
        // b^q and r^q are past the doubles, even their quarter powers with q = 40, but a = 0 makes
        // no phase at all
        Assert.Equal(Channel.RappAmplifier([x], G, Sat, P), Channel.ModifiedRappAmplifier([x], G, Sat, P, 0, b, q));

    [Theory]
    [InlineData(530, 700, 2, -1060, 1)]
    [InlineData(700, 530, 2, -1060, 1)]
    [InlineData(265, 1000, 4, -1060, 1)]
    [InlineData(1000, 266, 4, -1064, 1)]
    [InlineData(530, 700, 2, -1060, -1)]
    [InlineData(700, 530, 2, -1060, -1)]
    [InlineData(265, 1000, 4, -1060, -1)]
    [InlineData(1000, 266, 4, -1064, -1)]
    public void AFinitePhaseThroughPowersPastTheDoubles(int r, int b, double q, int a, double sign)
    {
        // r^q (below b) or b^q (above it) overflows and a, subnormal, brings a r^q or a b^q to 1, so
        // the phase is 1/(1 + (r/b)^±q) = 1 exactly; with q = 4, (b/r)^q or (r/b)^q overflows too
        double x = Math.ScaleB(1.0, r);
        Complex got = Channel.ModifiedRappAmplifier([x], G, Sat, P, sign * Math.ScaleB(1.0, a), Math.ScaleB(1.0, b), q)[0];
        Complex want = Channel.RappAmplifier([x], G, Sat, P)[0] * Complex.FromPolarCoordinates(1, sign);
        Assert.True(Complex.Abs(got - want) <= 1e-15 * Complex.Abs(want), $"{got} against {want}");
    }

    [Theory]
    [InlineData(0.5)]
    [InlineData(1.0)]
    [InlineData(2.0)]
    [InlineData(4.0)]
    [InlineData(7.5)]
    public void TheBranchesMeetAtThePhaseSaturation(double q)
    {
        const double b = 0.3;
        double[] rs = [b * (1 - 1e-12), b, b * (1 + 1e-12)];
        Complex[] y = Channel.ModifiedRappAmplifier([.. rs.Select(r => new Complex(r, 0))], G, Sat, P, 1.5, b, q);
        for (int i = 0; i < 3; i++)
            Assert.True(Math.Abs(y[i].Phase - Phase(rs[i], 1.5, b, q)) <= 1e-14 * Phase(rs[i], 1.5, b, q));
        Assert.True(Math.Abs(y[2].Phase - y[0].Phase) < 1e-11);
    }

    [Fact]
    public void AmAmPmReadsTheCurvesBack()
    {
        double[] edges = [.. Enumerable.Range(0, 101).Select(i => -40.0 + 0.5 * i)];
        double[] th = [0.2, 1.9, -2.4];
        Complex[] x = [.. Enumerable.Range(0, 100).SelectMany(i =>
            th.Select(t => Complex.FromPolarCoordinates(Math.Pow(10, (edges[i] + edges[i + 1]) / 2 / 20), t)))];
        AmAmPm m = Measurements.AmAmPm(x, Channel.ModifiedRappAmplifier(x, G, Sat, P, A, B, Q), edges);
        for (int i = 0; i < m.LevelsDb.Length; i++)
        {
            double r = Math.Pow(10, m.LevelsDb[i] / 20);
            double amp = G * r / Math.Pow(1 + Math.Pow(G * r / Sat, 2 * P), 1 / (2 * P));
            Assert.Equal(20 * Math.Log10(amp / r), m.GainDb[i], 1e-10);
            Assert.Equal(Phase(r, A, B, Q) * 180 / Math.PI, m.PhaseDeg[i], 1e-10);
        }
    }

    [Fact]
    public void ZeroAndNaN()
    {
        Complex[] y = Channel.ModifiedRappAmplifier([0, 0.2, double.NaN], G, Sat, P, A, B, Q);
        Assert.Equal(Complex.Zero, y[0]);
        Assert.True(Math.Abs(y[1].Phase - Phase(0.2, A, B, Q)) <= 1e-14 * Math.Abs(Phase(0.2, A, B, Q)));
        Assert.True(double.IsNaN(y[2].Real) && double.IsNaN(y[2].Imaginary));
        Assert.Empty(Channel.ModifiedRappAmplifier([], G, Sat, P, A, B, Q));
    }

    [Fact]
    public void APhasePastTheDoublesIsNotFinite()
    {
        // b^q = 1e400 overflows, as the formula's limit does
        Complex y = Channel.ModifiedRappAmplifier([1e250], G, Sat, P, 1, 1e200, 2)[0];
        Assert.False(double.IsFinite(y.Real) && double.IsFinite(y.Imaginary));
    }

    [Theory]
    [InlineData(double.PositiveInfinity, 0.17, 4.0, "phaseScale")]
    [InlineData(double.NaN, 0.17, 4.0, "phaseScale")]
    [InlineData(1.0, 0.0, 4.0, "phaseSaturation")]
    [InlineData(1.0, -0.17, 4.0, "phaseSaturation")]
    [InlineData(1.0, double.PositiveInfinity, 4.0, "phaseSaturation")]
    [InlineData(1.0, -0.17, double.NaN, "phaseSaturation")] // checked in order, as in Python
    [InlineData(1.0, 0.17, 0.0, "phasePower")]
    [InlineData(1.0, 0.17, -4.0, "phasePower")]
    [InlineData(1.0, 0.17, double.NaN, "phasePower")]
    public void BadPhaseArguments(double a, double b, double q, string name)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Channel.ModifiedRappAmplifier([0.1], G, Sat, P, a, b, q));
        Assert.Equal(name, e.ParamName);
    }

    [Theory]
    [InlineData(0.0, 0.58, 0.81, "gain")]
    [InlineData(4.65, double.PositiveInfinity, 0.81, "saturation")]
    [InlineData(4.65, 0.58, 0.0, "smoothness")]
    public void BadRappArguments(double g, double sat, double p, string name)
    {
        var e = Assert.ThrowsAny<ArgumentException>(() => Channel.ModifiedRappAmplifier([0.1], g, sat, p, A, B, Q));
        Assert.Equal(name, e.ParamName);
    }
}
