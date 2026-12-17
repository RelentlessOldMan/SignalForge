using Xunit;

namespace SignalForge.Tests;

/// <summary>FM stereo pilot level, a lock detector (conventions: Analog modulation; ADR 0939).</summary>
public sealed class FmStereoPilotLevelTests
{
    private const double Fs = 192e3, Fp = 19e3;

    [Fact]
    public void MatchesTheRecursion()
    {
        var rng = new Random(1);
        double[] x = [.. Enumerable.Range(0, 50).Select(_ => (2 * rng.NextDouble()) - 1)];
        double[] ph = [.. Enumerable.Range(0, 50).Select(_ => Math.PI * ((2 * rng.NextDouble()) - 1))];
        double[] got = Modulation.FmStereoPilotLevel(x, ph, 0.1);
        double y = 0;
        for (int n = 0; n < x.Length; n++)
        {
            y += 0.1 * ((2.0 * x[n] * Math.Sin(ph[n])) - y);
            Assert.True(Math.Abs(got[n] - y) <= 1e-16 + (1e-14 * Math.Abs(y)), $"{n}");
        }
    }

    private static double[] Composite(double pilotLevel)
    {
        const int n = 40000;
        double[] left = [.. Enumerable.Range(0, n).Select(i => 0.6 * Math.Sin(2 * Math.PI * 1000 * i / Fs))];
        double[] right = [.. Enumerable.Range(0, n).Select(i => 0.3 * Math.Sin(2 * Math.PI * 400 * i / Fs))];
        return Modulation.FmStereoComposite(left, right, Fp, Fs, pilotLevel);
    }

    // Composite pilot p = 0.1 under 0.9 of audio; the level settles at p cos(θ − φ).
    [Fact]
    public void LockedLoopReadsThePilotLevel()
    {
        double[] c = Composite(0.1);
        double[] level = Modulation.FmStereoPilotLevel(c, Modulation.FmStereoPilotPhase(c, Fp, Fs, 0.02, 4e-5), 1e-3);
        double mean = level.Skip(level.Length - 5000).Average();
        Assert.True(Math.Abs(mean - 0.1) < 2e-3, $"{mean}");
    }

    [Fact]
    public void NoPilotReadsAboutZero()
    {
        double[] c = Composite(0.0);
        double[] level = Modulation.FmStereoPilotLevel(c, Modulation.FmStereoPilotPhase(c, Fp, Fs, 0.02, 4e-5), 1e-3);
        double max = level.Skip(level.Length - 5000).Max(Math.Abs);
        Assert.True(max < 0.02, $"{max}");
    }

    // A phase a quarter turn off the pilot: the mean of z is a cos(π/2) = 0.
    [Fact]
    public void QuadratureReadsZero()
    {
        double[] th = [.. Enumerable.Range(0, 20000).Select(i => 2 * Math.PI * Fp / Fs * i)];
        double[] level = Modulation.FmStereoPilotLevel([.. th.Select(t => 0.5 * Math.Sin(t))], [.. th.Select(t => t + (Math.PI / 2))], 1e-3);
        Assert.True(Math.Abs(level[^1]) < 1e-3, $"{level[^1]}");
    }

    [Fact]
    public void Empty() => Assert.Empty(Modulation.FmStereoPilotLevel([], [], 0.5));

    [Fact]
    public void Rejects()
    {
        Assert.Equal("smoothing", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoPilotLevel([0.1], [0], 0.0)).ParamName);
        Assert.Equal("smoothing", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoPilotLevel([0.1], [0], 1.5)).ParamName);
        Assert.Equal("smoothing", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoPilotLevel([0.1], [0], double.NaN)).ParamName);
        Assert.Equal("signal", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoPilotLevel([0.1, double.NaN], [0, 1], 0.1)).ParamName);
        Assert.Equal("phase", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoPilotLevel([0.1, 0.2], [0, double.PositiveInfinity], 0.1)).ParamName);
        Assert.Equal("phase", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoPilotLevel([0.1, 0.2], [0], 0.1)).ParamName);
        Assert.Equal("signal", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoPilotLevel([1e308, 0], [Math.PI / 2, 0], 0.1)).ParamName);
    }

    // By hand: z = 1.6e308 then −1.6e308; y = s·z, then y + s·(z − y) lies between y and z though z − y is
    // past the doubles (ADR 0946).
    [Theory]
    [InlineData(1.0, 1.6e308, -1.6e308)]
    [InlineData(0.5, 0.8e308, -0.4e308)]
    [InlineData(0.25, 4e307, -1e307)]
    public void LevelBetweenOppositeExtremes(double s, double first, double second)
    {
        double[] got = Modulation.FmStereoPilotLevel([8e307, -8e307], [Math.PI / 2, Math.PI / 2], s);
        Assert.True(Math.Abs((got[0] / first) - 1) < 1e-15 && Math.Abs((got[1] / second) - 1) < 1e-15, $"{got[0]} {got[1]}");
    }

    // By hand at smoothing 1: y = z each sample, so the level goes to 2·(MAX/2) = MAX exactly, though the
    // halves round to just past it (ADR 0949).
    [Theory]
    [InlineData(1.0)]
    [InlineData(-1.0)]
    public void LevelRoundingPastTheTop(double sign) =>
        Assert.Equal([sign * -1.6873073478505592e307, sign * double.MaxValue],
            Modulation.FmStereoPilotLevel([sign * -8.436536739252796e306, sign * double.MaxValue / 2], [Math.PI / 2, Math.PI / 2], 1.0));

    // By hand at smoothing ½: z = 1.5·2^1023 twice gives y = 0.75·2^1023 and 1.125·2^1023, then
    // z = −1.125·2^1023 and z − y = −1.125·2^1024 overflows; the halves give y = 0 exactly.
    [Fact]
    public void LevelBackToZeroExactly()
    {
        double a = Math.ScaleB(1, 1022);
        Assert.Equal([1.5 * a, 2.25 * a, 0.0], Modulation.FmStereoPilotLevel([1.5 * a, 1.5 * a, -1.125 * a], [Math.PI / 2, Math.PI / 2, Math.PI / 2], 0.5));
    }
}
