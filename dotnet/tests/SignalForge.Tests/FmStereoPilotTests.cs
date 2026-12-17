using Xunit;

namespace SignalForge.Tests;

/// <summary>FM stereo pilot recovery and demultiplexing (conventions: Analog modulation; ADR 0937).</summary>
public sealed class FmStereoPilotTests
{
    private static double[] Nominal(int n, double fp, double fs)
    {
        double nu = fp % fs / fs;
        var theta = new double[n];
        for (int i = 0; i < n; i++)
        {
            double k = i * nu;
            theta[i] = 2 * Math.PI * (k - Math.Round(k));
        }
        return theta;
    }

    private static double Wrapped(double a) => Math.IEEERemainder(a, Math.Tau);

    // π and −π are the same phase: compare the wrapped difference.
    [Fact]
    public void NoGainsIsTheNominalPhase()
    {
        var rng = new Random(3);
        double[] x = [.. Enumerable.Range(0, 500).Select(_ => (2 * rng.NextDouble()) - 1)];
        double[] phase = Modulation.FmStereoPilotPhase(x, 19e3, 192e3, 0, 0);
        double[] want = Nominal(500, 19e3, 192e3);
        for (int n = 0; n < x.Length; n++)
            Assert.True(Math.Abs(Wrapped(phase[n] - want[n])) <= 1e-11, $"{n}");
    }

    [Fact]
    public void MatchesTheLoop()
    {
        var rng = new Random(4);
        double[] x = [.. Enumerable.Range(0, 40).Select(_ => (2 * rng.NextDouble()) - 1)];
        double[] phase = Modulation.FmStereoPilotPhase(x, 19e3, 170e3, 0.2, 0.03);
        double w0 = 2 * Math.PI * 19e3 / 170e3, phi = 0, v = 0;
        for (int n = 0; n < x.Length; n++)
        {
            Assert.True(Math.Abs(phase[n] - phi) <= 1e-14, $"{n}");
            double e = x[n] * Math.Cos(phi);
            v += 0.03 * e;
            phi += w0 + (0.2 * e) + v;
            phi -= Math.Tau * Math.Round(phi / Math.Tau);
        }
    }

    // fp/fs would lose the pilot's fraction at 2^30 rates up; fmod(fp, fs) is exact.
    [Fact]
    public void PilotIsReducedByTheRate()
    {
        var rng = new Random(2);
        double[] x = [.. Enumerable.Range(0, 200).Select(_ => (2 * rng.NextDouble()) - 1)];
        double[] a = Modulation.FmStereoPilotPhase(x, (192e3 * (1 << 30)) + 19e3, 192e3, 0.01, 1e-4);
        Assert.Equal(Modulation.FmStereoPilotPhase(x, 19e3, 192e3, 0.01, 1e-4), a);
    }

    // A pilot of amplitude a has detector slope a/2; the double-frequency term leaves a ripple and a bias of about 2e-3.
    [Theory]
    [InlineData(0.5, 0.0)]
    [InlineData(-2.0, 0.0)]
    [InlineData(2.5, 20.0)]
    public void LocksToThePilot(double offset, double drift)
    {
        const double fs = 192e3, fp = 19e3;
        const int n = 20000;
        double[] theta = [.. Enumerable.Range(0, n).Select(i => (2 * Math.PI * (fp + drift) / fs * i) + offset)];
        double[] phase = Modulation.FmStereoPilotPhase([.. theta.Select(t => 0.5 * Math.Sin(t))], fp, fs, 0.02, 4e-5);
        double[] err = [.. theta.Zip(phase, (t, p) => Wrapped(t - p)).Skip(n - 2000)];
        Assert.True(err.Max(Math.Abs) < 0.02, $"{err.Max(Math.Abs)}");
        Assert.True(Math.Abs(err.Average()) < 5e-3, $"{err.Average()}");
    }

    // Without ki the frequency word is kp·e alone, so e settles at dω/kp and the phase error at asin(2 dω/(kp a)) to first order (4e-3 off here).
    [Fact]
    public void WithoutKiAFrequencyOffsetLeavesAPhaseError()
    {
        const double fs = 192e3, fp = 19e3, a = 0.5, kp = 0.05;
        const int n = 20000;
        double dw = 2 * Math.PI * 30 / fs;
        double[] theta = [.. Enumerable.Range(0, n).Select(i => 2 * Math.PI * (fp + 30) / fs * i)];
        double[] phase = Modulation.FmStereoPilotPhase([.. theta.Select(t => a * Math.Sin(t))], fp, fs, kp, 0);
        double mean = theta.Zip(phase, (t, p) => Wrapped(t - p)).Skip(n - 4000).Average();
        Assert.True(Math.Abs(mean - Math.Asin(2 * dw / (kp * a))) < 1e-2, $"{mean}");
    }

    // A 19 kHz pilot found by the loop, then a 127-tap low-pass at 15 kHz, gives the channels back to within the
    // leak of audio into the loop.
    [Fact]
    public void RoundTripThroughTheLoop()
    {
        const double fs = 192e3, fp = 19e3, p = 0.1;
        const int n = 30000, late = 37, lag = late + 63;
        double[] left = [.. Enumerable.Range(0, n).Select(i => 0.6 * Math.Sin(2 * Math.PI * 1000 * i / fs))];
        double[] right = [.. Enumerable.Range(0, n).Select(i => 0.4 * Math.Sin(2 * Math.PI * 400 * i / fs))];
        double[] c = [.. new double[late].Concat(Modulation.FmStereoComposite(left, right, fp, fs, p)).Take(n)];
        double[] phase = Modulation.FmStereoPilotPhase(c, fp, fs, 0.02, 4e-5);
        LeftRight y = Modulation.FmStereoDemultiplex(c, phase, p, Dsp.FirLowpass(127, 15e3, fs));
        for (int i = n - 5000; i < n; i++)
        {
            Assert.True(Math.Abs(y.Left[i] - left[i - lag]) <= 0.01, $"{i}: {y.Left[i]} {left[i - lag]}");
            Assert.True(Math.Abs(y.Right[i] - right[i - lag]) <= 0.01, $"{i}: {y.Right[i]} {right[i - lag]}");
        }
    }

    [Fact]
    public void DemultiplexWithTheCompositePhaseIsDecode()
    {
        var rng = new Random(6);
        double[] c = [.. Enumerable.Range(0, 60).Select(_ => (2 * rng.NextDouble()) - 1)];
        double[] taps = [0.1, 0.2, 0.4, 0.2, 0.1];
        LeftRight a = Modulation.FmStereoDemultiplex(c, Nominal(60, 19e3, 180e3), 0.08, taps);
        LeftRight b = Modulation.FmStereoDecode(c, 19e3, 180e3, 0.08, taps);
        Assert.Equal(b.Left, a.Left);
        Assert.Equal(b.Right, a.Right);
    }

    [Fact]
    public void Empty()
    {
        Assert.Empty(Modulation.FmStereoPilotPhase([], 19e3, 152e3, 0.1, 0.01));
        LeftRight y = Modulation.FmStereoDemultiplex([], [], 0.1, [1.0]);
        Assert.Empty(y.Left);
        Assert.Empty(y.Right);
    }

    [Theory]
    [InlineData(double.NaN, 19e3, 152e3, 0.1, 0.01, "signal")]
    [InlineData(0.1, 19e3, 152e3, -0.1, 0.01, "kp")]
    [InlineData(0.1, 19e3, 152e3, double.PositiveInfinity, 0.01, "kp")]
    [InlineData(0.1, 19e3, 152e3, 0.1, double.NaN, "ki")]
    [InlineData(0.1, 19e3, 152e3, 0.1, -1e-5, "ki")]
    [InlineData(0.1, 19e3, 0.0, 0.1, 0.01, "sampleRate")]
    [InlineData(0.1, double.PositiveInfinity, 152e3, 0.1, 0.01, "pilotFrequency")]
    [InlineData(1e308, 19e3, 152e3, 2.0, 0.0, "signal")]
    [InlineData(1e308, 19e3, 152e3, 0.0, 2.0, "signal")]
    public void PhaseRejects(double sample, double fp, double fs, double kp, double ki, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoPilotPhase([sample], fp, fs, kp, ki)).ParamName);

    [Fact]
    public void DemultiplexRejects()
    {
        Assert.Equal("composite", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDemultiplex([0.1, double.NaN], [0, 0.5], 0.1, [1.0])).ParamName);
        Assert.Equal("phase", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDemultiplex([0.1, 0.2], [0, double.PositiveInfinity], 0.1, [1.0])).ParamName);
        Assert.Equal("phase", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDemultiplex([0.1, 0.2], [0], 0.1, [1.0])).ParamName);
        Assert.Equal("pilotLevel", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDemultiplex([0.1], [0], 1.0, [1.0])).ParamName);
        Assert.Equal("pilotLevel", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDemultiplex([0.1], [0], -0.1, [1.0])).ParamName);
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDemultiplex([0.1], [0], 0.1, []));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDemultiplex([0.1], [0], 0.1, [0.5, double.NaN]));
        // sin 2φ = ±1 puts one channel at 1.8e308 and leaves the other finite
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDemultiplex([6e307], [Math.PI / 4], 0, [1.0]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDemultiplex([6e307], [-Math.PI / 4], 0, [1.0]));
    }
}
