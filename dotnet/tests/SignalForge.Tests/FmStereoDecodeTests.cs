using Xunit;

namespace SignalForge.Tests;

/// <summary>FM stereo decoding (conventions: Analog modulation; ADR 0936).</summary>
public sealed class FmStereoDecodeTests
{
    private static readonly double[] Avg = [.. Enumerable.Repeat(0.125, 8)];

    // The moving average over a whole pilot cycle at fs/8 takes out every sine and halves
    // sin² 2θ, so from sample 7 on the channels are exact.
    [Theory]
    [InlineData(0.7, -0.2, 0.1)]
    [InlineData(-1.0, 1.0, 0.0)]
    [InlineData(0.3, 0.3, 0.5)]
    public void ConstantChannelsComeBack(double left, double right, double p)
    {
        double[] c = Modulation.FmStereoComposite([.. Enumerable.Repeat(left, 30)], [.. Enumerable.Repeat(right, 30)], 19e3, 152e3, p);
        LeftRight y = Modulation.FmStereoDecode(c, 19e3, 152e3, p, Avg);
        for (int n = 7; n < 30; n++)
        {
            Assert.True(Math.Abs(y.Left[n] - left) <= 1e-15, $"{n}: {y.Left[n]}");
            Assert.True(Math.Abs(y.Right[n] - right) <= 1e-15, $"{n}: {y.Right[n]}");
        }
    }

    [Fact]
    public void MatchesTheFormula()
    {
        var rng = new Random(5);
        double[] c = [.. Enumerable.Range(0, 50).Select(_ => (2 * rng.NextDouble()) - 1)];
        double[] h = [.. Enumerable.Range(0, 6).Select(_ => rng.NextDouble() - 0.5)];
        const double fp = 19e3, fs = 200e3, p = 0.08;
        LeftRight y = Modulation.FmStereoDecode(c, fp, fs, p, h);
        for (int n = 0; n < c.Length; n++)
        {
            double m = 0, d = 0;
            for (int j = 0; j < h.Length && j <= n; j++)
            {
                double k = (n - j) * (fp / fs);
                m += h[j] * c[n - j];
                d += h[j] * c[n - j] * Math.Sin(4 * Math.PI * (k - Math.Round(k)));
            }
            Assert.True(Math.Abs(y.Left[n] - ((m + (2 * d)) / (1 - p))) <= 1e-13, $"{n}");
            Assert.True(Math.Abs(y.Right[n] - ((m - (2 * d)) / (1 - p))) <= 1e-13, $"{n}");
        }
    }

    [Fact]
    public void LinearInTheComposite()
    {
        var rng = new Random(8);
        double[] a = [.. Enumerable.Range(0, 30).Select(_ => (2 * rng.NextDouble()) - 1)];
        double[] b = [.. Enumerable.Range(0, 30).Select(_ => (2 * rng.NextDouble()) - 1)];
        double[] h = [0.2, 0.3, 0.5];
        LeftRight one = Modulation.FmStereoDecode(a, 19e3, 170e3, 0.1, h);
        LeftRight two = Modulation.FmStereoDecode(b, 19e3, 170e3, 0.1, h);
        LeftRight both = Modulation.FmStereoDecode([.. a.Zip(b, (x, z) => x + z)], 19e3, 170e3, 0.1, h);
        for (int n = 0; n < a.Length; n++)
        {
            Assert.True(Math.Abs(both.Left[n] - one.Left[n] - two.Left[n]) <= 1e-14, $"{n}");
            Assert.True(Math.Abs(both.Right[n] - one.Right[n] - two.Right[n]) <= 1e-14, $"{n}");
        }
    }

    // fp/fs would lose the pilot's fraction at 2^30 rates up; fmod(fp, fs) is exact
    [Fact]
    public void PilotIsReducedByTheRate()
    {
        var rng = new Random(2);
        double[] c = [.. Enumerable.Range(0, 40).Select(_ => (2 * rng.NextDouble()) - 1)];
        LeftRight a = Modulation.FmStereoDecode(c, (192e3 * (1 << 30)) + 19e3, 192e3, 0.1, [0.4, 0.6]);
        LeftRight b = Modulation.FmStereoDecode(c, 19e3, 192e3, 0.1, [0.4, 0.6]);
        Assert.Equal(b.Left, a.Left);
        Assert.Equal(b.Right, a.Right);
    }

    // at n = 1 sin 2θ = 1, so left = 1.8e308 and right is finite; at n = 3 it is −1, the other way round
    [Fact]
    public void RejectsOneChannelPastTheDoubles()
    {
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDecode([0, 6e307], 152e3 / 8, 152e3, 0, [1.0]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDecode([0, 0, 0, 6e307], 152e3 / 8, 152e3, 0, [1.0]));
    }

    [Fact]
    public void RejectsNonFiniteCompositeAsInput() =>
        Assert.Contains("must be finite", Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDecode([0.1, double.NaN], 19e3, 152e3, 0.1, [1.0])).Message);

    [Theory]
    [InlineData(double.NaN, 19e3, 152e3, 0.1, "composite")]
    [InlineData(0.1, 19e3, 152e3, 1.0, "pilotLevel")]
    [InlineData(0.1, 19e3, 152e3, -0.1, "pilotLevel")]
    [InlineData(0.1, 19e3, 0.0, 0.1, "sampleRate")]
    [InlineData(0.1, double.PositiveInfinity, 152e3, 0.1, "pilotFrequency")]
    [InlineData(1e308, 19e3, 152e3, 0.5, "composite")]
    public void Rejects(double sample, double fp, double fs, double p, string name) =>
        Assert.Equal(name, Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDecode([sample], fp, fs, p, [1.0])).ParamName);

    [Fact]
    public void RejectsTaps()
    {
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDecode([0.1], 19e3, 152e3, 0.1, []));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.FmStereoDecode([0.1], 19e3, 152e3, 0.1, [0.5, double.NaN]));
    }
}
