using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Soft demapping: the sign is the hard decision, QPSK's closed form, the bound against the
/// exact log-sum LLR, and scaling with the noise variance (conventions: Bits and symbols, Soft
/// demapping).</summary>
public class SoftDemapTests
{
    // scheme 1 to 4: BPSK, QPSK, 8-PSK, 16-QAM, k = scheme bits a symbol; 5: 4-PAM, 2 bits
    private static int Width(int scheme) => scheme == 5 ? 2 : scheme;

    private static Complex[] Map(int k, byte[] b) => k switch
    {
        1 => Modulation.BpskMap(b),
        5 => Modulation.Pam4Map(b),
        2 => Modulation.QpskMap(b),
        3 => Modulation.Psk8Map(b),
        _ => Modulation.Qam16Map(b),
    };

    private static byte[] Hard(int k, Complex[] y) => k switch
    {
        1 => Modulation.BpskDemapHard(y),
        5 => Modulation.Pam4DemapHard(y),
        2 => Modulation.QpskDemapHard(y),
        3 => Modulation.Psk8DemapHard(y),
        _ => Modulation.Qam16DemapHard(y),
    };

    private static double[] Soft(int k, Complex[] y, double n0) => k switch
    {
        1 => Modulation.BpskDemapLlr(y, n0),
        5 => Modulation.Pam4DemapLlr(y, n0),
        2 => Modulation.QpskDemapLlr(y, n0),
        3 => Modulation.Psk8DemapLlr(y, n0),
        _ => Modulation.Qam16DemapLlr(y, n0),
    };

    private static Complex[] Noisy(int scheme, double n0, int seed) =>
        Channel.Awgn(Map(scheme, Waveforms.Prbs(11, Width(scheme) * 2047)), 10 * Math.Log10(1 / n0), 1, seed, 1.0);

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void SignIsTheHardDecision(int scheme)
    {
        int k = Width(scheme);
        Complex[] y = Noisy(scheme, 0.2, 1);
        double[] llr = Soft(scheme, y, 0.2);
        byte[] hard = Hard(scheme, y);
        Assert.Equal(k * y.Length, llr.Length);
        for (int i = 0; i < llr.Length; i++)
            if (Math.Abs(llr[i]) > 1e-9)
                Assert.Equal(llr[i] < 0 ? 1 : 0, hard[i]);
    }

    private static double LogSumExp(IEnumerable<double> v)
    {
        double[] a = [.. v];
        double top = a.Max();
        return top + Math.Log(a.Sum(x => Math.Exp(x - top)));
    }

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void WithinTheBoundOfTheExactLlr(int scheme)
    {
        const double n0 = 0.3;
        int k = Width(scheme);
        int m = 1 << k;
        var labels = new byte[k * m];
        for (int p = 0; p < m; p++)
            for (int i = 0; i < k; i++)
                labels[p * k + i] = (byte)((p >> (k - 1 - i)) & 1);
        Complex[] points = Map(scheme, labels), y = Noisy(scheme, n0, 2);
        double[] llr = Soft(scheme, y, n0);
        double worst = 0;
        for (int n = 0; n < y.Length; n++)
            for (int i = 0; i < k; i++)
            {
                int bit = i;
                IEnumerable<double> Metric(int b) => Enumerable.Range(0, m)
                    .Where(p => ((p >> (k - 1 - bit)) & 1) == b)
                    .Select(p => -Math.Pow(Complex.Abs(y[n] - points[p]), 2) / n0);
                double exact = LogSumExp(Metric(0)) - LogSumExp(Metric(1));
                worst = Math.Max(worst, Math.Abs(llr[n * k + i] - exact));
            }
        Assert.True(worst <= Math.Log(m / 2.0) + 1e-9, $"{worst}");
        if (scheme <= 2)
            Assert.True(worst < 1e-9, $"{worst}"); // max-log is exact for BPSK and QPSK
        else
            Assert.True(worst > 1e-3, $"{worst}"); // and not for the others, 4-PAM among them
    }

    [Fact]
    public void BpskClosedFormAndRoundTrip()
    {
        var rng = new Random(5);
        Complex[] y = [.. Enumerable.Range(0, 100).Select(_ => new Complex(rng.NextDouble() * 4 - 2, rng.NextDouble() * 4 - 2))];
        double[] llr = Modulation.BpskDemapLlr(y, 0.7);
        for (int n = 0; n < y.Length; n++)
            Assert.True(Math.Abs(llr[n] - 4 * y[n].Real / 0.7) <= 1e-14 * Math.Abs(llr[n]));
        byte[] bits = Waveforms.Prbs(9, 511);
        Complex[] s = Modulation.BpskMap(bits);
        Complex rot = Complex.FromPolarCoordinates(1, 0.4);
        for (int n = 0; n < s.Length; n++)
        {
            Assert.Equal(1.0 - 2.0 * bits[n], s[n].Real);
            Assert.True(s[n].Imaginary == 0 && !double.IsNegative(s[n].Imaginary));
        }
        Assert.Equal(bits, Modulation.BpskDemapHard([.. s.Select(v => v * rot)]));
        Assert.Equal(new byte[] { 0, 0, 1 }, Modulation.BpskDemapHard([new(-0.0, 0), Complex.Zero, new(-double.Epsilon, 0)]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.BpskMap([0, 2]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.BpskDemapHard([new(1, double.NaN)]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.BpskDemapLlr([Complex.ImaginaryOne], 0.0));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.BpskDemapLlr([new(double.NaN, 0)], 1.0));
    }

    [Fact]
    public void Pam4LevelsDecisionsAndQam16Axis()
    {
        byte[] bits = Waveforms.Prbs(9, 1022);
        Complex[] s = Modulation.Pam4Map(bits);
        Assert.Equal(511, s.Length);
        double energy = 0;
        for (int n = 0; n < s.Length; n++)
        {
            double level = (1 - 2 * bits[2 * n]) * (3 - 2 * bits[2 * n + 1]) / Math.Sqrt(5);
            Assert.True(Math.Abs(s[n].Real - level) <= 2.3e-16 * Math.Abs(level), $"{n}");
            Assert.True(s[n].Imaginary == 0 && !double.IsNegative(s[n].Imaginary));
            energy += s[n].Real * s[n].Real;
        }
        Assert.Equal(1, energy / s.Length, 0.05);
        Assert.Equal(bits, Modulation.Pam4DemapHard([.. s.Select((v, n) => new Complex(v.Real, 0.4 * s[^(n + 1)].Real))]));
        Assert.Equal(new byte[] { 0, 1, 0, 1, 1, 1, 0, 0 },
            Modulation.Pam4DemapHard([new(-0.0, 0), Complex.Zero, new(-double.Epsilon, 0), new(2 / Math.Sqrt(5), 0)]));
        Assert.Empty(Modulation.Pam4DemapHard([]));
        // one axis of 16-QAM: at sqrt 2 times the amplitude and twice the noise, its I bits
        var rng = new Random(6);
        Complex[] x = [.. Enumerable.Range(0, 300).Select(_ => new Complex(rng.NextDouble() * 4 - 2, rng.NextDouble() * 4 - 2))];
        Assert.DoesNotContain(x, v => Math.Abs(Math.Abs(v.Real) - 2 / Math.Sqrt(10)) < 1e-9);
        Complex[] y = [.. x.Select(v => new Complex(Math.Sqrt(2) * v.Real, 5))];
        byte[] qamHard = Modulation.Qam16DemapHard(x), pamHard = Modulation.Pam4DemapHard(y);
        double[] qamLlr = Modulation.Qam16DemapLlr(x, 0.3), pamLlr = Modulation.Pam4DemapLlr(y, 0.6);
        for (int n = 0; n < x.Length; n++)
            for (int i = 0; i < 2; i++)
            {
                Assert.Equal(qamHard[4 * n + i], pamHard[2 * n + i]);
                Assert.Equal(qamLlr[4 * n + i], pamLlr[2 * n + i], 1e-12);
            }
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Pam4Map([0, 1, 1]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Pam4Map([2, 0]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Pam4Map([0, 2]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Pam4DemapHard([new(1, double.NaN)]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Pam4DemapHard([new(double.NaN, 0)]));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Pam4DemapLlr([Complex.ImaginaryOne], 0.0));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Pam4DemapLlr([new(double.NaN, 0)], 1.0));
    }

    [Fact]
    public void Pam4MonteCarloIsQam16Ber()
    {
        const double ebN0Db = 8;
        byte[] bits = Waveforms.Prbs(23, 2 * 150_000);
        Complex[] rx = Channel.Awgn(Modulation.Pam4Map(bits), ebN0Db + 10 * Math.Log10(2), 1, 13, 1.0);
        byte[] got = Modulation.Pam4DemapHard(rx);
        int wrong = 0;
        for (int i = 0; i < bits.Length; i++)
            wrong += got[i] != bits[i] ? 1 : 0;
        // about 2800 errors: 3 sigma is under 6 %
        Assert.Equal(1, wrong / (double)bits.Length / Metrics.Qam16BerTheory(ebN0Db), 0.08);
    }

    [Fact]
    public void QpskClosedFormAndScaling()
    {
        var rng = new Random(4);
        Complex[] y = [.. Enumerable.Range(0, 100).Select(_ => new Complex(rng.NextDouble() * 4 - 2, rng.NextDouble() * 4 - 2))];
        double[] llr = Modulation.QpskDemapLlr(y, 0.7);
        for (int n = 0; n < y.Length; n++)
        {
            Assert.Equal(2 * Math.Sqrt(2) * y[n].Real / 0.7, llr[2 * n], 1e-12);
            Assert.Equal(2 * Math.Sqrt(2) * y[n].Imaginary / 0.7, llr[2 * n + 1], 1e-12);
        }
        foreach (int k in new[] { 3, 4 })
        {
            double[] one = Soft(k, y, 1), two = Soft(k, y, 2);
            for (int i = 0; i < one.Length; i++)
                Assert.Equal(one[i] / 2, two[i], 1e-14);
        }
    }

    [Fact]
    public void BadArgumentsThrow()
    {
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Psk8DemapLlr([Complex.One], -1));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.QpskDemapLlr([Complex.One], double.NaN));
        Assert.ThrowsAny<ArgumentException>(() => Modulation.Qam16DemapLlr([new Complex(double.PositiveInfinity, 0)], 1));
    }
}
