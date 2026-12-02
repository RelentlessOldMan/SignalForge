using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Short-time Fourier transform and its inverse (ADR 0684).</summary>
public class StftTests
{
    private static Complex[] Noise(int n, int seed)
    {
        var rng = new Random(seed);
        return [.. Enumerable.Range(0, n).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5))];
    }

    [Fact]
    public void RowsByHand()
    {
        // segments [1,2] and [3,4]: sums 3 and 7, differences -1 and -1
        var r = Spectral.Stft([1.0, 2.0, 3.0, 4.0], 1.0, 2, noverlap: 0, window: WindowType.Rectangular);
        Assert.Equal([new Complex(3, 0), new Complex(-1, 0)], r.Values[0]);
        Assert.Equal([new Complex(7, 0), new Complex(-1, 0)], r.Values[1]);
        Assert.Equal([0.0, -0.5], r.Frequencies);
        Assert.Equal([1.0, 3.0], r.Times);
        Assert.Equal((2, 0, 2, 2, 1.0), (r.Nperseg, r.Noverlap, r.Nfft, r.NumSegments, r.SampleRate));
    }

    [Fact]
    public void MatchesTheDefiningSum()
    {
        Complex[] x = Noise(37, 3);
        var r = Spectral.Stft(x, 8.0, 10, noverlap: 4, nfft: 13);
        double[] w = Spectral.Window(WindowType.Hann, 10);
        Assert.Equal(5, r.Values.Length);
        for (int s = 0; s < 5; s++)
        {
            Assert.Equal(13, r.Values[s].Length);
            for (int k = 0; k < 13; k++)
            {
                Complex sum = Complex.Zero;
                for (int j = 0; j < 10; j++)
                    sum += w[j] * x[(s * 6) + j] * Complex.Exp(new Complex(0, -2 * Math.PI * k * j / 13));
                Assert.True(Complex.Abs(r.Values[s][k] - sum) < 1e-12, $"row {s} bin {k}");
            }
            Assert.Equal(((s * 6) + 5) / 8.0, r.Times[s]);
        }
        Assert.Equal(Spectral.FftFrequencies(13, 8.0), r.Frequencies);
    }

    [Theory]
    [InlineData(WindowType.Hann, 16, null, null)]
    [InlineData(WindowType.Hann, 15, 10, 20)]
    [InlineData(WindowType.Rectangular, 8, 0, null)]
    [InlineData(WindowType.Hamming, 12, 9, 16)]
    public void InverseRecoversEveryWeightedSample(WindowType window, int n, int? noverlap, int? nfft)
    {
        Complex[] x = Noise(61, 4);
        var r = Spectral.Stft(x, 1.0, n, noverlap, window, nfft: nfft);
        Complex[] y = Spectral.Istft(r.Values, n, noverlap, window);
        int step = n - r.Noverlap;
        Assert.Equal(((r.NumSegments - 1) * step) + n, y.Length);
        double[] w = Spectral.Window(window, n);
        for (int t = 0; t < y.Length; t++)
        {
            bool covered = Enumerable.Range(0, r.NumSegments).Any(s => t - (s * step) is int i && i >= 0 && i < n && w[i] != 0);
            if (covered)
                Assert.True(Complex.Abs(y[t] - x[t]) < 1e-12, $"sample {t}");
            else
                Assert.Equal(Complex.Zero, y[t]);
        }
    }

    [Fact]
    public void SampleZeroUnderAPeriodicHannIsZero()
    {
        Complex[] y = Spectral.Istft(Spectral.Stft(Enumerable.Repeat(1.0, 8).ToArray(), 1.0, 4).Values, 4);
        Assert.Equal(Complex.Zero, y[0]);
        Assert.All(y.Skip(1), v => Assert.True(Complex.Abs(v - 1) < 1e-15));
    }

    [Fact]
    public void AWindowEdgeWhoseSquareUnderflowsKeepsTheLeastSquaresValue()
    {
        // Kaiser at beta 700 has w[0] near 6.5e-303, whose square is 0 in doubles. A constant row
        // inverts to [c, 0, ...], and sample 0 lies in segment 0 alone, so it is w0*c / w0^2 = c/w0.
        double[] w = Spectral.Window(WindowType.Kaiser, 16, beta: 700.0);
        Complex[][] rows = [[.. Enumerable.Repeat(new Complex(1e-300, 0), 16)], new Complex[16]];
        Complex[] y = Spectral.Istft(rows, 16, window: WindowType.Kaiser, beta: 700.0);
        Assert.Equal(1e-300 / w[0], y[0].Real, 1e-12 * (1e-300 / w[0]));
        Assert.Equal(0.0, y[0].Imaginary);
    }

    [Fact]
    public void ModifiedRowsGiveTheLeastSquaresSignal()
    {
        // two segments of 4 with step 2: samples 2 and 3 are in both, the rest in one. The
        // least-squares value of a shared sample is (w_a·y_a + w_b·y_b) / (w_a² + w_b²).
        Complex[][] rows = [Noise(4, 5), Noise(4, 6)];
        double[] w = Spectral.Window(WindowType.Hann, 4);
        Complex[] ya = Spectral.Ifft(rows[0]), yb = Spectral.Ifft(rows[1]);
        Complex[] y = Spectral.Istft(rows, 4);
        Assert.Equal(Complex.Zero, y[0]);
        Assert.True(Complex.Abs(y[1] - (ya[1] / w[1])) < 1e-12);
        for (int t = 2; t < 4; t++)
        {
            Complex expected = ((w[t] * ya[t]) + (w[t - 2] * yb[t - 2])) / ((w[t] * w[t]) + (w[t - 2] * w[t - 2]));
            Assert.True(Complex.Abs(y[t] - expected) < 1e-12, $"sample {t}");
        }
        for (int t = 4; t < 6; t++)
            Assert.True(Complex.Abs(y[t] - (yb[t - 2] / w[t - 2])) < 1e-12, $"sample {t}");
    }

    public static TheoryData<int> BadCalls() => [.. Enumerable.Range(0, 13)];

    [Theory]
    [MemberData(nameof(BadCalls))]
    public void BadArguments(int which)
    {
        Action call = which switch
        {
            0 => () => Spectral.Stft([1.0, 2.0], 1.0, 3),
            1 => () => Spectral.Stft([1.0, 2.0, 3.0], 1.0, 0),
            2 => () => Spectral.Stft([1.0, 2.0, 3.0], 1.0, 2, noverlap: 2),
            3 => () => Spectral.Stft([1.0, 2.0, 3.0], 1.0, 2, nfft: 1),
            4 => () => Spectral.Stft([1.0, 2.0, 3.0], 0.0, 2),
            5 => () => Spectral.Stft([1.0, 2.0, 3.0], 1.0, 3, window: WindowType.Kaiser),
            6 => () => Spectral.Istft([new Complex[3], new Complex[3]], 4),
            7 => () => Spectral.Istft([], 4),
            8 => () => Spectral.Istft([new Complex[4], new Complex[4]], 4, noverlap: 4),
            9 => () => Spectral.Istft([new Complex[4], new Complex[4]], 0),
            10 => () => Spectral.Istft([new Complex[4], new Complex[5]], 4),
            11 => () => Spectral.Istft([new Complex[4], null!], 4),
            _ => () => Spectral.Istft(null!, 4),
        };
        Assert.ThrowsAny<ArgumentException>(call);
    }
}
