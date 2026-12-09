using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Two-tone seventh-order intermodulation and IP7 (conventions: Two-tone
/// intermodulation; ADR 0791).</summary>
public sealed class TwoToneIp7Tests
{
    private const int N = 4096;

    private static double[] TwoTones(double a, int k1, int k2) =>
        [.. Enumerable.Range(0, N).Select(n => a * (Math.Cos(2 * Math.PI * k1 * n / N) + Math.Cos(2 * Math.PI * k2 * n / N)))];

    private static double[] Poly(double[] x, double a3, double a5, double a7) =>
        [.. x.Select(v => v + a3 * v * v * v + a5 * Math.Pow(v, 5) + a7 * Math.Pow(v, 7))];

    [Theory]
    [InlineData(0.01, 0.3)]
    [InlineData(-0.5, 0.3)]
    [InlineData(3.0, 0.3)]
    [InlineData(0.01, 0.6)]
    [InlineData(-0.5, 0.6)]
    [InlineData(3.0, 0.6)]
    public void TheInterceptMatchesTheExpansion(double a7, double a)
    {
        // y = x + a7 x^7 on equal tones: products (35/64) a7 A^7, tones A(1 + (1225/64) a7 A^6)
        TwoToneIp7 r = Measurements.TwoToneIp7(Poly(TwoTones(a, 400, 433), 0, 0, a7), N, 400, 433);
        double pt = Math.Pow(a * (1 + 1225.0 / 64 * a7 * Math.Pow(a, 6)), 2) / 2, p7 = Math.Pow(35.0 / 64 * a7 * Math.Pow(a, 7), 2) / 2;
        Assert.Equal((70 * Math.Log10(pt) - 10 * Math.Log10(p7)) / 6, r.Ip7Db, 1e-7);
        Assert.Equal(r.ImdDbc[0], r.ImdDbc[1], 1e-6);
        Assert.Equal([301.0, 532.0], r.ImdFrequencies);
        Assert.Equal(r.ImdDbc.Max(), r.WorstImdDbc);
    }

    [Fact]
    public void SmallDriveTendsToTheTextbookIntercept()
    {
        // A_IP7^6 = 64/(35|a7|); the tones' growth moves it by about 0.02 dB at this drive
        TwoToneIp7 r = Measurements.TwoToneIp7(Poly(TwoTones(0.3, 400, 433), 0, 0, 0.2), N, 400, 433);
        Assert.Equal(10 * Math.Log10(Math.Cbrt(64 / (35 * 0.2)) / 2), r.Ip7Db, 0.03);
    }

    [Fact]
    public void AQuinticHasNoSeventhOrderProducts()
    {
        TwoToneIp7 r = Measurements.TwoToneIp7(Poly(TwoTones(0.5, 400, 433), 0.1, 0.1, 0), N, 400, 433);
        Assert.True(r.WorstImdDbc < -200, $"{r.WorstImdDbc}"); // rounding only: a quintic makes no 4f1 - 3f2 line
    }

    [Fact]
    public void ComplexEnvelopeSeptic()
    {
        // y = x + a7 |x|^6 x on A(e^{jw1 n} + e^{jw2 n}): products a7 A^7, tones A(1 + 35 a7 A^6)
        double a = 0.4, a7 = 0.2;
        Complex[] y = [.. Enumerable.Range(0, N).Select(n =>
        {
            Complex x = a * (Complex.Exp(new Complex(0, 2 * Math.PI * -300 * n / N)) + Complex.Exp(new Complex(0, 2 * Math.PI * 200 * n / N)));
            return x + a7 * Math.Pow(x.Magnitude, 6) * x;
        })];
        TwoToneIp7 r = Measurements.TwoToneIp7(y, N, -300, 200);
        double pt = Math.Pow(a * (1 + 35 * a7 * Math.Pow(a, 6)), 2), p7 = Math.Pow(a7 * Math.Pow(a, 7), 2);
        Assert.Equal([-1800.0, 1700.0], r.ImdFrequencies);
        Assert.Equal((70 * Math.Log10(pt) - 10 * Math.Log10(p7)) / 6, r.Ip7Db, 1e-9);
    }

    [Fact]
    public void ALinearInputHasAnInfiniteIntercept() =>
        Assert.True(Measurements.TwoToneIp7(TwoTones(1.0, 400, 433), N, 400, 433).Ip7Db > 1e300);

    [Fact]
    public void Rejects()
    {
        // 4f1 - 3f2 = 0 falls on the DC group; f1 must be below f2
        Assert.ThrowsAny<ArgumentException>(() => Measurements.TwoToneIp7(TwoTones(1.0, 30, 40), N, 30, 40));
        Assert.ThrowsAny<ArgumentException>(() => Measurements.TwoToneIp7(TwoTones(1.0, 30, 50), N, 50, 30));
    }
}
