using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>A linear frequency drift (conventions: Channel, Frequency drift; ADR 0930).</summary>
public sealed class FrequencyDriftTests
{
    private static Complex[] Ones(int n) => [.. Enumerable.Repeat(Complex.One, n)];

    // ADR 0945: ν·n + h·n² is reduced to its fraction exactly (here against exact integers for the
    // doubles ν = 0.123 and h = 0.3, over 2^1074); h·n² rounded first was off by 7e-5 rad at n = 1e6.
    [Fact]
    public void PhaseIsExactFarIntoTheSamples()
    {
        Complex[] y = Channel.FrequencyDrift(Ones(1 << 20), 0.123, 0.6, 1);
        foreach (long n in new long[] { 123457, 999999, (1 << 20) - 1 })
        {
            BigInteger one = BigInteger.One << 1074;
            BigInteger c = (Scaled(0.123) * n) + (Scaled(0.3) * n * n);
            BigInteger r = BigInteger.Remainder(c, one);
            double u = (double)(r >> 1000) / Math.ScaleB(1, 74);
            Complex want = Complex.FromPolarCoordinates(1, 2 * Math.PI * u);
            Assert.True((y[n] - want).Magnitude < 1e-12, $"{n}: {y[n]} {want}");
        }
    }

    // A positive double times 2^1074, an integer.
    private static BigInteger Scaled(double v)
    {
        long bits = BitConverter.DoubleToInt64Bits(v);
        int e = (int)((bits >> 52) & 0x7FF);
        long m = (bits & 0xFFFFFFFFFFFFFL) | (e == 0 ? 0 : 1L << 52);
        return new BigInteger(m) << (Math.Max(e, 1) - 1075 + 1074);
    }

    [Fact]
    public void NoDriftIsTheFrequencyOffset()
    {
        Complex[] x = [.. Enumerable.Range(0, 50).Select(n => Complex.FromPolarCoordinates(1 + (0.1 * n), 0.3 * n))];
        Complex[] got = Channel.FrequencyDrift(x, 1234.5, 0, 8000, 0.2);
        Complex[] want = Channel.FrequencyOffset(x, 1234.5, 8000, 0.2);
        for (int n = 0; n < x.Length; n++)
            Assert.True((got[n] - want[n]).Magnitude < 1e-12, $"{n}");
    }

    [Fact]
    public void InstantaneousFrequencyRamps()
    {
        double fs = 48000, f0 = 1000, rate = 2e5;
        Complex[] y = Channel.FrequencyDrift(Ones(400), f0, rate, fs);
        for (int n = 0; n < 399; n++)
        {
            double step = (y[n + 1] * Complex.Conjugate(y[n])).Phase / (2 * Math.PI) * fs;
            Assert.True(Math.Abs(step - (f0 + (rate * (n + 0.5) / fs))) < 1e-7, $"{n}");
        }
    }

    [Fact]
    public void LongRecordStaysExact()
    {
        Complex[] y = Channel.FrequencyDrift(Ones(100000), 0, 4, 4);
        for (long n = 99990; n < 100000; n++)
        {
            Complex want = Complex.FromPolarCoordinates(1, 2 * Math.PI * (n * n % 8) / 8);
            Assert.True((y[n] - want).Magnitude < 1e-15, $"{n}");
        }
    }

    // h = 2^30 + 1/8: unreduced, h·n² passes 2^53 and loses the eighth
    [Fact]
    public void LargeRateKeepsItsFraction()
    {
        Complex[] y = Channel.FrequencyDrift(Ones(100000), 0, Math.Pow(2, 35) + 4, 4);
        for (long n = 99990; n < 100000; n++)
        {
            Complex want = Complex.FromPolarCoordinates(1, 2 * Math.PI * (n * n % 8) / 8);
            Assert.True((y[n] - want).Magnitude < 1e-15, $"{n}");
        }
    }

    [Fact]
    public void HugeRateReduces()
    {
        Complex[] y = Channel.FrequencyDrift(Ones(6), 0, Math.Pow(2, 60), 1);
        Assert.All(y, z => Assert.Equal(Complex.One, z));
    }

    [Fact]
    public void MagnitudeKept()
    {
        Complex[] x = [new(3, -4), new(0, 0.5), -2];
        Complex[] y = Channel.FrequencyDrift(x, 7, -3, 10);
        for (int n = 0; n < x.Length; n++)
            Assert.Equal(x[n].Magnitude, y[n].Magnitude, 1e-14);
    }

    [Fact]
    public void Rejects()
    {
        Complex[] x = [1, Complex.ImaginaryOne];
        Assert.ThrowsAny<ArgumentException>(() => Channel.FrequencyDrift(x, double.NaN, 1, 8));
        Assert.ThrowsAny<ArgumentException>(() => Channel.FrequencyDrift(x, 1, double.PositiveInfinity, 8));
        Assert.ThrowsAny<ArgumentException>(() => Channel.FrequencyDrift(x, 1, 1e300, 1e-10));
        Assert.ThrowsAny<ArgumentException>(() => Channel.FrequencyDrift(x, 1, 1, 0));
        Assert.ThrowsAny<ArgumentException>(() => Channel.FrequencyDrift(x, 1, 1, double.PositiveInfinity));
        Assert.ThrowsAny<ArgumentException>(() => Channel.FrequencyDrift(x, 1, 1, 8, double.NaN));
    }
}
