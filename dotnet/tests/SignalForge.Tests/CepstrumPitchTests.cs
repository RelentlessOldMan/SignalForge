using Xunit;

namespace SignalForge.Tests;

/// <summary>Cepstrum pitch (conventions: Cepstrum pitch; ADR 0152).</summary>
public class CepstrumPitchTests
{
    private const double Fs = 8000;
    private const int Period = 40;

    // 401 samples: not a whole number of periods, so no bin of the spectrum is 0.
    private static double[] PulseTrain() =>
        [.. Enumerable.Range(0, 401).Select(n => (n % Period) switch { 0 => 1.0, 1 => 0.6, 2 => 0.2, _ => 0.0 })];

    [Fact]
    public void PulseTrainIsFoundAtItsPeriod()
    {
        var p = Measurements.CepstrumPitch(PulseTrain(), Fs, 80, 400);
        Assert.Equal(Period, (int)Math.Round(p.Quefrency));
        Assert.Equal(Fs / Period, p.Frequency, 2e-2 * Fs / Period);
        Assert.True(p.Strength > 0);
    }

    [Fact]
    public void ScalingLeavesItUnchanged()
    {
        var a = Measurements.CepstrumPitch(PulseTrain(), Fs, 80, 400);
        var b = Measurements.CepstrumPitch([.. PulseTrain().Select(v => -5 * v)], Fs, 80, 400);
        Assert.Equal(a.Quefrency, b.Quefrency, 1e-12);
        Assert.Equal(a.Strength, b.Strength, 1e-12);
    }

    [Fact]
    public void SamplesNearTheLargestDoubleGiveTheSamePitch()
    {
        // ADR 0822: the spectrum passed the doubles; times 2^1023 the scaled samples are the
        // originals, so the result is the same to the bit
        var a = Measurements.CepstrumPitch(PulseTrain(), Fs, 80, 400);
        var b = Measurements.CepstrumPitch([.. PulseTrain().Select(v => Math.ScaleB(v, 1023))], Fs, 80, 400);
        Assert.Equal(a, b);
    }

    [Theory]
    [InlineData(1.0, 1e-320, 1.0)]
    [InlineData(1e-300, 1.0, 1e300)]
    [InlineData(1e-300, 1e300, 1e300)]
    public void LagsPastTheDoublesOrBelow1AreRejected(double fs, double fmin, double fmax)
    {
        // ADR 0833: fs/fmax of 0 gave lag 0, whose neighbour was out of range
        double[] x = [.. Enumerable.Range(0, 64).Select(n => Math.Sin(n * 0.3))];
        Assert.ThrowsAny<ArgumentException>(() => Measurements.CepstrumPitch(x, fs, fmin, fmax));
    }
}
