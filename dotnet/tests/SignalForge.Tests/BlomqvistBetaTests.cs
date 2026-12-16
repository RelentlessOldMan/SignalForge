using Xunit;

namespace SignalForge.Tests;

/// <summary>Blomqvist's beta (ADR 0375).</summary>
public class BlomqvistBetaTests
{
    [Fact]
    public void EvenHand() =>
        Assert.Equal(0.0, Measurements.BlomqvistBeta([1.0, 2.0, 3.0, 4.0], [4.0, 1.0, 3.0, 2.0]));

    [Fact]
    public void Reversed() =>
        Assert.Equal(-1.0, Measurements.BlomqvistBeta([1.0, 2.0, 3.0], [3.0, 2.0, 1.0]));

    [Fact]
    public void RejectsEverySampleOnAMedian() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.BlomqvistBeta([1.0, 1.0, 1.0], [1.0, 2.0, 3.0]));
    [Fact]
    public void MiddleValuesPastTheDoubles()
    {
        // ADR 0882: (a + b)/2 of the two middle values overflowed, so every sample fell below an
        // infinite median and beta came back 0
        double[] x = [1.5e308, 1.6e308, 1.7e308, 1.75e308];
        Assert.Equal(1.0, Measurements.BlomqvistBeta(x, [1.0, 2.0, 3.0, 5.0]));
        Assert.Equal(-1.0, Measurements.BlomqvistBeta(x, [5.0, 3.0, 2.0, 1.0]));
    }
}
