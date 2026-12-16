using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Moving average (ADR 0241).</summary>
public class MovingAverageTests
{
    [Fact]
    public void RampSettlesToCentredValue()
    {
        double[] x = [.. Enumerable.Range(0, 20).Select(n => (double)n)];
        double[] y = Dsp.MovingAverage(x, 5);
        for (int n = 4; n < 20; n++)
            Assert.Equal(n - 2.0, y[n], 1e-14);
    }
    [Fact]
    public void AWindowWhoseSumOverflows()
    {
        // ADR 0878: the sum overflowed though the mean fits
        const double x = double.MaxValue;
        double[] expected = [x / 4, x / 2, x * 0.75, x, x];
        double[] input = [x, x, x, x, x];
        Assert.Equal(expected, Dsp.MovingAverage(input, 4));
        Complex[] z = [new(1.5e308, 1), new(1.5e308, -1.5e308)];
        Complex[] y = Dsp.MovingAverage(z, 2);
        Assert.Equal(new Complex(1.5e308, -0.75e308), y[1]);
    }
}
