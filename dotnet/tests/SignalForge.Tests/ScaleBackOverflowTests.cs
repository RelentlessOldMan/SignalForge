using Xunit;

namespace SignalForge.Tests;

/// <summary>Results scaled back past the doubles are ±inf, as the same results scaled down and
/// back up again are (ADR 0685).</summary>
public class ScaleBackOverflowTests
{
    private static double[] Walk()
    {
        double[] x = new double[1024];
        double sum = 0;
        for (int i = 0; i < x.Length; i++)
        {
            sum += Math.Sin(1.7 * i * i) >= 0 ? 1 : -1;
            x[i] = sum;
        }
        double top = x.Max(Math.Abs);
        return [.. x.Select(v => v / top * 1.5e308)];
    }

    private static double[] Scaled(double[] x, int e) => [.. x.Select(v => Math.ScaleB(v, e))];

    public static TheoryData<string> Names() => ["detrended_fluctuation", "aggregated_variance", "teager_energy", "analytic_signal"];

    [Theory]
    [MemberData(nameof(Names))]
    public void OverflowIsInfinite(string name)
    {
        (Func<double[], double[]> f, double[] x, int power) = name switch
        {
            "detrended_fluctuation" => ((Func<double[], double[]>)(x => Measurements.DetrendedFluctuation(x, [4, 16, 64, 256]).Fluctuations), Walk(), 1),
            "aggregated_variance" => (x => Measurements.AggregatedVariance(x, [1, 2]).Values, Scaled([1, 1, -1, -1, 1, 1, -1, -1], 1020), 2),
            "teager_energy" => (x => Measurements.TeagerEnergy(x), Scaled([1, 2, 3, 5], 540), 2),
            _ => (x => [.. Spectral.AnalyticSignal(x).Select(z => z.Imaginary)], [.. Enumerable.Range(0, 128).Select(i => (i / 8) % 2 == 0 ? 1.5e308 : -1.5e308)], 1),
        };
        double[] got = f(x);
        // the same samples times 2^-64, the result times 2^(64*power) back: exact while normal
        double[] expected = Scaled(f(Scaled(x, -64)), 64 * power);
        Assert.Contains(got, double.IsInfinity);
        Assert.Equal(expected, got);
    }
}
