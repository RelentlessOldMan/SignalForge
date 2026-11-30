using Xunit;

namespace SignalForge.Tests;

/// <summary>The Johnson–Zimmer index (ADR 0645).</summary>
public class JohnsonZimmerIndexTests
{
    [Fact]
    public void Three() =>
        Assert.Equal(2.0, Measurements.JohnsonZimmerIndex([1.0, 2.0, 3.0]), 14);

    [Fact]
    public void EqualIsTheLeast() =>
        Assert.Equal(4.0 / 3.0, Measurements.JohnsonZimmerIndex([3.0, 3.0, 3.0]));

    [Fact]
    public void OneNonzeroIsTheMost() =>
        Assert.Equal(4.0, Measurements.JohnsonZimmerIndex([0.0, 0.0, 4.0]));

    [Fact]
    public void RoundingBelowTheLeastIsHeldToIt()
    {
        // within 4 ulps of 1 the sums round to 1.0999999999999999 unheld; the exact value,
        // worked with fractions, is 1.1 plus about 1e-31, so 1.1 as a double
        double a = 1 - Math.Pow(2, -52), b = 1 - Math.Pow(2, -51);
        Assert.Equal(1.1, Measurements.JohnsonZimmerIndex([a, a, 1, 1, 1, 1, 1, 1, b, a]));
    }

    [Fact]
    public void Huge() =>
        Assert.Equal(2.46, Measurements.JohnsonZimmerIndex([1e300, 3e300]), 14);

    [Fact]
    public void RayleighDistancesGiveTwoOnAverage()
    {
        // x = u^2 is exponential, x/sum(x) flat Dirichlet: E[sum x^2/(sum x)^2] = 2/(n + 1)
        var rng = new Random(1);
        var u = new double[10];
        double total = 0;
        const int Trials = 40_000;
        for (int t = 0; t < Trials; t++)
        {
            for (int i = 0; i < u.Length; i++)
                u[i] = Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble()));
            total += Measurements.JohnsonZimmerIndex(u);
        }
        Assert.Equal(2.0, total / Trials, 0.02);
    }

    [Fact]
    public void RejectsEmpty() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.JohnsonZimmerIndex([]));

    [Fact]
    public void RejectsAllZero() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.JohnsonZimmerIndex([0.0, 0.0]));

    [Fact]
    public void RejectsNegative() =>
        Assert.ThrowsAny<ArgumentException>(() => Measurements.JohnsonZimmerIndex([1.0, -0.5]));
}
