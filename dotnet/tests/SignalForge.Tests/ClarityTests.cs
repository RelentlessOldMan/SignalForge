using Xunit;

namespace SignalForge.Tests;

/// <summary>Clarity and definition (conventions: Clarity and definition; ADR 0172).</summary>
public class ClarityTests
{
    [Fact]
    public void ClarityAndDefinitionAgree()
    {
        var rng = new Random(10);
        var ir = new double[4000];
        for (int n = 0; n < ir.Length; n++)
            ir[n] = (rng.NextDouble() - 0.5) * Math.Pow(0.999, n);
        double d = Measurements.Definition(ir, 8000);
        Assert.Equal(10 * Math.Log10(d / (1 - d)), Measurements.Clarity(ir, 8000, 0.05), 1e-10);
    }

    [Fact]
    public void BoundsPastTheDoubles()
    {
        // ADR 0836: time * fs past the doubles is clipped to the length
        Assert.Equal(double.PositiveInfinity, Measurements.Clarity([1.0, 1.0], 1e300, 1e300));
    }

    [Fact]
    public void ErrorsNameTheParameter()
    {
        // ADR 0838: the error named a parameter p that the public method does not have
        Assert.Equal("impulseResponse", Assert.ThrowsAny<ArgumentException>(() => Measurements.Clarity([0.0, 0.0], 10)).ParamName);
        Assert.Equal("impulseResponse", Assert.ThrowsAny<ArgumentException>(() => Measurements.Definition([0.0, 0.0], 10)).ParamName);
    }

    [Fact]
    public void DynamicRangePastTheSquares()
    {
        // ADR 0845: a square below the shared scale underflowed, and clarity gave +infinity or -infinity
        Assert.Equal(3400, Measurements.Clarity([1.0, 1e-170], 1, 1), 1e-9);
        Assert.Equal(-3400, Measurements.Clarity([1e-170, 1.0], 1, 1), 1e-9);
        Assert.Equal(12000, Measurements.Clarity([new System.Numerics.Complex(0, 1e300), new System.Numerics.Complex(1e-300, 0)], 1, 1), 1e-8);
        Assert.Equal(-12000, Measurements.Clarity([new System.Numerics.Complex(1e-300, 0), new System.Numerics.Complex(0, 1e300)], 1, 1), 1e-8);
        Assert.Equal(1.0, Measurements.Definition([1.0, 1e-170], 1, 1));
        Assert.Equal(0.0, Measurements.Definition([1e-300, 1e300], 1, 1));
        Assert.Equal(0.25, Measurements.Definition([1e300, 1e300, 1e300, 1e300], 1, 1));
        Assert.Equal(1.0, Measurements.Definition([1e-300, 0.0], 1, 1));
        Assert.Equal(0.0, Measurements.Definition([0.0, 1e-300], 1, 1));
    }
}
