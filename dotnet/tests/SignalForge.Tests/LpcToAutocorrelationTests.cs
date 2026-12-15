using Xunit;

namespace SignalForge.Tests;

/// <summary>Autocorrelation of a prediction-error filter (ADR 0220).</summary>
public class LpcToAutocorrelationTests
{
    [Fact]
    public void LevinsonInvertsIt()
    {
        double[] a = Dsp.ReflectionToLpc([0.4, -0.3, 0.2, 0.1, -0.35]);
        double[] r = Dsp.LpcToAutocorrelation(a, 0.7, a.Length - 1);
        var fit = Dsp.Levinson(r, a.Length - 1);
        for (int j = 0; j < a.Length; j++)
            Assert.Equal(a[j], fit.Coefficients[j], 1e-12);
        Assert.Equal(0.7, fit.Error, 1e-12);
    }

    [Fact]
    public void PowerPastTheDoublesNamesError()
    {
        // ADR 0855: ReflectionToAutocorrelation named power, a parameter this method does not have
        Assert.Equal("error", Assert.ThrowsAny<ArgumentException>(() => Dsp.LpcToAutocorrelation([1.0, 0.9], 1e308, 1)).ParamName);
        Assert.Equal("coefficients", Assert.ThrowsAny<ArgumentException>(() => Dsp.LpcToAutocorrelation([1.0, 2.0], 1, 1)).ParamName);
        Assert.Equal("coefficients", Assert.ThrowsAny<ArgumentException>(() => Dsp.LpcToReflection([1.0, 2.0])).ParamName);
        Assert.Equal(2, Dsp.LpcToAutocorrelation([1.0, 0.9], 1.8e307, 1).Length);
    }
}
