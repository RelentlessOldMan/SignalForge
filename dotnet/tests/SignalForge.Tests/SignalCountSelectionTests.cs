using System.Numerics;

namespace SignalForge.Tests;

public class SignalCountSelectionTests
{
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void CountsTwoTonesInNoise(bool forwardBackward)
    {
        var rng = new Random(9);
        var x = new Complex[200];
        for (int k = 0; k < x.Length; k++)
        {
            x[k] = Complex.FromPolarCoordinates(1, 2 * Math.PI * 0.1 * k)
                + Complex.FromPolarCoordinates(0.5, (2 * Math.PI * 0.3 * k) + 1)
                + new Complex(0.1 * Gauss(rng), 0.1 * Gauss(rng));
        }

        double[] lam = Spectral.CorrelationEigenvalues(x, 10, forwardBackward);
        var sel = Spectral.SignalCountSelection(lam, x.Length - 10 + 1);
        Assert.Equal(2, sel.MdlCount);
        Assert.True(sel.AicCount >= 2);
        Assert.Equal(10, sel.Aic.Length);
    }

    [Fact]
    public void ScaleFree()
    {
        double[] lam = [9.0, 3.0, 1.2, 1.0, 0.9];
        var a = Spectral.SignalCountSelection(lam, 40);
        var b = Spectral.SignalCountSelection([.. lam.Select(v => Math.ScaleB(v, 700))], 40);
        for (int k = 0; k < lam.Length; k++)
        {
            Assert.Equal(a.Aic[k], b.Aic[k], 1e-9);
            Assert.Equal(a.Mdl[k], b.Mdl[k], 1e-9);
        }
    }

    private static double Gauss(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());
}
