using System.Numerics;

namespace SignalForge.Tests;

public class RootMusicTests
{
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void ResolvesTonesCloserThanABin(bool forwardBackward)
    {
        var rng = new Random(7);
        var x = new Complex[32];
        for (int k = 0; k < x.Length; k++)
        {
            x[k] = Complex.FromPolarCoordinates(1, 2 * Math.PI * 0.2 * k)
                + Complex.FromPolarCoordinates(0.8, (2 * Math.PI * 0.23 * k) + 1)
                + new Complex(0.01 * (rng.NextDouble() - 0.5), 0.01 * (rng.NextDouble() - 0.5));
        }

        double[] f = Spectral.RootMusicFrequencies(x, 1.0, 2, 12, forwardBackward);
        Assert.True(Math.Abs(f[0] - 0.2) < 0.003);
        Assert.True(Math.Abs(f[1] - 0.23) < 0.003);
    }

    [Fact]
    public void InHalfOpenBandOrArgumentException()
    {
        var rng = new Random(5);
        for (int t = 0; t < 2000; t++)
        {
            int n = rng.Next(4, 24), m = rng.Next(2, n + 1), p = rng.Next(1, m);
            var x = new Complex[n];
            bool complex = rng.NextDouble() < 0.5;
            for (int k = 0; k < n; k++)
            {
                if (rng.NextDouble() >= 0.2)
                    x[k] = new Complex(rng.NextDouble() - 0.5, complex ? rng.NextDouble() - 0.5 : 0);
            }
            if (x.All(v => v == Complex.Zero))
                x[0] = Complex.One;
            double[] f;
            try
            {
                f = complex
                    ? Spectral.RootMusicFrequencies(x, 8.0, p, m, rng.NextDouble() < 0.5)
                    : Spectral.RootMusicFrequencies([.. x.Select(v => v.Real)], 8.0, p, m, rng.NextDouble() < 0.5);
            }
            catch (ArgumentException)
            {
                continue; // R of rank below p can leave the polynomial with fewer than p roots (ADR 0674)
            }
            Assert.Equal(p, f.Length);
            Assert.All(f, v => Assert.True(v > -4.0 && v <= 4.0));
            for (int k = 1; k < p; k++)
                Assert.True(f[k] >= f[k - 1]);
        }
    }
}
