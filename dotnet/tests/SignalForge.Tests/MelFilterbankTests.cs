using Xunit;

namespace SignalForge.Tests;

/// <summary>Mel filterbank (conventions: Mel filterbank; ADR 0155).</summary>
public class MelFilterbankTests
{
    [Theory]
    [InlineData(MelScale.Htk)]
    [InlineData(MelScale.Slaney)]
    public void AdjacentFiltersSumToOneBetweenTheirPeaks(MelScale scale)
    {
        const double Fs = 16000;
        const int Nfft = 512;
        double[][] w = Spectral.MelFilterbank(20, Nfft, Fs, scale: scale);
        double top = Units.HzToMel(Fs / 2, scale);
        double first = Units.MelToHz(top / 21, scale), last = Units.MelToHz(top * 20 / 21, scale);
        for (int k = 0; k <= Nfft / 2; k++)
        {
            double b = k * Fs / Nfft;
            if (b < first || b > last)
                continue;
            Assert.Equal(1.0, w.Sum(row => row[k]), 1e-12);
        }
    }

    [Fact]
    public void AreaNormalizedRowsHaveUnitArea()
    {
        const double Fs = 16000;
        const int Nfft = 1 << 16;
        double[][] w = Spectral.MelFilterbank(10, Nfft, Fs, 300, 6000, areaNormalized: true);
        foreach (double[] row in w)
            Assert.Equal(1.0, row.Sum() * Fs / Nfft, 1e-3);
    }

    [Fact]
    public void ATinyRateKeepsItsEdges()
    {
        // ADR 0831: log10(1 + f/700) was 0, so every edge was 0
        double[] w = Spectral.MelFilterbank(1, 4, 4e-300)[0];
        double[] want = [0, 1, 0];
        for (int k = 0; k < 3; k++)
            Assert.Equal(want[k], w[k], 1e-12);
    }

    [Fact]
    public void AHugeRateKeepsItsBins()
    {
        // ADR 0831: k fs passed the doubles for k >= 2; the middle edge is about 1e156, so each
        // bin is on the falling side, 1 - k/4
        double[] w = Spectral.MelFilterbank(1, 8, 1.5 * Math.ScaleB(1, 1023))[0];
        double[] want = [0, 0.75, 0.5, 0.25, 0];
        for (int k = 0; k < 5; k++)
            Assert.Equal(want[k], w[k], 1e-12);
    }
}
