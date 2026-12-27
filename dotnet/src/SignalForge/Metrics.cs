using System.Numerics;

namespace SignalForge;

/// <summary>Errors over a compared span.</summary>
/// <param name="Errors">Number of positions that differ.</param>
/// <param name="Compared">Number of positions compared.</param>
/// <param name="Rate">Errors / Compared; NaN when nothing was compared.</param>
public sealed record ErrorCount(int Errors, int Compared, double Rate);

/// <summary>Error vector magnitude, normalized to the mean power of the reference symbols.</summary>
/// <param name="Rms">√(Σ|measured − reference|² / Σ|reference|²).</param>
/// <param name="RmsPercent">100·Rms.</param>
/// <param name="RmsDb">20·log10(Rms); −∞ for a perfect match.</param>
/// <param name="Peak">Largest |measured − reference| over the RMS reference amplitude.</param>
/// <param name="PeakIndex">First index of the largest error.</param>
/// <param name="NumSymbols">Number of symbols compared.</param>
public sealed record Evm(double Rms, double RmsPercent, double RmsDb, double Peak, int PeakIndex, int NumSymbols);

/// <summary>Error-rate metrics, EVM and theoretical error rates.</summary>
public static class Metrics
{
    /// <summary>Count differing bits between two equal-length bit sequences of 0s and 1s.</summary>
    public static ErrorCount BitErrors(ReadOnlySpan<byte> reference, ReadOnlySpan<byte> received)
    {
        if (reference.Length != received.Length)
            throw new ArgumentException(
                $"length mismatch: {reference.Length} reference vs {received.Length} received", nameof(received));
        foreach (byte bit in reference)
            if (bit > 1)
                throw new ArgumentException("reference bits must be 0 or 1", nameof(reference));
        foreach (byte bit in received)
            if (bit > 1)
                throw new ArgumentException("received bits must be 0 or 1", nameof(received));
        int errors = 0;
        for (int i = 0; i < reference.Length; i++)
            if (reference[i] != received[i])
                errors++;
        int n = reference.Length;
        return new ErrorCount(errors, n, n > 0 ? (double)errors / n : double.NaN);
    }

    /// <summary>RMS and peak EVM of measured symbols against reference symbols; see docs/conventions.md.</summary>
    public static Evm Evm(ReadOnlySpan<Complex> measured, ReadOnlySpan<Complex> reference)
    {
        if (measured.Length != reference.Length || measured.IsEmpty)
            throw new ArgumentException("measured and reference must be non-empty and the same length", nameof(measured));
        double top = 0;
        for (int i = 0; i < measured.Length; i++)
        {
            Complex m = measured[i], r = reference[i];
            if (!double.IsFinite(m.Real) || !double.IsFinite(m.Imaginary) || !double.IsFinite(r.Real) || !double.IsFinite(r.Imaginary))
                throw new ArgumentException("symbols must be finite", nameof(measured));
            top = Math.Max(Math.Max(top, Math.Max(Math.Abs(m.Real), Math.Abs(m.Imaginary))),
                Math.Max(Math.Abs(r.Real), Math.Abs(r.Imaginary)));
        }
        // the error and the reference each at their own power of 2, exactly, so that neither set of
        // squares leaves the doubles unless the EVM does (ADR 0634, ADR 0994); m - r could overflow
        // past 2^1023, halved it cannot, and the halving is exact
        bool half = top >= Math.ScaleB(1.0, 1023);
        var e = new Complex[measured.Length];
        double errTop = 0, refTop = 0;
        for (int i = 0; i < e.Length; i++)
        {
            Complex m = measured[i], r = reference[i];
            e[i] = half ? new Complex((m.Real * 0.5) - (r.Real * 0.5), (m.Imaginary * 0.5) - (r.Imaginary * 0.5)) : m - r;
            errTop = Math.Max(errTop, Math.Max(Math.Abs(e[i].Real), Math.Abs(e[i].Imaginary)));
            refTop = Math.Max(refTop, Math.Max(Math.Abs(r.Real), Math.Abs(r.Imaginary)));
        }
        if (!(refTop > 0))
            throw new ArgumentException("reference power must be positive", nameof(reference));
        if (!(errTop > 0))
            return new Evm(0, 0, double.NegativeInfinity, 0, 0, measured.Length);
        int ke = -Math.ILogB(errTop), kr = -Math.ILogB(refTop);
        double refPower = 0, errPower = 0, peak = -1;
        int peakIndex = 0;
        for (int i = 0; i < e.Length; i++)
        {
            Complex r = new(Math.ScaleB(reference[i].Real, kr), Math.ScaleB(reference[i].Imaginary, kr));
            Complex d = new(Math.ScaleB(e[i].Real, ke), Math.ScaleB(e[i].Imaginary, ke));
            refPower += (r.Real * r.Real) + (r.Imaginary * r.Imaginary);
            errPower += (d.Real * d.Real) + (d.Imaginary * d.Imaginary);
            double a = Complex.Abs(d);
            if (a > peak)
                (peak, peakIndex) = (a, i);
        }
        // |e|/|r| = sqrt(errPower/refPower) 2^shift
        int shift = kr - ke + (half ? 1 : 0);
        double rms = Math.ScaleB(Math.Sqrt(errPower / refPower), shift);
        return new Evm(rms, 100 * rms, (10 * Math.Log10(errPower / refPower)) + (shift * DbPerOctave),
            Math.ScaleB(peak / Math.Sqrt(refPower / measured.Length), shift), peakIndex, measured.Length);
    }

    private static readonly double DbPerOctave = 20 * Math.Log10(2);

    /// <summary>Bit error rate of Gray-coded QPSK in AWGN: ½·erfc(√(Eb/N0)), Eb/N0 in dB.</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double QpskBerTheory(double ebN0Db) =>
        0.5 * SpecialFunctions.Erfc(Math.Sqrt(EbN0(ebN0Db)));

    /// <summary>Bit error rate of MSK in AWGN with coherent detection and differential decoding: 2·p·(1 − p),
    /// p = ½·erfc(√(Eb/N0)) (conventions: MSK BER theory; ADR 0780).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    /// <returns>The bit error rate, ½ at −∞ dB and 0 at +∞.</returns>
    public static double MskBerTheory(double ebN0Db)
    {
        double p = 0.5 * SpecialFunctions.Erfc(Math.Sqrt(EbN0(ebN0Db)));
        return 2 * p * (1 - p);
    }

    /// <summary>Bit error rate of DBPSK in AWGN with differential detection: ½·exp(−Eb/N0), Eb/N0 in dB
    /// (conventions: DBPSK BER theory; ADR 0771).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    /// <returns>The bit error rate, ½ at −∞ dB and 0 where Eb/N0 overflows.</returns>
    public static double DbpskBerTheory(double ebN0Db) => 0.5 * Math.Exp(-EbN0(ebN0Db));

    /// <summary>Bit error rate of Gray DQPSK (and π/4-DQPSK) in AWGN with differential detection, by the
    /// trapezoid rule on Simon and Divsalar's integral (conventions: DQPSK BER theory; ADR 0773).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    /// <returns>The bit error rate, ½ at −∞ dB and 0 at +∞.</returns>
    public static double DqpskBerTheory(double ebN0Db)
    {
        double g = EbN0(ebN0Db); // infinite: every exponential is 0
        double r = Math.Sqrt(2), total = 0;
        for (int i = 0; i < TailPanels; i++)
        {
            double s = Math.Sin(2 * Math.PI / TailPanels * i);
            total += Math.Exp(-g * (2 + r * s)) / (r + s);
        }
        return total / (2 * TailPanels);
    }

    /// <summary>Bit error rate of Gray QPSK in Rayleigh fading with a coherent receiver, mean Eb/N0 in
    /// dB: ½·(1 − √(γ/(1+γ))) (conventions: EVM and BER).</summary>
    /// <param name="ebN0Db">Mean Eb/N0 in dB, not NaN.</param>
    public static double QpskBerRayleighTheory(double ebN0Db)
    {
        double g = EbN0(ebN0Db);
        // past the doubles 1/(4γ), to a part in 1e300; else divided in turn, since the product of
        // the two factors overflows past about 9e307 (ADR 0995)
        return double.IsInfinity(g) ? 0.25 * Math.Pow(10, -ebN0Db / 10) : 0.5 / (1 + g) / (1 + Math.Sqrt(g / (1 + g)));
    }

    /// <summary>Exact bit error rate of Gray 16-QAM in AWGN (conventions: EVM and BER).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double Qam16BerTheory(double ebN0Db)
    {
        double r = Math.Sqrt(2 * EbN0(ebN0Db) / 5);
        return (3 * SpecialFunctions.Erfc(r) + 2 * SpecialFunctions.Erfc(3 * r) - SpecialFunctions.Erfc(5 * r)) / 8;
    }

    /// <summary>Exact symbol error rate of 16-QAM in AWGN: p·(2 − p), p = ¾·erfc(r).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double Qam16SerTheory(double ebN0Db)
    {
        double p = 0.75 * SpecialFunctions.Erfc(Math.Sqrt(2 * EbN0(ebN0Db) / 5));
        return p * (2 - p);
    }

    /// <summary>Exact bit error rate of Gray 64-QAM in AWGN (conventions: EVM and BER; ADR 0052).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double Qam64BerTheory(double ebN0Db)
    {
        double r = Math.Sqrt(EbN0(ebN0Db) / 7);
        return (7 * SpecialFunctions.Erfc(r) + 6 * SpecialFunctions.Erfc(3 * r) - SpecialFunctions.Erfc(5 * r)
            + SpecialFunctions.Erfc(9 * r) - SpecialFunctions.Erfc(13 * r)) / 24;
    }

    // (coefficient, multiple of r)
    private static readonly (int C, int M)[] Qam256BerTerms =
    [
        (15, 1), (14, 3), (-1, 5), (5, 9), (4, 11), (-5, 13), (-4, 15),
        (5, 17), (4, 19), (-3, 21), (-2, 23), (1, 25), (-1, 29),
    ];

    /// <summary>Exact bit error rate of Gray 256-QAM in AWGN (conventions: EVM and BER; ADR 0777).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double Qam256BerTheory(double ebN0Db)
    {
        double r = Math.Sqrt(4 * EbN0(ebN0Db) / 85);
        double sum = 0;
        foreach (var (c, m) in Qam256BerTerms)
            sum += c * SpecialFunctions.Erfc(m * r);
        return sum / 64;
    }

    /// <summary>Exact symbol error rate of 256-QAM in AWGN: p·(2 − p), p = (15/16)·erfc(r).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double Qam256SerTheory(double ebN0Db)
    {
        double p = 0.9375 * SpecialFunctions.Erfc(Math.Sqrt(4 * EbN0(ebN0Db) / 85));
        return p * (2 - p);
    }

    /// <summary>Symbol error rate of noncoherent orthogonal M-FSK in AWGN (conventions: EVM and BER;
    /// ADR 0054).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    /// <param name="order">2, 4, 8 or 16.</param>
    public static double FskSerTheory(double ebN0Db, int order = 2)
    {
        int g = order switch
        {
            2 => 1,
            4 => 2,
            8 => 3,
            16 => 4,
            _ => throw new ArgumentException("order must be 2, 4, 8 or 16", nameof(order)),
        };
        double es = g * EbN0(ebN0Db);
        double total = 0, c = 1;
        for (int k = 1; k < order; k++)
        {
            c = c * (order - k) / k;
            double term = c / (k + 1) * Math.Exp(-k * es / (k + 1));
            total = k % 2 == 1 ? total + term : total - term;
        }
        return total;
    }

    /// <summary>Bit error rate of noncoherent orthogonal M-FSK in AWGN: Ps·(M/2)/(M − 1).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    /// <param name="order">2, 4, 8 or 16.</param>
    public static double FskBerTheory(double ebN0Db, int order = 2) =>
        FskSerTheory(ebN0Db, order) * (order / 2.0) / (order - 1);

    /// <summary>Exact symbol error rate of 64-QAM in AWGN: p·(2 − p), p = ⅞·erfc(r).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double Qam64SerTheory(double ebN0Db)
    {
        double p = 0.875 * SpecialFunctions.Erfc(Math.Sqrt(EbN0(ebN0Db) / 7));
        return p * (2 - p);
    }

    /// <summary>Exact symbol error rate of 8-PSK in AWGN: 2·T(π/8) (conventions: EVM and BER).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double Psk8SerTheory(double ebN0Db) => 2 * PhaseTail(Math.PI / 8, 3 * EbN0(ebN0Db));

    /// <summary>Exact bit error rate of Gray 8-PSK in AWGN: ⅔·(T(π/8) + T(3π/8)).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double Psk8BerTheory(double ebN0Db)
    {
        double esN0 = 3 * EbN0(ebN0Db);
        return 2.0 / 3 * (PhaseTail(Math.PI / 8, esN0) + PhaseTail(3 * Math.PI / 8, esN0));
    }

    /// <summary>Exact symbol error rate of 16-PSK in AWGN: 2·T(π/16) with Es = 4·Eb (conventions: EVM and
    /// BER; ADR 0783).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double Psk16SerTheory(double ebN0Db) => 2 * PhaseTail(Math.PI / 16, 4 * EbN0(ebN0Db));

    /// <summary>Exact bit error rate of Gray 16-PSK in AWGN: T₁/2 + T₃/2 + (T₉ + T₁₁ − T₁₃ − T₁₅)/4 with
    /// Tⱼ = T(jπ/16) (conventions: EVM and BER; ADR 0783).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double Psk16BerTheory(double ebN0Db)
    {
        double esN0 = 4 * EbN0(ebN0Db);
        double T(int j) => PhaseTail(j * Math.PI / 16, esN0);
        return (T(1) + T(3)) / 2 + (T(9) + T(11) - T(13) - T(15)) / 4;
    }

    private static double EbN0(double ebN0Db)
    {
        if (double.IsNaN(ebN0Db))
            throw new ArgumentOutOfRangeException(nameof(ebN0Db), ebN0Db, "must not be NaN");
        return Math.Pow(10, ebN0Db / 10);
    }

    private const int TailPanels = 4096;
    private const double SmallTail = 0.01;

    // P(differential phase beyond psi on one side), Pawula's integral by Simpson's rule
    private static double DifferentialTail(double psi, double esN0)
    {
        if (esN0 == 0)
            return (Math.PI - psi) / (2 * Math.PI);
        double c = Math.Cos(psi), h = Math.PI / TailPanels, total = 0;
        for (int i = 0; i <= TailPanels; i++)
        {
            double d = 1 - c * Math.Cos(h * i - Math.PI / 2);
            double w = i == 0 || i == TailPanels ? 1 : i % 2 == 1 ? 4 : 2;
            total += w * Math.Exp(-esN0 * d) / d;
        }
        return total * h / 3 * Math.Sin(psi) / (4 * Math.PI);
    }

    /// <summary>Symbol error rate of D8PSK with the differential detector in AWGN: 2·F(π/8)
    /// (conventions: D8PSK error rates; ADR 0778).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double D8pskSerTheory(double ebN0Db) => 2 * DifferentialTail(Math.PI / 8, 3 * EbN0(ebN0Db));

    /// <summary>Bit error rate of Gray D8PSK with the differential detector in AWGN:
    /// ⅔·(F(π/8) + F(3π/8)) (conventions: D8PSK error rates; ADR 0778).</summary>
    /// <param name="ebN0Db">Eb/N0 in dB, not NaN.</param>
    public static double D8pskBerTheory(double ebN0Db)
    {
        double esN0 = 3 * EbN0(ebN0Db);
        return 2.0 / 3 * (DifferentialTail(Math.PI / 8, esN0) + DifferentialTail(3 * Math.PI / 8, esN0));
    }

    // P(received phase beyond psi on one side), Pawula's integral by Simpson's rule
    private static double PhaseTail(double psi, double esN0)
    {
        double k = esN0 * Math.Sin(psi) * Math.Sin(psi);
        if (k == 0)
            return (Math.PI - psi) / (2 * Math.PI);
        if (double.IsPositiveInfinity(k))
            return 0;
        if (k < SmallTail) // the boundary layer at theta = 0 is finer than the panels: t = cot(theta)
        {
            double c = Math.Cos(psi) / Math.Sin(psi);
            double step = Math.Abs(c) / TailPanels;
            double part = 0;
            for (int i = 0; i <= TailPanels; i++)
            {
                double t = i * step;
                part += (i == 0 || i == TailPanels ? 1 : i % 2 == 1 ? 4 : 2) * Math.Exp(-k * t * t) / (1 + (t * t));
            }
            part *= step / 3;
            return (SpecialFunctions.Erfc(Math.Sqrt(k)) / 4) + (Math.CopySign(part, c) * Math.Exp(-k) / (2 * Math.PI));
        }
        double h = (Math.PI - psi) / TailPanels;
        double total = 0;
        for (int i = 1; i < TailPanels; i++)
        {
            double s = Math.Sin(i * h);
            total += (i % 2 == 1 ? 4 : 2) * Math.Exp(-k / (s * s));
        }
        total += Math.Exp(-esN0); // the theta = 0 end is 0
        return total * h / 3 / (2 * Math.PI);
    }
}
