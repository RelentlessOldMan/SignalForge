namespace SignalForge;

/// <summary>Unit conversions: dB, dBm, voltage and power. Definitions in docs/conventions.md.</summary>
public static class Units
{
    /// <summary>Default reference impedance in ohms.</summary>
    public const double DefaultImpedance = 50.0;

    /// <summary>Power ratio to dB: 10·log10(ratio). Zero gives −∞; negative or NaN throws.</summary>
    public static double LinToDb(double ratio) => 10.0 * Math.Log10(NonNegative(ratio, nameof(ratio)));

    /// <summary>dB to power ratio: 10^(dB/10).</summary>
    public static double DbToLin(double db) => Math.Pow(10.0, db / 10.0);

    /// <summary>Amplitude ratio to dB: 20·log10(ratio). Zero gives −∞; negative or NaN throws.</summary>
    public static double AmpToDb(double ratio) => 20.0 * Math.Log10(NonNegative(ratio, nameof(ratio)));

    /// <summary>dB to amplitude ratio: 10^(dB/20).</summary>
    public static double DbToAmp(double db) => Math.Pow(10.0, db / 20.0);

    /// <summary>Power in watts to dBm.</summary>
    public static double WToDbm(double watts)
    {
        double w = NonNegative(watts, nameof(watts));
        double q = w / 1e-3;
        // past the doubles, the sum of the logs (ADR 0998)
        return Far(q, w) ? (10.0 * Math.Log10(w)) + 30.0 : 10.0 * Math.Log10(q);
    }

    /// <summary>Power in dBm to watts.</summary>
    public static double DbmToW(double dbm)
    {
        double p = 1e-3 * Math.Pow(10.0, dbm / 10.0);
        // past the doubles, one power of the shifted exponent (ADR 0998)
        return Far(p, dbm) ? Math.Pow(10.0, (dbm - 30.0) / 10.0) : p;
    }

    /// <summary>RMS voltage across <paramref name="impedance"/> ohms to dBm (P = Vrms² / R).</summary>
    public static double VrmsToDbm(double vrms, double impedance = DefaultImpedance)
    {
        double r = Positive(impedance, nameof(impedance));
        double v = NonNegative(vrms, nameof(vrms));
        double q = v * v / r / 1e-3;
        // past the doubles, the sum of the logs (ADR 0998)
        return Far(q, v) ? (20.0 * Math.Log10(v)) - (10.0 * Math.Log10(r)) + 30.0 : 10.0 * Math.Log10(q);
    }

    /// <summary>Power in dBm to RMS voltage across <paramref name="impedance"/> ohms.</summary>
    public static double DbmToVrms(double dbm, double impedance = DefaultImpedance)
    {
        double r = Positive(impedance, nameof(impedance));
        double pr = 1e-3 * Math.Pow(10.0, dbm / 10.0) * r;
        if (!Far(pr, dbm))
        {
            return Math.Sqrt(pr);
        }
        // past the doubles, sqrt(1e-3 R) t t with t = 10^(dBm/40): neither product leaves the
        // doubles unless the result does (ADR 0998)
        double t = Math.Pow(10.0, dbm / 40.0);
        return Math.Sqrt(r) * Math.Sqrt(1e-3) * t * t;
    }

    /// <summary>The smallest normal double (ADR 0998).</summary>
    private const double MinNormal = 2.2250738585072014e-308;

    /// <summary>Where the intermediate <paramref name="q"/> left the normal doubles though
    /// <paramref name="x"/> did not cause it.</summary>
    private static bool Far(double q, double x) => double.IsFinite(x) && (q < MinNormal || double.IsInfinity(q));

    /// <summary>Frequency in Hz to mel: HTK <c>2595·log10(1 + f/700)</c>, or Slaney, linear below
    /// 1 kHz and logarithmic above (conventions: Mel scale; ADR 0154).</summary>
    /// <param name="hz">A frequency, finite and non-negative.</param>
    /// <param name="scale">Which mel definition.</param>
    /// <returns>The mel value.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double HzToMel(double hz, MelScale scale = MelScale.Htk)
    {
        MelScaleKnown(scale);
        FiniteNonNegative(hz, nameof(hz));
        // HTK through log1p, so a tiny hz keeps its digits (ADR 0831)
        return scale switch
        {
            MelScale.Htk => TinyFirst(hz, static x => 2595.0 * Spectral.LogP1(x / 700.0) / Math.Log(10)),
            MelScale.Slaney => hz >= 1000.0 ? 15.0 + Math.Log(hz / 1000.0) / SlaneyLogStep : hz / SlaneyHzPerMel,
            _ => throw new ArgumentOutOfRangeException(nameof(scale), scale, "unknown mel scale"),
        };
    }

    /// <summary>Mel to frequency in Hz, the inverse of <see cref="HzToMel"/> (conventions: Mel
    /// scale; ADR 0154).</summary>
    /// <param name="mel">A mel value, finite and non-negative.</param>
    /// <param name="scale">Which mel definition.</param>
    /// <returns>The frequency in Hz.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double MelToHz(double mel, MelScale scale = MelScale.Htk)
    {
        MelScaleKnown(scale);
        FiniteNonNegative(mel, nameof(mel));
        // HTK through expm1, so a tiny mel keeps its digits (ADR 0831)
        return scale switch
        {
            MelScale.Htk => TinyFirst(mel, static x => 700.0 * Spectral.ExpM1(x * Math.Log(10) / 2595.0)),
            MelScale.Slaney => mel >= 15.0 ? 1000.0 * Math.Exp((mel - 15.0) * SlaneyLogStep) : mel * SlaneyHzPerMel,
            _ => throw new ArgumentOutOfRangeException(nameof(scale), scale, "unknown mel scale"),
        };
    }

    /// <summary>Frequency in Hz to ERB number, <c>21.4·log10(4.37 f/1000 + 1)</c> (conventions:
    /// ERB scale; ADR 0160).</summary>
    /// <param name="hz">A frequency, finite and non-negative.</param>
    /// <returns>The ERB number.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double HzToErbRate(double hz)
    {
        FiniteNonNegative(hz, nameof(hz));
        return TinyFirst(hz, static x => 21.4 * Spectral.LogP1(ErbX(x)) / Math.Log(10));
    }

    /// <summary>ERB number to frequency in Hz, the inverse of <see cref="HzToErbRate"/>
    /// (conventions: ERB scale; ADR 0160).</summary>
    /// <param name="erb">An ERB number, finite and non-negative.</param>
    /// <returns>The frequency in Hz.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double ErbRateToHz(double erb)
    {
        FiniteNonNegative(erb, nameof(erb));
        // expm1, so a tiny erb keeps its digits; a value past 2^1000 over 2^4 before the 1000,
        // exactly, so the product cannot pass the doubles before the 1/4.37 (ADR 0831)
        return TinyFirst(erb, static x =>
        {
            double p = Spectral.ExpM1(x * Math.Log(10) / 21.4);
            int s = p > Math.ScaleB(1, 1000) ? 4 : 0;
            return Math.ScaleB(Math.ScaleB(p, -s) * 1000.0 / 4.37, s);
        });
    }

    /// <summary><paramref name="f"/> of <paramref name="x"/>, with an <paramref name="x"/> below
    /// 2^-1000 scaled up by 2^600 first and the result scaled back: <paramref name="f"/> is linear
    /// there to a part in 2^400, and the scaling is exact up to the one rounding of a subnormal
    /// result, so the digits x/700 and the like would lose among the subnormals are kept; bit for
    /// bit the same from 2^-1000 (ADR 0999).</summary>
    private static double TinyFirst(double x, Func<double, double> f) =>
        x < Math.ScaleB(1.0, -1000) ? Math.ScaleB(f(Math.ScaleB(x, 600)), -600) : f(x);

    /// <summary>The auditory filter's equivalent rectangular bandwidth in Hz,
    /// <c>24.7·(4.37 f/1000 + 1)</c> (conventions: ERB scale; ADR 0160).</summary>
    /// <param name="hz">A frequency, finite and non-negative.</param>
    /// <returns>The bandwidth in Hz.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double ErbBandwidth(double hz)
    {
        FiniteNonNegative(hz, nameof(hz));
        return 24.7 * (ErbX(hz) + 1.0);
    }

    // 4.37 hz / 1000, with hz past 2^1000 over 2^4 first and the result scaled back, exactly, so
    // 4.37 hz cannot pass the doubles; bit for bit the same below (ADR 0831).
    private static double ErbX(double hz)
    {
        int s = hz > Math.ScaleB(1, 1000) ? 4 : 0;
        return Math.ScaleB(4.37 * Math.ScaleB(hz, -s) / 1000.0, s);
    }

    /// <summary>Frequencies equally spaced in ERB rate from <paramref name="minFrequency"/> to
    /// <paramref name="maxFrequency"/>, both included, ascending (conventions: ERB-spaced
    /// frequencies; ADR 0162).</summary>
    /// <param name="minFrequency">The lowest frequency in Hz, at least 0.</param>
    /// <param name="maxFrequency">The highest frequency in Hz, above the lowest, finite.</param>
    /// <param name="nFrequencies">How many frequencies, at least 1.</param>
    /// <returns>The frequencies in Hz.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] ErbSpace(double minFrequency, double maxFrequency, int nFrequencies)
    {
        if (!(double.IsFinite(minFrequency) && minFrequency >= 0))
            throw new ArgumentOutOfRangeException(nameof(minFrequency), minFrequency, "must be finite and at least 0");
        if (!(double.IsFinite(maxFrequency) && maxFrequency > minFrequency))
            throw new ArgumentOutOfRangeException(nameof(maxFrequency), maxFrequency, "must be finite and above minFrequency");
        if (nFrequencies < 1)
            throw new ArgumentOutOfRangeException(nameof(nFrequencies), "nFrequencies must be at least 1");
        if (nFrequencies == 1)
            return [minFrequency];
        double eLo = HzToErbRate(minFrequency), eHi = HzToErbRate(maxFrequency);
        var result = new double[nFrequencies];
        result[0] = minFrequency;
        // the round trip through the rate is not exact: each point at most max and at least the
        // one before, so the points never descend nor leave [min, max] (ADR 1000)
        for (int i = 1; i < nFrequencies - 1; i++)
            result[i] = Math.Max(result[i - 1], Math.Min(ErbRateToHz(eLo + (eHi - eLo) * i / (nFrequencies - 1)), maxFrequency));
        result[^1] = maxFrequency;
        return result;
    }

    /// <summary>Frequency in Hz to Bark, Traunmüller (1990) with both corrections (conventions:
    /// Bark scale; ADR 0163).</summary>
    /// <param name="hz">A frequency, finite and non-negative.</param>
    /// <returns>The critical-band rate in Bark.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double HzToBark(double hz)
    {
        FiniteNonNegative(hz, nameof(hz));
        // 26.81 hz passes the doubles above about 6.7e306: there 26.81/(1960/hz + 1), exact (ADR 0842)
        double z = (hz > 1e300 ? 26.81 / (1960.0 / hz + 1.0) : 26.81 * hz / (1960.0 + hz)) - 0.53;
        return z < 2.0 ? z + 0.15 * (2.0 - z) : z > 20.1 ? z + 0.22 * (z - 20.1) : z;
    }

    /// <summary>Bark to frequency in Hz, the inverse of <see cref="HzToBark"/> (conventions: Bark
    /// scale; ADR 0163).</summary>
    /// <param name="bark">A Bark value, finite, at least <c>HzToBark(0)</c> and below 27.6396.</param>
    /// <returns>The frequency in Hz.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double BarkToHz(double bark)
    {
        if (!(double.IsFinite(bark) && bark >= BarkAtZero))
            throw new ArgumentOutOfRangeException(nameof(bark), bark, "must be finite and at least HzToBark(0)");
        double z = bark < 2.0 ? (bark - 0.3) / 0.85 : bark > 20.1 ? (bark + 4.422) / 1.22 : bark;
        if (!(z < 26.28))
            throw new ArgumentOutOfRangeException(nameof(bark), bark, "must be below the limit 27.6396");
        return Math.Max(0.0, 1960.0 * (z + 0.53) / (26.28 - z));
    }

    /// <summary>The IEC 61672-1 A-weighting in dB, 0 at 1 kHz (conventions: Frequency
    /// weightings; ADR 0164).</summary>
    /// <param name="frequency">A frequency in Hz, finite and non-negative.</param>
    /// <returns>The weighting in dB; negative infinity at 0 Hz.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double AWeighting(double frequency)
    {
        FiniteNonNegative(frequency, nameof(frequency));
        return ARaw(frequency) - A1000;
    }

    /// <summary>The IEC 61672-1 C-weighting in dB, 0 at 1 kHz (conventions: Frequency
    /// weightings; ADR 0164).</summary>
    /// <param name="frequency">A frequency in Hz, finite and non-negative.</param>
    /// <returns>The weighting in dB; negative infinity at 0 Hz.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double CWeighting(double frequency)
    {
        FiniteNonNegative(frequency, nameof(frequency));
        return CRaw(frequency) - C1000;
    }

    /// <summary>IEC 61260-1 base-10 fractional-octave bands with mid-band frequencies in
    /// [<paramref name="minFrequency"/>, <paramref name="maxFrequency"/>], as rows
    /// <c>[lower, center, upper]</c> (conventions: Fractional-octave bands; ADR 0167).</summary>
    /// <param name="fraction">Bands per octave <c>b</c>, at least 1.</param>
    /// <param name="minFrequency">The lowest mid-band frequency in Hz, positive and finite.</param>
    /// <param name="maxFrequency">The highest mid-band frequency in Hz, at least the lowest, finite.</param>
    /// <returns>The bands, ascending; empty if none qualifies.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[][] OctaveBands(int fraction, double minFrequency, double maxFrequency)
    {
        if (fraction < 1)
            throw new ArgumentOutOfRangeException(nameof(fraction), fraction, "must be at least 1");
        if (!(double.IsFinite(minFrequency) && minFrequency > 0))
            throw new ArgumentOutOfRangeException(nameof(minFrequency), minFrequency, "must be finite and positive");
        if (!(double.IsFinite(maxFrequency) && maxFrequency >= minFrequency))
            throw new ArgumentOutOfRangeException(nameof(maxFrequency), maxFrequency, "must be finite and at least minFrequency");
        double shift = fraction % 2 == 0 ? 0.5 : 0.0;
        // below 2^-1012, log10 f - 3 and one power of 10: f / 1000 and a subnormal power of 10 lose
        // the low frequencies (ADR 0894)
        long first = (long)Math.Floor(fraction * 10.0 / 3 * LogKilo(minFrequency) - shift) - 1;
        long last = (long)Math.Ceiling(fraction * 10.0 / 3 * LogKilo(maxFrequency) - shift) + 1;
        double half = Math.Pow(10, 3.0 / (20.0 * fraction));
        var rows = new List<double[]>();
        for (long x = first; x <= last; x++)
        {
            double e = 3 * (x + shift) / (10.0 * fraction);
            double center = e > -300 ? 1000 * Math.Pow(10, e) : Math.Pow(10, 3 + e);
            if (minFrequency <= center && center <= maxFrequency)
                rows.Add([center / half, center, center * half]);
        }
        return [.. rows];
    }

    // log10(f / 1000), and below 2^-1012 log10 f - 3 (ADR 0894)
    private static double LogKilo(double f) =>
        f >= Math.ScaleB(1.0, -1012) ? Math.Log10(f / 1000) : Math.Log10(f) - 3;

    internal const double WeightF1 = 20.598997, WeightF2 = 107.65265, WeightF3 = 737.86223, WeightF4 = 12194.217;

    private static double ARaw(double f) =>
        40.0 * Math.Log10(WeightF4) + 80.0 * Math.Log10(f)
        - 40.0 * Math.Log10(double.Hypot(f, WeightF1)) - 20.0 * Math.Log10(double.Hypot(f, WeightF2))
        - 20.0 * Math.Log10(double.Hypot(f, WeightF3)) - 40.0 * Math.Log10(double.Hypot(f, WeightF4));

    private static double CRaw(double f) =>
        40.0 * Math.Log10(WeightF4) + 40.0 * Math.Log10(f)
        - 40.0 * Math.Log10(double.Hypot(f, WeightF1)) - 40.0 * Math.Log10(double.Hypot(f, WeightF4));

    private static readonly double A1000 = ARaw(1000.0);
    private static readonly double C1000 = CRaw(1000.0);

    private const double BarkAtZero = -0.53 + 0.15 * (2.0 - -0.53);

    private const double SlaneyHzPerMel = 200.0 / 3.0;
    private static readonly double SlaneyLogStep = Math.Log(6.4) / 27.0;

    /// <summary>The scale is checked before the value, as Python does (ADR 1001).</summary>
    private static void MelScaleKnown(MelScale scale)
    {
        if (scale is not (MelScale.Htk or MelScale.Slaney))
            throw new ArgumentOutOfRangeException(nameof(scale), scale, "unknown mel scale");
    }

    private static void FiniteNonNegative(double x, string name)
    {
        if (!(double.IsFinite(x) && x >= 0))
            throw new ArgumentOutOfRangeException(name, x, "must be finite and non-negative");
    }

    private static double NonNegative(double x, string name) =>
        x >= 0 ? x : throw new ArgumentOutOfRangeException(name, x, "must be non-negative");

    private static double Positive(double x, string name) =>
        Check.PositiveFinite(x, name);
}

/// <summary>Which mel scale (conventions: Mel scale; ADR 0154).</summary>
public enum MelScale
{
    /// <summary>HTK: <c>2595·log10(1 + f/700)</c>.</summary>
    Htk,

    /// <summary>Slaney: linear at 200/3 Hz per mel to 1 kHz (15 mel), then 27 mel per factor of 6.4.</summary>
    Slaney,
}
