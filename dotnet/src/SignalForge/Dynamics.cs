using System.Numerics;

namespace SignalForge;

public static partial class Dsp
{
    /// <summary>Static compressor gain in dB: 0 below the threshold, slope
    /// <c>1/ratio − 1</c> above, with a quadratic knee of width <paramref name="kneeDb"/>
    /// (conventions: Compressor gain computer; ADR 0254).</summary>
    /// <param name="levelDb">Finite input levels in dB, at least one.</param>
    /// <param name="thresholdDb">The threshold in dB, finite.</param>
    /// <param name="ratio">The compression ratio, finite and at least 1.</param>
    /// <param name="kneeDb">The knee width in dB, finite and at least 0.</param>
    /// <returns>One gain in dB, at most 0, per level.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] CompressorGain(ReadOnlySpan<double> levelDb, double thresholdDb, double ratio, double kneeDb = 0)
    {
        if (!double.IsFinite(thresholdDb))
            throw new ArgumentOutOfRangeException(nameof(thresholdDb), "threshold_db must be finite");
        if (!double.IsFinite(ratio) || !(ratio >= 1))
            throw new ArgumentOutOfRangeException(nameof(ratio), "ratio must be at least 1");
        if (!double.IsFinite(kneeDb) || !(kneeDb >= 0))
            throw new ArgumentOutOfRangeException(nameof(kneeDb), "knee_db must be at least 0");
        if (levelDb.IsEmpty)
            throw new ArgumentException("level_db must not be empty", nameof(levelDb));
        double s = 1 / ratio - 1;
        var g = new double[levelDb.Length];
        for (int n = 0; n < levelDb.Length; n++)
        {
            if (!double.IsFinite(levelDb[n]))
                throw new ArgumentException("level_db must be finite", nameof(levelDb));
            double d = levelDb[n] - thresholdDb;
            if (2 * d < -kneeDb)
                g[n] = 0;
            else if (2 * d > kneeDb)
                g[n] = s * d;
            else if (kneeDb > 0)
            {
                double q = d + kneeDb / 2;
                g[n] = s * q * q / (2 * kneeDb);
            }
        }
        return g;
    }

    /// <summary>Passes real samples while <c>|x| &gt; threshold</c> and for
    /// <paramref name="hold"/> samples after, 0 otherwise (conventions: Noise gate;
    /// ADR 0255).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="threshold">The opening level, finite and at least 0.</param>
    /// <param name="hold">Samples to stay open after the last one above the threshold, at least 0.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] NoiseGate(ReadOnlySpan<double> samples, double threshold, int hold = 0)
    {
        CheckNoiseGate(threshold, hold);
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        var y = new double[samples.Length];
        long c = (long)hold + 1;
        for (int n = 0; n < samples.Length; n++)
        {
            double v = samples[n];
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
            c = Math.Abs(v) > threshold ? 0 : Math.Min(c + 1, (long)hold + 1);
            y[n] = c <= hold ? v : 0;
        }
        return y;
    }

    /// <summary>Passes complex samples while <c>|x| &gt; threshold</c> and for
    /// <paramref name="hold"/> samples after, 0 otherwise (conventions: Noise gate;
    /// ADR 0255).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="threshold">The opening level, finite and at least 0.</param>
    /// <param name="hold">Samples to stay open after the last one above the threshold, at least 0.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] NoiseGate(ReadOnlySpan<Complex> samples, double threshold, int hold = 0)
    {
        CheckNoiseGate(threshold, hold);
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        var y = new Complex[samples.Length];
        long c = (long)hold + 1;
        for (int n = 0; n < samples.Length; n++)
        {
            Complex v = samples[n];
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
            c = Complex.Abs(v) > threshold ? 0 : Math.Min(c + 1, (long)hold + 1);
            y[n] = c <= hold ? v : Complex.Zero;
        }
        return y;
    }

    private static void CheckNoiseGate(double threshold, int hold)
    {
        if (!double.IsFinite(threshold) || !(threshold >= 0))
            throw new ArgumentOutOfRangeException(nameof(threshold), "threshold must be at least 0");
        if (hold < 0)
            throw new ArgumentOutOfRangeException(nameof(hold), "hold must be at least 0");
    }

    /// <summary>Static downward-expander gain in dB: 0 above the threshold, slope
    /// <c>ratio − 1</c> below, with a quadratic knee of width <paramref name="kneeDb"/>
    /// (conventions: Downward-expander gain computer; ADR 0256).</summary>
    /// <param name="levelDb">Finite input levels in dB, at least one.</param>
    /// <param name="thresholdDb">The threshold in dB, finite.</param>
    /// <param name="ratio">The expansion ratio, finite and at least 1.</param>
    /// <param name="kneeDb">The knee width in dB, finite and at least 0.</param>
    /// <returns>One gain in dB, at most 0, per level.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] ExpanderGain(ReadOnlySpan<double> levelDb, double thresholdDb, double ratio, double kneeDb = 0)
    {
        if (!double.IsFinite(thresholdDb))
            throw new ArgumentOutOfRangeException(nameof(thresholdDb), "threshold_db must be finite");
        if (!double.IsFinite(ratio) || !(ratio >= 1))
            throw new ArgumentOutOfRangeException(nameof(ratio), "ratio must be at least 1");
        if (!double.IsFinite(kneeDb) || !(kneeDb >= 0))
            throw new ArgumentOutOfRangeException(nameof(kneeDb), "knee_db must be at least 0");
        if (levelDb.IsEmpty)
            throw new ArgumentException("level_db must not be empty", nameof(levelDb));
        double s = ratio - 1;
        var g = new double[levelDb.Length];
        for (int n = 0; n < levelDb.Length; n++)
        {
            if (!double.IsFinite(levelDb[n]))
                throw new ArgumentException("level_db must be finite", nameof(levelDb));
            double d = levelDb[n] - thresholdDb;
            if (2 * d > kneeDb)
                g[n] = 0;
            else if (2 * d < -kneeDb)
                g[n] = s * d;
            else if (kneeDb > 0)
            {
                double q = d - kneeDb / 2;
                g[n] = -(s * q * q / (2 * kneeDb));
            }
        }
        return g;
    }

    /// <summary>Feed-forward compressor on real samples: envelope follower, compressor gain in
    /// dB, makeup, applied per sample (conventions: Feed-forward compressor; ADR 0257).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="thresholdDb">The threshold in dB, finite.</param>
    /// <param name="ratio">The compression ratio, finite and at least 1.</param>
    /// <param name="attack">The detector's attack coefficient, in [0, 1).</param>
    /// <param name="release">The detector's release coefficient, in [0, 1).</param>
    /// <param name="kneeDb">The knee width in dB, finite and at least 0.</param>
    /// <param name="makeupDb">The makeup gain in dB, finite.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Compress(ReadOnlySpan<double> samples, double thresholdDb, double ratio, double attack, double release, double kneeDb = 0, double makeupDb = 0) =>
        Compress(samples, thresholdDb, ratio, attack, release, kneeDb, makeupDb, nameof(thresholdDb), nameof(ratio));

    // thresholdName, ratioName: the caller's parameters for the threshold and ratio (ADR 0850)
    private static double[] Compress(ReadOnlySpan<double> samples, double thresholdDb, double ratio, double attack, double release, double kneeDb, double makeupDb, string thresholdName, string ratioName)
    {
        CheckCompress(thresholdDb, ratio, kneeDb, makeupDb, thresholdName, ratioName);
        double[] f = DynamicsFactors(EnvelopeFollower(samples, attack, release), l => CompressorGain(l, thresholdDb, ratio, kneeDb), makeupDb);
        for (int n = 0; n < f.Length; n++)
            f[n] = samples[n] * f[n];
        return f;
    }

    /// <summary>Feed-forward compressor on complex samples: envelope follower, compressor gain in
    /// dB, makeup, applied per sample (conventions: Feed-forward compressor; ADR 0257).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="thresholdDb">The threshold in dB, finite.</param>
    /// <param name="ratio">The compression ratio, finite and at least 1.</param>
    /// <param name="attack">The detector's attack coefficient, in [0, 1).</param>
    /// <param name="release">The detector's release coefficient, in [0, 1).</param>
    /// <param name="kneeDb">The knee width in dB, finite and at least 0.</param>
    /// <param name="makeupDb">The makeup gain in dB, finite.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] Compress(ReadOnlySpan<Complex> samples, double thresholdDb, double ratio, double attack, double release, double kneeDb = 0, double makeupDb = 0)
    {
        CheckCompress(thresholdDb, ratio, kneeDb, makeupDb);
        double[] f = DynamicsFactors(EnvelopeFollower(samples, attack, release), l => CompressorGain(l, thresholdDb, ratio, kneeDb), makeupDb);
        var y = new Complex[f.Length];
        for (int n = 0; n < f.Length; n++)
            y[n] = new Complex(samples[n].Real * f[n], samples[n].Imaginary * f[n]);
        return y;
    }

    private static void CheckCompress(double thresholdDb, double ratio, double kneeDb, double makeupDb) =>
        CheckCompress(thresholdDb, ratio, kneeDb, makeupDb, nameof(thresholdDb), nameof(ratio));

    private static void CheckCompress(double thresholdDb, double ratio, double kneeDb, double makeupDb, string thresholdName, string ratioName)
    {
        if (!double.IsFinite(thresholdDb))
            throw new ArgumentOutOfRangeException(thresholdName, $"{thresholdName} must be finite");
        if (!double.IsFinite(ratio) || !(ratio >= 1))
            throw new ArgumentOutOfRangeException(ratioName, $"{ratioName} must be at least 1");
        if (!double.IsFinite(kneeDb) || !(kneeDb >= 0))
            throw new ArgumentOutOfRangeException(nameof(kneeDb), "knee_db must be at least 0");
        if (!double.IsFinite(makeupDb))
            throw new ArgumentOutOfRangeException(nameof(makeupDb), "makeup_db must be finite");
    }

    private static double[] DynamicsFactors(double[] env, Func<double[], double[]> gain, double makeupDb)
    {
        int m = 0;
        foreach (double e in env)
        {
            if (e > 0)
                m++;
        }
        var levels = new double[m];
        int k = 0;
        foreach (double e in env)
        {
            if (e > 0)
                levels[k++] = 20 * Math.Log10(e);
        }
        double[] gp = m > 0 ? gain(levels) : [];
        var f = new double[env.Length];
        k = 0;
        for (int n = 0; n < env.Length; n++)
        {
            double g = env[n] > 0 ? gp[k++] : 0;
            f[n] = Math.Pow(10, (g + makeupDb) / 20);
        }
        return f;
    }

    /// <summary>Downward expander on real samples: envelope follower, expander gain in dB,
    /// makeup, applied per sample (conventions: Downward expander; ADR 0258).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="thresholdDb">The threshold in dB, finite.</param>
    /// <param name="ratio">The expansion ratio, finite and at least 1.</param>
    /// <param name="attack">The detector's attack coefficient, in [0, 1).</param>
    /// <param name="release">The detector's release coefficient, in [0, 1).</param>
    /// <param name="kneeDb">The knee width in dB, finite and at least 0.</param>
    /// <param name="makeupDb">The makeup gain in dB, finite.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Expand(ReadOnlySpan<double> samples, double thresholdDb, double ratio, double attack, double release, double kneeDb = 0, double makeupDb = 0)
    {
        CheckCompress(thresholdDb, ratio, kneeDb, makeupDb);
        double[] f = DynamicsFactors(EnvelopeFollower(samples, attack, release), l => ExpanderGain(l, thresholdDb, ratio, kneeDb), makeupDb);
        for (int n = 0; n < f.Length; n++)
            f[n] = samples[n] * f[n];
        return f;
    }

    /// <summary>Downward expander on complex samples: envelope follower, expander gain in dB,
    /// makeup, applied per sample (conventions: Downward expander; ADR 0258).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="thresholdDb">The threshold in dB, finite.</param>
    /// <param name="ratio">The expansion ratio, finite and at least 1.</param>
    /// <param name="attack">The detector's attack coefficient, in [0, 1).</param>
    /// <param name="release">The detector's release coefficient, in [0, 1).</param>
    /// <param name="kneeDb">The knee width in dB, finite and at least 0.</param>
    /// <param name="makeupDb">The makeup gain in dB, finite.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] Expand(ReadOnlySpan<Complex> samples, double thresholdDb, double ratio, double attack, double release, double kneeDb = 0, double makeupDb = 0)
    {
        CheckCompress(thresholdDb, ratio, kneeDb, makeupDb);
        double[] f = DynamicsFactors(EnvelopeFollower(samples, attack, release), l => ExpanderGain(l, thresholdDb, ratio, kneeDb), makeupDb);
        var y = new Complex[f.Length];
        for (int n = 0; n < f.Length; n++)
            y[n] = new Complex(samples[n].Real * f[n], samples[n].Imaginary * f[n]);
        return y;
    }

    /// <summary>Lookahead peak limiter on real samples (conventions: Lookahead peak limiter;
    /// ADR 0269).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="threshold">The largest output magnitude, finite and positive.</param>
    /// <param name="lookahead">Samples ahead the gain allows for, at least 0.</param>
    /// <param name="release">The one-pole recovery coefficient, in [0, 1).</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Limit(ReadOnlySpan<double> samples, double threshold, int lookahead, double release)
    {
        CheckLimit(threshold, lookahead, release);
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        var mag = new double[samples.Length];
        for (int n = 0; n < samples.Length; n++)
        {
            if (!double.IsFinite(samples[n]))
                throw new ArgumentException("samples must be finite", nameof(samples));
            mag[n] = Math.Abs(samples[n]);
        }
        double[] g = LimitGain(mag, threshold, lookahead, release);
        var y = new double[samples.Length];
        for (int n = 0; n < samples.Length; n++)
            y[n] = samples[n] * g[n];
        return y;
    }

    /// <summary>Lookahead peak limiter on complex samples, part by part (conventions: Lookahead
    /// peak limiter; ADR 0269).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="threshold">The largest output magnitude, finite and positive.</param>
    /// <param name="lookahead">Samples ahead the gain allows for, at least 0.</param>
    /// <param name="release">The one-pole recovery coefficient, in [0, 1).</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] Limit(ReadOnlySpan<Complex> samples, double threshold, int lookahead, double release)
    {
        CheckLimit(threshold, lookahead, release);
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        var mag = new double[samples.Length];
        for (int n = 0; n < samples.Length; n++)
        {
            Complex v = samples[n];
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
            mag[n] = Complex.Abs(v);
        }
        double[] g = LimitGain(mag, threshold, lookahead, release);
        var y = new Complex[samples.Length];
        for (int n = 0; n < samples.Length; n++)
            y[n] = new Complex(samples[n].Real * g[n], samples[n].Imaginary * g[n]);
        return y;
    }

    private static void CheckLimit(double threshold, int lookahead, double release)
    {
        if (!double.IsFinite(threshold) || !(threshold > 0))
            throw new ArgumentOutOfRangeException(nameof(threshold), "threshold must be positive");
        if (lookahead < 0)
            throw new ArgumentOutOfRangeException(nameof(lookahead), "lookahead must be at least 0");
        if (!double.IsFinite(release) || release < 0 || release >= 1)
            throw new ArgumentOutOfRangeException(nameof(release), "release must be in [0, 1)");
    }

    private static double[] LimitGain(double[] mag, double threshold, int lookahead, double release)
    {
        int count = mag.Length;
        var c = new double[count];
        for (int n = 0; n < count; n++)
            c[n] = mag[n] > threshold ? threshold / mag[n] : 1.0;
        var g = new double[count];
        double prev = 1.0;
        for (int n = 0; n < count; n++)
        {
            double a = c[n];
            int end = (int)Math.Min((long)n + lookahead, count - 1);
            for (int k = n + 1; k <= end; k++)
                a = Math.Min(a, c[k]);
            prev = a < prev ? a : a + release * (prev - a);
            g[n] = prev;
        }
        return g;
    }

    /// <summary>Sidechain compressor on real samples: the compressor's gain from the envelope
    /// of <paramref name="key"/>, applied to <paramref name="samples"/> (conventions: Sidechain
    /// compressor; ADR 0278).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="key">Real, finite samples that drive the detector, as many as
    /// <paramref name="samples"/>.</param>
    /// <param name="thresholdDb">The threshold in dB, finite.</param>
    /// <param name="ratio">The compression ratio, finite and at least 1.</param>
    /// <param name="attack">The detector's attack coefficient, in [0, 1).</param>
    /// <param name="release">The detector's release coefficient, in [0, 1).</param>
    /// <param name="kneeDb">The knee width in dB, finite and at least 0.</param>
    /// <param name="makeupDb">The makeup gain in dB, finite.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Duck(ReadOnlySpan<double> samples, ReadOnlySpan<double> key, double thresholdDb, double ratio, double attack, double release, double kneeDb = 0, double makeupDb = 0) =>
        Duck(samples, key, thresholdDb, ratio, attack, release, kneeDb, makeupDb, nameof(key));

    // keyName: the caller's parameter for the key (ADR 0847)
    private static double[] Duck(ReadOnlySpan<double> samples, ReadOnlySpan<double> key, double thresholdDb, double ratio, double attack, double release, double kneeDb, double makeupDb, string keyName)
    {
        double[] f = DuckFactors(samples.Length, key, thresholdDb, ratio, attack, release, kneeDb, makeupDb, keyName);
        for (int n = 0; n < f.Length; n++)
        {
            if (!double.IsFinite(samples[n]))
                throw new ArgumentException("samples must be finite", nameof(samples));
            f[n] = samples[n] * f[n];
        }
        return f;
    }

    /// <summary>Sidechain compressor on complex samples: the compressor's gain from the
    /// envelope of <paramref name="key"/>, applied part by part (conventions: Sidechain
    /// compressor; ADR 0278).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="key">Real, finite samples that drive the detector, as many as
    /// <paramref name="samples"/>.</param>
    /// <param name="thresholdDb">The threshold in dB, finite.</param>
    /// <param name="ratio">The compression ratio, finite and at least 1.</param>
    /// <param name="attack">The detector's attack coefficient, in [0, 1).</param>
    /// <param name="release">The detector's release coefficient, in [0, 1).</param>
    /// <param name="kneeDb">The knee width in dB, finite and at least 0.</param>
    /// <param name="makeupDb">The makeup gain in dB, finite.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] Duck(ReadOnlySpan<Complex> samples, ReadOnlySpan<double> key, double thresholdDb, double ratio, double attack, double release, double kneeDb = 0, double makeupDb = 0)
    {
        double[] f = DuckFactors(samples.Length, key, thresholdDb, ratio, attack, release, kneeDb, makeupDb, nameof(key));
        var y = new Complex[f.Length];
        for (int n = 0; n < f.Length; n++)
        {
            Complex x = samples[n];
            if (!double.IsFinite(x.Real) || !double.IsFinite(x.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
            y[n] = new Complex(x.Real * f[n], x.Imaginary * f[n]);
        }
        return y;
    }

    private static double[] DuckFactors(int samples, ReadOnlySpan<double> key, double thresholdDb, double ratio, double attack, double release, double kneeDb, double makeupDb, string keyName)
    {
        CheckCompress(thresholdDb, ratio, kneeDb, makeupDb);
        double[] env = EnvelopeFollower(ToComplexArray(key), attack, release, keyName);
        if (samples != key.Length)
            throw new ArgumentException("samples and key must have the same length", nameof(samples));
        return DynamicsFactors(env, l => CompressorGain(l, thresholdDb, ratio, kneeDb), makeupDb);
    }
}
