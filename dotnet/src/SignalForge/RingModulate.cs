using System.Numerics;

namespace SignalForge;

public static partial class Dsp
{
    /// <summary>Multiplies real samples by the carrier <c>cos(2π·f·n/fs + phase)</c>
    /// (conventions: Ring modulator; ADR 0260).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="frequency">The carrier frequency in Hz, finite.</param>
    /// <param name="sampleRate">The sample rate in Hz, finite and positive.</param>
    /// <param name="phase">The carrier phase in radians, finite.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] RingModulate(ReadOnlySpan<double> samples, double frequency, double sampleRate, double phase = 0)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        double[] c = RingCarrier(samples.Length, frequency, sampleRate, phase, nameof(frequency));
        for (int n = 0; n < c.Length; n++)
        {
            if (!double.IsFinite(samples[n]))
                throw new ArgumentException("samples must be finite", nameof(samples));
            c[n] = samples[n] * c[n];
        }
        return c;
    }

    /// <summary>Multiplies complex samples by the carrier <c>cos(2π·f·n/fs + phase)</c>
    /// (conventions: Ring modulator; ADR 0260).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="frequency">The carrier frequency in Hz, finite.</param>
    /// <param name="sampleRate">The sample rate in Hz, finite and positive.</param>
    /// <param name="phase">The carrier phase in radians, finite.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] RingModulate(ReadOnlySpan<Complex> samples, double frequency, double sampleRate, double phase = 0)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        double[] c = RingCarrier(samples.Length, frequency, sampleRate, phase, nameof(frequency));
        var y = new Complex[c.Length];
        for (int n = 0; n < c.Length; n++)
        {
            Complex v = samples[n];
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
            y[n] = new Complex(v.Real * c[n], v.Imaginary * c[n]);
        }
        return y;
    }

    // The phase (2 pi (f/fs)) n + phase is linear in n, so finite at the last sample means finite
    // everywhere (conventions: Ring modulator). f/fs first: n/fs overflows at a subnormal rate and
    // 2 pi f near 2^1023.
    private static void CheckLfoPhase(double frequency, double sampleRate, int length, double phase, string name)
    {
        if (!double.IsFinite(2.0 * Math.PI * (frequency / sampleRate) * Math.Max(length - 1, 0) + phase))
            throw new ArgumentOutOfRangeException(name, "the oscillator phase (2 pi rate)(n / sample_rate) overflows");
    }

    private static double[] RingCarrier(int length, double frequency, double sampleRate, double phase, string name)
    {
        if (!double.IsFinite(frequency))
            throw new ArgumentOutOfRangeException(name, $"{name} must be finite");
        if (!double.IsFinite(sampleRate) || !(sampleRate > 0))
            throw new ArgumentOutOfRangeException(nameof(sampleRate), "sample_rate must be positive");
        if (!double.IsFinite(phase))
            throw new ArgumentOutOfRangeException(nameof(phase), "phase must be finite");
        CheckLfoPhase(frequency, sampleRate, length, phase, name);
        double w = 2.0 * Math.PI * (frequency / sampleRate);
        var c = new double[length];
        for (int n = 0; n < length; n++)
            c[n] = Math.Cos(w * n + phase);
        return c;
    }

    /// <summary>Multiplies real samples by the tremolo gain
    /// <c>1 − depth·(1 − cos(2π·rate·n/fs))/2</c> (conventions: Tremolo; ADR 0261).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="rate">The oscillator rate in Hz, finite.</param>
    /// <param name="depth">The depth, in [0, 1]; the gain falls to <c>1 − depth</c>.</param>
    /// <param name="sampleRate">The sample rate in Hz, finite and positive.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Tremolo(ReadOnlySpan<double> samples, double rate, double depth, double sampleRate) =>
        Tremolo(samples, rate, depth, sampleRate, nameof(rate), nameof(depth));

    // rateName, depthName: the caller's parameters for the rate and depth (ADR 0849)
    private static double[] Tremolo(ReadOnlySpan<double> samples, double rate, double depth, double sampleRate, string rateName, string depthName)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        double[] g = TremoloGain(samples.Length, rate, depth, sampleRate, rateName, depthName);
        for (int n = 0; n < g.Length; n++)
        {
            if (!double.IsFinite(samples[n]))
                throw new ArgumentException("samples must be finite", nameof(samples));
            g[n] = samples[n] * g[n];
        }
        return g;
    }

    /// <summary>Multiplies complex samples by the tremolo gain
    /// <c>1 − depth·(1 − cos(2π·rate·n/fs))/2</c> (conventions: Tremolo; ADR 0261).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="rate">The oscillator rate in Hz, finite.</param>
    /// <param name="depth">The depth, in [0, 1]; the gain falls to <c>1 − depth</c>.</param>
    /// <param name="sampleRate">The sample rate in Hz, finite and positive.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] Tremolo(ReadOnlySpan<Complex> samples, double rate, double depth, double sampleRate)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        double[] g = TremoloGain(samples.Length, rate, depth, sampleRate, nameof(rate), nameof(depth));
        var y = new Complex[g.Length];
        for (int n = 0; n < g.Length; n++)
        {
            Complex v = samples[n];
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
            y[n] = new Complex(v.Real * g[n], v.Imaginary * g[n]);
        }
        return y;
    }

    private static double[] TremoloGain(int length, double rate, double depth, double sampleRate, string rateName, string depthName)
    {
        if (!double.IsFinite(depth) || !(depth >= 0 && depth <= 1))
            throw new ArgumentOutOfRangeException(depthName, $"{depthName} must be in [0, 1]");
        double[] c = RingCarrier(length, rate, sampleRate, 0, rateName);
        for (int n = 0; n < length; n++)
            c[n] = 1 - depth * (1 - c[n]) / 2;
        return c;
    }

    /// <summary>Reads real samples through a delay <c>delay + depth·cos((2π·rate)·(n/fs))</c>
    /// samples, linearly interpolated, from rest (conventions: Vibrato; ADR 0271).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="delay">The centre delay, samples, finite and at least 0.</param>
    /// <param name="depth">The delay swing, samples, from 0 to <paramref name="delay"/>.</param>
    /// <param name="rate">The LFO frequency, Hz, finite.</param>
    /// <param name="sampleRate">The sample rate, Hz, finite and positive.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Vibrato(ReadOnlySpan<double> samples, double delay, double depth, double rate, double sampleRate) =>
        Vibrato(samples, delay, depth, rate, sampleRate, nameof(rate));

    // rateName: the caller's parameter for the rate (ADR 0849)
    private static double[] Vibrato(ReadOnlySpan<double> samples, double delay, double depth, double rate, double sampleRate, string rateName)
    {
        CheckVibrato(delay, depth);
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        return VibratoRead(samples, delay, depth, RingCarrier(samples.Length, rate, sampleRate, 0, rateName));
    }

    private static double[] VibratoRead(ReadOnlySpan<double> samples, double delay, double depth, double[] c)
    {
        var y = new double[samples.Length];
        for (int n = 0; n < samples.Length; n++)
        {
            double p = n - (delay + depth * c[n]);
            double fl = Math.Floor(p);
            double f = p - fl;
            long i = (long)fl;
            double lo = i >= 0 ? samples[(int)i] : 0, hi = i + 1 >= 0 && f > 0 ? samples[(int)(i + 1)] : 0;
            y[n] = lo * (1 - f) + hi * f;
        }
        return y;
    }

    /// <summary>Reads complex samples through a delay <c>delay + depth·cos((2π·rate)·(n/fs))</c>
    /// samples, linearly interpolated part by part, from rest (conventions: Vibrato;
    /// ADR 0271).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="delay">The centre delay, samples, finite and at least 0.</param>
    /// <param name="depth">The delay swing, samples, from 0 to <paramref name="delay"/>.</param>
    /// <param name="rate">The LFO frequency, Hz, finite.</param>
    /// <param name="sampleRate">The sample rate, Hz, finite and positive.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] Vibrato(ReadOnlySpan<Complex> samples, double delay, double depth, double rate, double sampleRate)
    {
        CheckVibrato(delay, depth);
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        foreach (Complex v in samples)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        return VibratoRead(samples, delay, depth, RingCarrier(samples.Length, rate, sampleRate, 0, nameof(rate)));
    }

    private static Complex[] VibratoRead(ReadOnlySpan<Complex> samples, double delay, double depth, double[] c)
    {
        var y = new Complex[samples.Length];
        for (int n = 0; n < samples.Length; n++)
        {
            double p = n - (delay + depth * c[n]);
            double fl = Math.Floor(p);
            double f = p - fl, u = 1 - f;
            long i = (long)fl;
            Complex lo = i >= 0 ? samples[(int)i] : Complex.Zero, hi = i + 1 >= 0 && f > 0 ? samples[(int)(i + 1)] : Complex.Zero;
            y[n] = new Complex(lo.Real * u + hi.Real * f, lo.Imaginary * u + hi.Imaginary * f);
        }
        return y;
    }

    private static void CheckVibrato(double delay, double depth)
    {
        if (!double.IsFinite(delay) || delay < 0)
            throw new ArgumentOutOfRangeException(nameof(delay), "delay must be at least 0");
        if (!double.IsFinite(depth) || depth < 0 || depth > delay)
            throw new ArgumentOutOfRangeException(nameof(depth), "depth must be from 0 to delay");
    }

    /// <summary>The vibrato on real samples mixed with the dry signal,
    /// <c>x·(1 − mix) + v·mix</c> (conventions: Flanger; ADR 0272).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="delay">The centre delay, samples, finite and at least 0.</param>
    /// <param name="depth">The delay swing, samples, from 0 to <paramref name="delay"/>.</param>
    /// <param name="rate">The LFO frequency, Hz, finite.</param>
    /// <param name="sampleRate">The sample rate, Hz, finite and positive.</param>
    /// <param name="mix">The wet share, 0 to 1.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Flanger(ReadOnlySpan<double> samples, double delay, double depth, double rate, double sampleRate, double mix)
    {
        CheckMix(mix);
        double[] v = Vibrato(samples, delay, depth, rate, sampleRate);
        var y = new double[samples.Length];
        for (int n = 0; n < samples.Length; n++)
            y[n] = samples[n] * (1 - mix) + v[n] * mix;
        return y;
    }

    /// <summary>The vibrato on complex samples mixed with the dry signal part by part,
    /// <c>x·(1 − mix) + v·mix</c> (conventions: Flanger; ADR 0272).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="delay">The centre delay, samples, finite and at least 0.</param>
    /// <param name="depth">The delay swing, samples, from 0 to <paramref name="delay"/>.</param>
    /// <param name="rate">The LFO frequency, Hz, finite.</param>
    /// <param name="sampleRate">The sample rate, Hz, finite and positive.</param>
    /// <param name="mix">The wet share, 0 to 1.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] Flanger(ReadOnlySpan<Complex> samples, double delay, double depth, double rate, double sampleRate, double mix)
    {
        CheckMix(mix);
        Complex[] v = Vibrato(samples, delay, depth, rate, sampleRate);
        double u = 1 - mix;
        var y = new Complex[samples.Length];
        for (int n = 0; n < samples.Length; n++)
        {
            Complex x = samples[n];
            y[n] = new Complex(x.Real * u + v[n].Real * mix, x.Imaginary * u + v[n].Imaginary * mix);
        }
        return y;
    }

    private static void CheckMix(double mix)
    {
        if (!double.IsFinite(mix) || mix < 0 || mix > 1)
            throw new ArgumentOutOfRangeException(nameof(mix), "mix must be in [0, 1]");
    }

    /// <summary>The mean of <paramref name="voices"/> vibratos on real samples with LFO phases
    /// <c>2πk/voices</c>, mixed with the dry signal (conventions: Chorus; ADR 0273).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="delay">The centre delay, samples, finite and at least 0.</param>
    /// <param name="depth">The delay swing, samples, from 0 to <paramref name="delay"/>.</param>
    /// <param name="rate">The LFO frequency, Hz, finite.</param>
    /// <param name="sampleRate">The sample rate, Hz, finite and positive.</param>
    /// <param name="voices">The number of delayed copies, at least 1.</param>
    /// <param name="mix">The wet share, 0 to 1.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Chorus(ReadOnlySpan<double> samples, double delay, double depth, double rate, double sampleRate, int voices, double mix)
    {
        CheckChorus(voices, mix);
        double[] wet = Vibrato(samples, delay, depth, rate, sampleRate);
        for (int k = 1; k < voices; k++)
        {
            double[] v = VibratoRead(samples, delay, depth, RingCarrier(samples.Length, rate, sampleRate, 2.0 * Math.PI * k / voices, nameof(rate)));
            for (int n = 0; n < wet.Length; n++)
                wet[n] += v[n];
        }
        var y = new double[samples.Length];
        for (int n = 0; n < samples.Length; n++)
            y[n] = samples[n] * (1 - mix) + wet[n] / voices * mix;
        return y;
    }

    /// <summary>The mean of <paramref name="voices"/> vibratos on complex samples with LFO
    /// phases <c>2πk/voices</c>, mixed with the dry signal part by part (conventions: Chorus;
    /// ADR 0273).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="delay">The centre delay, samples, finite and at least 0.</param>
    /// <param name="depth">The delay swing, samples, from 0 to <paramref name="delay"/>.</param>
    /// <param name="rate">The LFO frequency, Hz, finite.</param>
    /// <param name="sampleRate">The sample rate, Hz, finite and positive.</param>
    /// <param name="voices">The number of delayed copies, at least 1.</param>
    /// <param name="mix">The wet share, 0 to 1.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] Chorus(ReadOnlySpan<Complex> samples, double delay, double depth, double rate, double sampleRate, int voices, double mix)
    {
        CheckChorus(voices, mix);
        Complex[] wet = Vibrato(samples, delay, depth, rate, sampleRate);
        for (int k = 1; k < voices; k++)
        {
            Complex[] v = VibratoRead(samples, delay, depth, RingCarrier(samples.Length, rate, sampleRate, 2.0 * Math.PI * k / voices, nameof(rate)));
            for (int n = 0; n < wet.Length; n++)
                wet[n] = new Complex(wet[n].Real + v[n].Real, wet[n].Imaginary + v[n].Imaginary);
        }
        double u = 1 - mix;
        var y = new Complex[samples.Length];
        for (int n = 0; n < samples.Length; n++)
        {
            Complex x = samples[n];
            double wr = wet[n].Real / voices, wi = wet[n].Imaginary / voices;
            y[n] = new Complex(x.Real * u + wr * mix, x.Imaginary * u + wi * mix);
        }
        return y;
    }

    private static void CheckChorus(int voices, double mix)
    {
        if (voices < 1)
            throw new ArgumentOutOfRangeException(nameof(voices), "voices must be at least 1");
        CheckMix(mix);
    }

    /// <summary>A chain of first-order allpasses on real samples whose break frequency sweeps
    /// from <paramref name="low"/> to <paramref name="high"/>, mixed with the dry signal
    /// (conventions: Phaser; ADR 0274).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="stages">The number of first-order allpasses, at least 1.</param>
    /// <param name="low">The lowest break frequency, Hz, positive.</param>
    /// <param name="high">The highest break frequency, Hz, from <paramref name="low"/> to below
    /// half the sample rate.</param>
    /// <param name="rate">The LFO frequency, Hz, finite.</param>
    /// <param name="sampleRate">The sample rate, Hz, finite and positive.</param>
    /// <param name="mix">The wet share, 0 to 1.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Phaser(ReadOnlySpan<double> samples, int stages, double low, double high, double rate, double sampleRate, double mix)
    {
        double[] c = PhaserCoefficients(samples.Length, stages, low, high, rate, sampleRate, mix);
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        double[] wet = PhaserChain(samples.ToArray(), c, stages);
        var y = new double[samples.Length];
        for (int n = 0; n < samples.Length; n++)
            y[n] = samples[n] * (1 - mix) + wet[n] * mix;
        return y;
    }

    /// <summary>A chain of first-order allpasses on complex samples, part by part, whose break
    /// frequency sweeps from <paramref name="low"/> to <paramref name="high"/>, mixed with the
    /// dry signal (conventions: Phaser; ADR 0274).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="stages">The number of first-order allpasses, at least 1.</param>
    /// <param name="low">The lowest break frequency, Hz, positive.</param>
    /// <param name="high">The highest break frequency, Hz, from <paramref name="low"/> to below
    /// half the sample rate.</param>
    /// <param name="rate">The LFO frequency, Hz, finite.</param>
    /// <param name="sampleRate">The sample rate, Hz, finite and positive.</param>
    /// <param name="mix">The wet share, 0 to 1.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] Phaser(ReadOnlySpan<Complex> samples, int stages, double low, double high, double rate, double sampleRate, double mix)
    {
        double[] c = PhaserCoefficients(samples.Length, stages, low, high, rate, sampleRate, mix);
        var re = new double[samples.Length];
        var im = new double[samples.Length];
        for (int n = 0; n < samples.Length; n++)
        {
            if (!double.IsFinite(samples[n].Real) || !double.IsFinite(samples[n].Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
            re[n] = samples[n].Real;
            im[n] = samples[n].Imaginary;
        }
        double[] wr = PhaserChain(re, c, stages), wi = PhaserChain(im, c, stages);
        double u = 1 - mix;
        var y = new Complex[samples.Length];
        for (int n = 0; n < samples.Length; n++)
            y[n] = new Complex(re[n] * u + wr[n] * mix, im[n] * u + wi[n] * mix);
        return y;
    }

    private static double[] PhaserCoefficients(int samples, int stages, double low, double high, double rate, double sampleRate, double mix)
    {
        if (stages < 1)
            throw new ArgumentOutOfRangeException(nameof(stages), "stages must be at least 1");
        if (!double.IsFinite(sampleRate) || sampleRate <= 0)
            throw new ArgumentOutOfRangeException(nameof(sampleRate), "sampleRate must be positive");
        if (!double.IsFinite(low) || !double.IsFinite(high) || !(low > 0 && low <= high && high < sampleRate / 2))
            throw new ArgumentOutOfRangeException(nameof(high), "need 0 < low <= high < sampleRate / 2");
        if (!double.IsFinite(rate))
            throw new ArgumentOutOfRangeException(nameof(rate), "rate must be finite");
        CheckMix(mix);
        if (samples == 0)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        CheckLfoPhase(rate, sampleRate, samples, 0, nameof(rate));
        // Everything as a ratio to fs: n/fs overflows at a subnormal rate, 2πf and πfc near
        // 2^1023, and a subnormal fc keeps too few bits.
        double w = 2.0 * Math.PI * (rate / sampleRate);
        double nl = low / sampleRate, nh = high / sampleRate;
        var c = new double[samples];
        for (int n = 0; n < samples; n++)
        {
            double t = Math.Tan(Math.PI * (nl + (nh - nl) * ((1 - Math.Cos(w * n)) / 2)));
            c[n] = (t - 1) / (t + 1);
        }
        return c;
    }

    private static double[] PhaserChain(double[] v, double[] c, int stages)
    {
        for (int s = 0; s < stages; s++)
        {
            double x1 = 0, y1 = 0;
            var o = new double[v.Length];
            for (int n = 0; n < v.Length; n++)
            {
                o[n] = c[n] * v[n] + x1 - c[n] * y1;
                x1 = v[n];
                y1 = o[n];
            }
            v = o;
        }
        return v;
    }

    /// <summary>Trance gate: passes the first <paramref name="duty"/> of each 1/rate second
    /// cycle and mutes the rest (conventions: Slicer; ADR 0294).</summary>
    /// <param name="samples">Real, finite samples, at least one.</param>
    /// <param name="rate">The gate rate, Hz, finite and at least 0.</param>
    /// <param name="duty">The open fraction of each cycle, in [0, 1].</param>
    /// <param name="sampleRate">The sample rate, Hz, finite and positive.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Slicer(ReadOnlySpan<double> samples, double rate, double duty, double sampleRate)
    {
        if (!(rate >= 0 && double.IsFinite(rate)))
            throw new ArgumentOutOfRangeException(nameof(rate), "rate must be finite and at least 0");
        if (!(duty >= 0 && duty <= 1))
            throw new ArgumentOutOfRangeException(nameof(duty), "duty must be in [0, 1]");
        if (!(sampleRate > 0 && double.IsFinite(sampleRate)))
            throw new ArgumentOutOfRangeException(nameof(sampleRate), "sampleRate must be finite and positive");
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        double[] y = new double[samples.Length];
        double nu = rate % sampleRate / sampleRate; // the exact remainder first (ADR 0669)
        for (int n = 0; n < y.Length; n++)
        {
            double v = samples[n];
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
            double t = nu * n;
            y[n] = t - Math.Floor(t) < duty ? v : 0.0;
        }
        return y;
    }

    /// <summary>Slows the playback from sample <paramref name="start"/> to a halt over
    /// <paramref name="length"/> samples, read with linear interpolation, then silence
    /// (conventions: Tape stop; ADR 0296).</summary>
    /// <param name="samples">Real, finite samples, at least one.</param>
    /// <param name="start">The sample where the slowdown begins, at least 0.</param>
    /// <param name="length">The samples it takes to stop, at least 1.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] TapeStop(ReadOnlySpan<double> samples, int start, int length)
    {
        if (start < 0)
            throw new ArgumentOutOfRangeException(nameof(start), "start must be at least 0");
        if (length < 1)
            throw new ArgumentOutOfRangeException(nameof(length), "length must be at least 1");
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        double[] y = new double[samples.Length];
        for (int n = 0; n < y.Length; n++)
        {
            double k = (double)n - start;
            if (k < 1)
            {
                y[n] = samples[n];
            }
            else if (k < length)
            {
                double p = start + (k - k * (k + 1) / (2.0 * length));
                int i = (int)Math.Floor(p);
                double f = p - i;
                y[n] = samples[i] * (1 - f) + samples[i + 1] * f;
            }
        }
        return y;
    }

    /// <summary>Shifts the pitch by <paramref name="ratio"/> with two crossfaded taps whose
    /// delays ramp through a <paramref name="window"/>-sample line (conventions: Delay-line
    /// pitch shifter; ADR 0302).</summary>
    /// <param name="samples">Real, finite samples, at least one.</param>
    /// <param name="ratio">The pitch ratio, finite and positive.</param>
    /// <param name="window">The window in samples, finite and at least 1.</param>
    /// <returns>One output per sample.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] PitchShift(ReadOnlySpan<double> samples, double ratio, double window)
    {
        if (!(ratio > 0 && double.IsFinite(ratio)))
            throw new ArgumentOutOfRangeException(nameof(ratio), "ratio must be finite and positive");
        if (!(window >= 1 && double.IsFinite(window)))
            throw new ArgumentOutOfRangeException(nameof(window), "window must be finite and at least 1");
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        double[] y = new double[samples.Length];
        for (int n = 0; n < y.Length; n++)
        {
            double t = (1 - ratio) * (n / window);
            double phi = t - Math.Floor(t);
            double phiB = (phi + 0.5) - Math.Floor(phi + 0.5);
            double a = ReadLinear(samples, n - (window * phi));
            double b = ReadLinear(samples, n - (window * phiB));
            double sa = Math.Sin(Math.PI * phi), cb = Math.Cos(Math.PI * phi);
            y[n] = (sa * sa * a) + (cb * cb * b);
        }
        return y;
    }

    private static double ReadLinear(ReadOnlySpan<double> x, double p)
    {
        double fi = Math.Floor(p);
        double f = p - fi;
        long i = (long)fi;
        double lo = i >= 0 && i < x.Length ? x[(int)i] : 0.0;
        double hi = i + 1 >= 0 && i + 1 < x.Length ? x[(int)(i + 1)] : 0.0;
        return (lo * (1 - f)) + (hi * f);
    }
}
