using System.Numerics;

namespace SignalForge;

/// <summary>Channel impairments: AWGN, Middleton Class A and colored noise, bit channels, frequency
/// offset and drift, phase noise, static, time-varying and Doppler multipath, fractional and Farrow
/// delay, clock offset, drift and jitter, block and Doppler fading, I/Q imbalance, DC offset and
/// amplifier models. Definitions in docs/conventions.md (Channel).</summary>
public static class Channel
{
    // A generator from an integer seed, which is a count (conventions: Counts): new Random(−1)
    // would quietly be new Random(1).
    internal static Random Seeded(int seed)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(seed);
        return new Random(seed);
    }

    // A seed not checked yet: the int-seed overloads pass one down so that the seed is checked where
    // Python reads it, after the arguments the first draw needs (ADR 0988). It never draws.
    private sealed class PendingSeed(int seed) : Random
    {
        internal int Seed { get; } = seed;

        protected override double Sample() => throw new InvalidOperationException("the seed has not been checked");

        public override double NextDouble() => Sample();
    }

    // The generator to draw from: a pending seed checked and seeded, any other generator as it is.
    private static Random Ready(Random rng) => rng is PendingSeed p ? Seeded(p.Seed) : rng;

    /// <summary>
    /// Adds circular complex Gaussian noise of total variance P·sps / 10^(Es/N0 / 10), where P is
    /// <paramref name="signalPower"/> or, if null, the measured mean |x|².
    /// </summary>
    /// <param name="samples">Complex samples, at least one, all finite.</param>
    /// <param name="esN0Db">Es/N0 in dB, finite.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 1.</param>
    /// <param name="seed">Seed for the noise, at least 0; the stream differs from the Python one.</param>
    /// <param name="signalPower">Reference power per sample, positive and finite; null to measure it.</param>
    public static Complex[] Awgn(ReadOnlySpan<Complex> samples, double esN0Db, int samplesPerSymbol, int seed,
        double? signalPower = null) =>
        Awgn(samples, esN0Db, samplesPerSymbol, new PendingSeed(seed), signalPower);

    /// <summary>As <see cref="Awgn(ReadOnlySpan{Complex}, double, int, int, double?)"/>, drawing from
    /// <paramref name="rng"/>.</summary>
    /// <param name="samples">Complex samples, at least one, all finite.</param>
    /// <param name="esN0Db">Es/N0 in dB, finite.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 1.</param>
    /// <param name="rng">Source of the noise.</param>
    /// <param name="signalPower">Reference power per sample, positive and finite; null to measure it.</param>
    public static Complex[] Awgn(ReadOnlySpan<Complex> samples, double esN0Db, int samplesPerSymbol, Random rng,
        double? signalPower = null)
    {
        ArgumentNullException.ThrowIfNull(rng);
        if (samples.IsEmpty)
            throw new ArgumentException("awgn needs at least one sample", nameof(samples));
        if (!double.IsFinite(esN0Db))
            throw new ArgumentOutOfRangeException(nameof(esN0Db), esN0Db, "must be finite");
        ArgumentOutOfRangeException.ThrowIfLessThan(samplesPerSymbol, 1);
        double sum = 0;
        foreach (var x in samples)
        {
            if (!double.IsFinite(x.Real) || !double.IsFinite(x.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
            sum += x.Real * x.Real + x.Imaginary * x.Imaginary;
        }
        double p = Check.PositiveFinite(signalPower ?? sum / samples.Length, nameof(signalPower));
        rng = Ready(rng);
        double variance = p * samplesPerSymbol * Math.Pow(10, -esN0Db / 10);
        if (!double.IsFinite(variance))
            throw new ArgumentOutOfRangeException(nameof(esN0Db), esN0Db, "so low that the noise variance overflows");
        double sigma = Math.Sqrt(variance / 2);
        var y = new Complex[samples.Length];
        for (int i = 0; i < y.Length; i++)
        {
            // Box–Muller: one pair of uniforms gives one complex Gaussian sample.
            double r = Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble()));
            double phi = 2 * Math.PI * rng.NextDouble();
            y[i] = samples[i] + new Complex(sigma * r * Math.Cos(phi), sigma * r * Math.Sin(phi));
        }
        return y;
    }

    /// <summary>x[n]·e^{j(2π·Δf·n/fs + φ)}; a positive offset moves the spectrum up.</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="offsetHz">Frequency offset in Hz, finite.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="phase">Starting phase in radians, finite.</param>
    public static Complex[] FrequencyOffset(ReadOnlySpan<Complex> samples, double offsetHz, double sampleRate,
        double phase = 0)
    {
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        if (!double.IsFinite(offsetHz))
            throw new ArgumentOutOfRangeException(nameof(offsetHz), offsetHz, "must be finite");
        if (!double.IsFinite(phase))
            throw new ArgumentOutOfRangeException(nameof(phase), phase, "must be finite");
        // offset/fs first: 2π·offset can overflow, and n/fs does at a subnormal rate.
        var y = new Complex[samples.Length];
        double w = 2 * Math.PI * (offsetHz % sampleRate / sampleRate); // the exact remainder first (ADR 0667)
        for (int n = 0; n < y.Length; n++)
            y[n] = samples[n] * Complex.FromPolarCoordinates(1, w * n + phase);
        return y;
    }

    /// <summary>A frequency that starts at <paramref name="offsetHz"/> and rises by
    /// <paramref name="rateHzPerS"/> each second: x[n]·e^{j(2π(ν·n + h·n²) + φ)},
    /// ν = fmod(Δf, fs)/fs, h = fmod(rate/fs/fs/2, 1), the cycles reduced to the nearest whole one
    /// (conventions: Channel, Frequency drift; ADR 0930).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="offsetHz">Frequency at the first sample in Hz, finite.</param>
    /// <param name="rateHzPerS">Drift in Hz per second, finite, with rate/fs² finite.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="phase">Starting phase in radians, finite.</param>
    /// <returns>The drifted samples.</returns>
    public static Complex[] FrequencyDrift(ReadOnlySpan<Complex> samples, double offsetHz, double rateHzPerS,
        double sampleRate, double phase = 0)
    {
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        if (!double.IsFinite(offsetHz))
            throw new ArgumentOutOfRangeException(nameof(offsetHz), offsetHz, "must be finite");
        if (!double.IsFinite(phase))
            throw new ArgumentOutOfRangeException(nameof(phase), phase, "must be finite");
        if (!double.IsFinite(rateHzPerS))
            throw new ArgumentOutOfRangeException(nameof(rateHzPerS), rateHzPerS, "must be finite");
        double half = rateHzPerS / sampleRate / sampleRate / 2;
        if (!double.IsFinite(half))
            throw new ArgumentOutOfRangeException(nameof(rateHzPerS), rateHzPerS, "over the sample rate squared must be finite");
        double nu = offsetHz % sampleRate / sampleRate;
        // n² is a whole number, so only the fraction of h counts
        double h = half % 1;
        var y = new Complex[samples.Length];
        for (int i = 0; i < y.Length; i++)
        {
            // each product's whole cycles go exactly and its rounding error comes back, so the phase
            // is within about 2^-53 + n²·2^-105 cycles (ADR 0945)
            double n = i;
            double n2 = n * n;
            double p = h * n2;
            double q = nu * n;
            double t = p - Math.Round(p) + (q - Math.Round(q));
            t += Math.FusedMultiplyAdd(h, n2, -p) + Math.FusedMultiplyAdd(nu, n, -q)
                + (h * Math.FusedMultiplyAdd(n, n, -n2));
            y[i] = samples[i] * Complex.FromPolarCoordinates(1, (2 * Math.PI * (t - Math.Round(t))) + phase);
        }
        return y;
    }

    /// <summary>Wiener phase noise: x[n]·e^{jφ[n]}, φ[0] = 0, Gaussian increments of variance
    /// 2π·linewidth/fs (conventions: Channel, Phase noise).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="linewidthHz">Full 3 dB width of the Lorentzian line in Hz, finite, not negative.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="seed">Seed for the phase walk, at least 0; the stream differs from the Python one.</param>
    public static Complex[] PhaseNoise(ReadOnlySpan<Complex> samples, double linewidthHz, double sampleRate, int seed) =>
        PhaseNoise(samples, linewidthHz, sampleRate, new PendingSeed(seed));

    /// <summary>As <see cref="PhaseNoise(ReadOnlySpan{Complex}, double, double, int)"/>, drawing from
    /// <paramref name="rng"/>.</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="linewidthHz">Full 3 dB width of the Lorentzian line in Hz, finite, not negative.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="rng">Source of the phase walk.</param>
    public static Complex[] PhaseNoise(ReadOnlySpan<Complex> samples, double linewidthHz, double sampleRate, Random rng)
    {
        ArgumentNullException.ThrowIfNull(rng);
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        if (!(linewidthHz >= 0 && double.IsFinite(linewidthHz)))
            throw new ArgumentOutOfRangeException(nameof(linewidthHz), linewidthHz, "must be finite and not negative");
        double sigma = Math.Sqrt(2 * Math.PI * (linewidthHz / sampleRate)); // 2π·linewidth can overflow
        // A step past the doubles would make every phase NaN (ADR 0993).
        if (!double.IsFinite(sigma))
            throw new ArgumentException("linewidthHz/sampleRate is past the doubles", nameof(linewidthHz));
        rng = Ready(rng);
        var y = new Complex[samples.Length];
        double phi = 0;
        for (int n = 0; n < y.Length; n++)
        {
            if (n > 0)
            {
                // Box–Muller, the cosine branch: one pair of uniforms gives one Gaussian step.
                double r = Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble()));
                phi += sigma * r * Math.Cos(2 * Math.PI * rng.NextDouble());
            }
            y[n] = samples[n] * Complex.FromPolarCoordinates(1, phi);
        }
        return y;
    }

    /// <summary>I + j·g·(Q·cos φ + I·sin φ), g = 10^(gainDb/20): the error on the Q branch
    /// (conventions: Channel, IQ imbalance).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="gainDb">Q-branch gain relative to I in dB, finite.</param>
    /// <param name="phase">Q-branch phase error in radians, finite; positive advances Q.</param>
    public static Complex[] IqImbalance(ReadOnlySpan<Complex> samples, double gainDb, double phase)
    {
        double g = ImbalanceGain(gainDb, phase);
        double c = g * Math.Cos(phase), s = g * Math.Sin(phase);
        var y = new Complex[samples.Length];
        for (int n = 0; n < y.Length; n++)
            y[n] = new Complex(samples[n].Real, samples[n].Imaginary * c + samples[n].Real * s);
        return y;
    }

    /// <summary>Tone-to-image power ratio in dB of <see cref="IqImbalance"/> with these arguments;
    /// +∞ with no imbalance (conventions: Channel, Image rejection).</summary>
    /// <param name="gainDb">Q-branch gain relative to I in dB, finite.</param>
    /// <param name="phase">Q-branch phase error in radians, finite.</param>
    public static double IqImageRejectionDb(double gainDb, double phase)
    {
        ImbalanceGain(gainDb, phase);
        // (1 + g² ± 2g·cos) as (1 − h)² + 4h·cos² or sin² of phase/2, h = min(g, 1/g): the ratio is
        // the same for g and 1/g, and neither cancels nor overflows (ADR 0991).
        double h = Math.Pow(10, -Math.Abs(gainDb) / 20);
        double a = 1 - h, t = 2 * Math.Sqrt(h), half = phase / 2;
        double num = Norm(a, t * Math.Cos(half));
        // t·sin(phase/2) is √h·phase where phase/2 can round or reach 0 (ADR 1009).
        double den = Norm(a, Math.Abs(phase) < 1e-300 ? Math.Sqrt(h) * phase : t * Math.Sin(half));
        if (den == 0)
            return double.PositiveInfinity;
        // Near 0 dB from the exact difference num² − den² = 4h·cos(phase), which 1 − h can round away.
        double x = 4 * h * Math.Cos(phase) / den / den;
        if (Math.Abs(x) < 0.5)
            return 10 * Spectral.LogP1(x) / Math.Log(10);
        // num > 0: a = 0 only at h = 1, and cos(phase/2) is never 0 at a double.
        return 20 * (Math.Log10(num) - Math.Log10(den));
    }

    // √(u² + v²), scaled by the larger so that neither square underflows (ADR 0991).
    private static double Norm(double u, double v)
    {
        double m = Math.Max(Math.Abs(u), Math.Abs(v));
        if (m == 0)
            return 0;
        double p = u / m, q = v / m;
        return m * Math.Sqrt((p * p) + (q * q));
    }

    /// <summary>Saleh's travelling-wave tube model, A(r) = αa·r/(1 + βa·r²) and
    /// Φ(r) = αφ·r²/(1 + βφ·r²), on the complex envelope (conventions: Channel, Amplifier models; ADR 0114).</summary>
    /// <param name="samples">Complex envelope samples.</param>
    /// <param name="alphaA">Small-signal gain αa, positive and finite.</param>
    /// <param name="betaA">AM/AM knee βa, finite and not negative.</param>
    /// <param name="alphaPhi">AM/PM scale αφ in radians, finite.</param>
    /// <param name="betaPhi">AM/PM knee βφ, finite and not negative.</param>
    /// <exception cref="ArgumentOutOfRangeException">A parameter is out of range.</exception>
    public static Complex[] SalehAmplifier(ReadOnlySpan<Complex> samples, double alphaA, double betaA, double alphaPhi, double betaPhi)
    {
        // Each parameter in full, in the order of the parameters (ADR 0989).
        Check.PositiveFinite(alphaA, nameof(alphaA));
        if (!(betaA >= 0) || !double.IsFinite(betaA))
            throw new ArgumentOutOfRangeException(nameof(betaA), betaA, "must be finite and not negative");
        Check.Finite(alphaPhi, nameof(alphaPhi));
        if (!(betaPhi >= 0) || !double.IsFinite(betaPhi))
            throw new ArgumentOutOfRangeException(nameof(betaPhi), betaPhi, "must be finite and not negative");
        var y = new Complex[samples.Length];
        for (int n = 0; n < y.Length; n++)
        {
            Complex x = samples[n];
            double r = Complex.Abs(x);
            // (β·r)·r, not β·r²: a square past the doubles overflows only with its product (ADR 0992).
            double d = betaA > 0 ? 1 + (betaA * r * r) : 1;
            double num = alphaPhi * r * r;
            double e = 1 + (betaPhi * r * r);
            Complex a = x * (alphaA / d);
            double phi = num / e;
            // A non-finite sample comes out NaN here too: its unit phasor or its phase is NaN.
            bool farA = !double.IsFinite(d);
            bool farP = !(double.IsFinite(num) && double.IsFinite(e));
            if (farA || farP)
            {
                // Past the doubles A(r) = αa/(βa·r) and Φ(r) = αφ/(r⁻² + βφ), from h = |x|/2, which
                // is finite where |x| need not be.
                double xr = x.Real * 0.5, xi = x.Imaginary * 0.5;
                double h = Complex.Abs(new Complex(xr, xi));
                double s = 0.5 / h;
                if (farA)
                {
                    double q = alphaA / betaA;
                    double amp = (double.IsFinite(q) ? q / h : alphaA / h / betaA) * 0.5;
                    a = new Complex(xr / h, xi / h) * amp;
                }
                if (farP)
                    phi = alphaPhi == 0 ? alphaPhi : alphaPhi / ((s * s) + betaPhi);
            }
            y[n] = a * new Complex(Math.Cos(phi), Math.Sin(phi));
        }
        return y;
    }

    /// <summary>Rapp's solid-state model, A(r) = g·r/(1 + (g·r/Asat)^(2p))^(1/(2p)) with no phase shift,
    /// on the complex envelope (conventions: Channel, Amplifier models; ADR 0114).</summary>
    /// <param name="samples">Complex envelope samples.</param>
    /// <param name="gain">Small-signal gain g, positive and finite.</param>
    /// <param name="saturation">Saturated output amplitude Asat, positive and finite.</param>
    /// <param name="smoothness">Knee smoothness p, positive and finite.</param>
    /// <exception cref="ArgumentOutOfRangeException">A parameter is out of range.</exception>
    public static Complex[] RappAmplifier(ReadOnlySpan<Complex> samples, double gain, double saturation, double smoothness)
    {
        Check.PositiveFinite(gain, nameof(gain));
        Check.PositiveFinite(saturation, nameof(saturation));
        Check.PositiveFinite(smoothness, nameof(smoothness));
        var y = new Complex[samples.Length];
        for (int n = 0; n < y.Length; n++)
        {
            double r = Complex.Abs(samples[n]);
            double u = gain * r / saturation;
            y[n] = u <= 1
                ? samples[n] * (gain / Math.Pow(1 + Math.Pow(u, 2 * smoothness), 1 / (2 * smoothness)))
                : samples[n] / r * (saturation / Math.Pow(1 + Math.Pow(u, -2 * smoothness), 1 / (2 * smoothness)));
        }
        return y;
    }

    /// <summary>Rapp's model with AM/PM, Φ(r) = a·r^q/(1 + (r/b)^q) radians, on the complex envelope
    /// (conventions: Channel, Amplifier models, Modified Rapp; ADR 0795).</summary>
    /// <param name="samples">Complex envelope samples.</param>
    /// <param name="gain">Small-signal gain g, positive and finite.</param>
    /// <param name="saturation">Saturated output amplitude Asat, positive and finite.</param>
    /// <param name="smoothness">Knee smoothness p, positive and finite.</param>
    /// <param name="phaseScale">AM/PM scale a in radians, finite; published sets give it in degrees.</param>
    /// <param name="phaseSaturation">AM/PM saturation b, the input amplitude where the phase is half its limit a·b^q, positive and finite.</param>
    /// <param name="phasePower">AM/PM power q, positive and finite.</param>
    /// <exception cref="ArgumentOutOfRangeException">A parameter is out of range.</exception>
    public static Complex[] ModifiedRappAmplifier(ReadOnlySpan<Complex> samples, double gain, double saturation, double smoothness,
        double phaseScale, double phaseSaturation, double phasePower)
    {
        Check.Finite(phaseScale, nameof(phaseScale));
        Check.PositiveFinite(phaseSaturation, nameof(phaseSaturation));
        Check.PositiveFinite(phasePower, nameof(phasePower));
        Complex[] y = RappAmplifier(samples, gain, saturation, smoothness);
        if (phaseScale == 0) // no AM/PM: Rapp exactly, even where r^q or b^q is past the doubles
            return y;
        for (int n = 0; n < y.Length; n++)
        {
            double r = Complex.Abs(samples[n]);
            double v = r / phaseSaturation;
            double phi = v <= 1
                ? phaseScale * Math.Pow(r, phasePower) / (1 + Math.Pow(v, phasePower))
                : phaseScale * Math.Pow(phaseSaturation, phasePower) / (1 + Math.Pow(v, -phasePower));
            if (!double.IsFinite(phi)) // r^q or b^q past the doubles: its quarter powers into a in turn
            {
                bool low = v <= 1;
                double p = Math.Pow(low ? r : phaseSaturation, phasePower / 4);
                phi = phaseScale * p * p * p * p / (1 + Math.Pow(v, low ? phasePower : -phasePower));
            }
            y[n] *= new Complex(Math.Cos(phi), Math.Sin(phi));
        }
        return y;
    }

    /// <summary>Ghorbani's solid-state model, A(r) = x1·r^x2/(1 + x3·r^x2) + x4·r and
    /// Φ(r) = y1·r^y2/(1 + y3·r^y2) + y4·r, on the complex envelope (conventions: Channel, Amplifier models; ADR 0646).</summary>
    /// <param name="samples">Complex envelope samples.</param>
    /// <param name="x1">AM/AM scale, positive and finite.</param>
    /// <param name="x2">AM/AM power, positive and finite.</param>
    /// <param name="x3">AM/AM knee, finite and not negative.</param>
    /// <param name="x4">AM/AM linear term, finite.</param>
    /// <param name="y1">AM/PM scale in radians, finite.</param>
    /// <param name="y2">AM/PM power, positive and finite.</param>
    /// <param name="y3">AM/PM knee, finite and not negative.</param>
    /// <param name="y4">AM/PM linear term in radians, finite.</param>
    /// <exception cref="ArgumentOutOfRangeException">A parameter is out of range.</exception>
    public static Complex[] GhorbaniAmplifier(ReadOnlySpan<Complex> samples, double x1, double x2, double x3, double x4,
        double y1, double y2, double y3, double y4)
    {
        // Each parameter in full, in the order of the parameters (ADR 0989).
        Check.PositiveFinite(x1, nameof(x1));
        Check.PositiveFinite(x2, nameof(x2));
        if (!(x3 >= 0) || !double.IsFinite(x3))
            throw new ArgumentOutOfRangeException(nameof(x3), x3, "must be finite and not negative");
        Check.Finite(x4, nameof(x4));
        Check.Finite(y1, nameof(y1));
        Check.PositiveFinite(y2, nameof(y2));
        if (!(y3 >= 0) || !double.IsFinite(y3))
            throw new ArgumentOutOfRangeException(nameof(y3), y3, "must be finite and not negative");
        Check.Finite(y4, nameof(y4));
        var y = new Complex[samples.Length];
        for (int n = 0; n < y.Length; n++)
        {
            double r = Complex.Abs(samples[n]);
            if (r == 0)
                continue;
            double amp = Saturating(r, x1, x2, x3) + (x4 * r);
            double phi = Saturating(r, y1, y2, y3) + (y4 * r);
            y[n] = samples[n] / r * amp * new Complex(Math.Cos(phi), Math.Sin(phi));
        }
        return y;
    }

    /// <summary>scale·r^power/(1 + knee·r^power), as scale/(r^−power + knee) above r = 1 so a large
    /// drive reads the limit scale/knee instead of ∞/∞.</summary>
    private static double Saturating(double r, double scale, double power, double knee)
    {
        if (r > 1)
            return scale / (Math.Pow(r, -power) + knee);
        double t = Math.Pow(r, power);
        return scale * t / (1 + (knee * t));
    }

    /// <summary>Kim and Konstantinou's memory polynomial, y[n] = Σ_q Σ_k a[k][q]·x[n−q]·|x[n−q]|^k, with
    /// x zero before the record (conventions: Channel, Amplifier models; ADR 0647).</summary>
    /// <param name="samples">Complex envelope samples.</param>
    /// <param name="coefficients">Row k holds order k + 1, column q delay q: at least one row, rows of
    /// the same length (at least 1), every coefficient finite.</param>
    /// <exception cref="ArgumentNullException"><paramref name="coefficients"/> or a row is null.</exception>
    /// <exception cref="ArgumentException">The table is empty, ragged or not finite.</exception>
    public static Complex[] MemoryPolynomial(ReadOnlySpan<Complex> samples, Complex[][] coefficients)
    {
        CheckTable(coefficients, nameof(coefficients));
        int delays = coefficients[0].Length;
        (Complex[] u, double[] s, int[] ex) = Scaled(samples);
        var y = new Complex[samples.Length];
        for (int n = 0; n < y.Length; n++)
        {
            Complex acc = Complex.Zero;
            for (int q = 0; q < delays && q <= n; q++) // delay q outer, order k inner, as specified
            {
                Complex v = u[n - q];
                double r = s[n - q], g = 1;
                for (int k = 0; k < coefficients.Length; k++)
                {
                    acc += ScaleB(coefficients[k][q] * v * g, (k + 1) * ex[n - q]);
                    g *= r;
                }
            }
            y[n] = acc;
        }
        return y;
    }

    /// <summary>x = u·2^e with |u| in [½, 1), exactly; e = 0 where |x| is 0, infinite or NaN. Products of u and |u|
    /// cannot leave the doubles before e is put back (ADR 0800).</summary>
    private static (Complex[] Mantissa, double[] Modulus, int[] Exponent) Scaled(ReadOnlySpan<Complex> x)
    {
        var u = new Complex[x.Length];
        var s = new double[x.Length];
        var ex = new int[x.Length];
        for (int i = 0; i < x.Length; i++)
        {
            double r = Complex.Abs(x[i]);
            int e = r == 0 || !double.IsFinite(r) ? 0 : Math.ILogB(r) + 1;
            (u[i], s[i], ex[i]) = (ScaleB(x[i], -e), Math.ScaleB(r, -e), e);
        }
        return (u, s, ex);
    }

    /// <summary>The <paramref name="orders"/> × <paramref name="delays"/> memory polynomial table (row k order
    /// k + 1, column q delay q) minimizing Σ_n |output[n] − MemoryPolynomial(samples, a)[n]|² over every sample, the
    /// model's cold start included, by Householder QR (conventions: Channel, Amplifier models, Memory polynomial
    /// fit; ADR 0797).</summary>
    /// <param name="samples">The model's input, finite.</param>
    /// <param name="output">The output to fit, finite, as long as <paramref name="samples"/>.</param>
    /// <param name="orders">The number of orders, at least 1.</param>
    /// <param name="delays">The number of delays, at least 1; orders·delays at most the number of samples.</param>
    /// <exception cref="ArgumentException">The lengths differ, a value is not finite, there are too few samples,
    /// or the samples do not determine the table.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="orders"/> or <paramref name="delays"/> is
    /// less than 1.</exception>
    public static Complex[][] MemoryPolynomialFit(ReadOnlySpan<Complex> samples, ReadOnlySpan<Complex> output, int orders,
        int delays)
    {
        if (output.Length != samples.Length)
            throw new ArgumentException("output must have the same length as samples", nameof(output));
        ArgumentOutOfRangeException.ThrowIfLessThan(orders, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(delays, 1);
        int n = samples.Length;
        if ((long)orders * delays > n)
            throw new ArgumentException("there must be at least orders * delays samples", nameof(samples));
        var b = new Complex[n];
        for (int i = 0; i < n; i++)
        {
            if (!double.IsFinite(samples[i].Real) || !double.IsFinite(samples[i].Imaginary))
                throw new ArgumentException("samples and output must be finite", nameof(samples));
            if (!double.IsFinite(output[i].Real) || !double.IsFinite(output[i].Imaginary))
                throw new ArgumentException("samples and output must be finite", nameof(output));
            b[i] = output[i];
        }
        // x = u·2^s exactly with |u| < 1/√2, so no power of u overflows (ADR 0802)
        double big = 0;
        foreach (Complex v in samples)
            big = Math.Max(big, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        int s = (big > 0 ? Math.ILogB(big) : 0) + 2;
        var basis = new Complex[n, orders * delays];
        for (int q = 0; q < delays; q++) // delay q outer, order inner, as the model sums
        {
            for (int i = q; i < n; i++)
            {
                Complex v = ScaleB(samples[i - q], -s);
                double r = Complex.Abs(v), g = 1;
                for (int k = 0; k < orders; k++)
                {
                    basis[i, (q * orders) + k] = v * g;
                    g *= r;
                }
            }
        }
        // Each column and the output divided by 2^e, e the exponent of its largest part: exact.
        var shift = new int[orders * delays];
        for (int j = 0; j < shift.Length; j++)
        {
            double top = 0;
            for (int i = 0; i < n; i++)
                top = Math.Max(top, Math.Max(Math.Abs(basis[i, j].Real), Math.Abs(basis[i, j].Imaginary)));
            shift[j] = top > 0 ? Math.ILogB(top) : 0;
            for (int i = 0; i < n; i++)
                basis[i, j] = ScaleB(basis[i, j], -shift[j]);
        }
        double most = 0;
        foreach (Complex v in b)
            most = Math.Max(most, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        int e = most > 0 ? Math.ILogB(most) : 0;
        for (int i = 0; i < n; i++)
            b[i] = ScaleB(b[i], -e);
        // Rank deficient, as a constant envelope is, when a diagonal entry of R is at most 2^-40 of the largest.
        Complex[] a = Spectral.LeastSquares(basis, b, Math.ScaleB(1.0, -40))
            ?? throw new ArgumentException("the samples do not determine the coefficients", nameof(samples));
        // column q·orders + k is x·|x|^k = 2^(s·(k+1))·u·|u|^k; the exponent fits an int for any basis that fits in memory
        for (int j = 0; j < a.Length; j++)
            a[j] = ScaleB(a[j], e - shift[j] - (s * ((j % orders) + 1)));
        var table = new Complex[orders][];
        for (int k = 0; k < orders; k++)
        {
            table[k] = new Complex[delays];
            for (int q = 0; q < delays; q++)
                table[k][q] = a[(q * orders) + k];
        }
        return table;
    }

    private static Complex ScaleB(Complex v, int e) => new(Math.ScaleB(v.Real, e), Math.ScaleB(v.Imaginary, e));

    /// <summary>Morgan's generalized memory polynomial: the memory polynomial of
    /// <paramref name="aligned"/> plus b[k][q][m]·x[n−q]·|x[n−q−m−1]|^(k+1) for each lagging coefficient
    /// and c[k][q][m]·x[n−q]·|x[n−q+m+1]|^(k+1) for each leading one, with x zero outside the record
    /// (conventions: Channel, Amplifier models; ADR 0796).</summary>
    /// <param name="samples">Complex envelope samples.</param>
    /// <param name="aligned">The memory polynomial's table: row k order k + 1, column q delay q.</param>
    /// <param name="lagging">Null, or b[k][q][m]: power k + 1, delay q, the envelope m + 1 samples
    /// earlier; every axis at least 1 and every coefficient finite.</param>
    /// <param name="leading">Null, or c[k][q][m]: power k + 1, delay q, the envelope m + 1 samples
    /// later; every axis at least 1 and every coefficient finite.</param>
    /// <exception cref="ArgumentNullException"><paramref name="aligned"/>, a row or a plane is null.</exception>
    /// <exception cref="ArgumentException">A table is empty, ragged or not finite.</exception>
    public static Complex[] GeneralizedMemoryPolynomial(ReadOnlySpan<Complex> samples, Complex[][] aligned,
        Complex[][][]? lagging = null, Complex[][][]? leading = null)
    {
        CheckTable(aligned, nameof(aligned));
        CheckCube(lagging, nameof(lagging));
        CheckCube(leading, nameof(leading));
        Complex[] y = MemoryPolynomial(samples, aligned);
        int length = samples.Length;
        (Complex[] u, double[] s, int[] ex) = Scaled(samples);
        foreach ((Complex[][][]? b, int sign) in new[] { (lagging, 1), (leading, -1) })
        {
            if (b is null)
                continue;
            for (int n = 0; n < length; n++)
            {
                Complex acc = y[n];
                for (int q = 0; q < b[0].Length && q <= n; q++) // delay q, shift m, order k, as specified
                {
                    Complex v = u[n - q];
                    for (int m = 0; m < b[0][0].Length; m++)
                    {
                        int j = n - q - (sign * (m + 1));
                        bool inside = j >= 0 && j < length;
                        double e = inside ? s[j] : 0, g = e;
                        int ee = inside ? ex[j] : 0;
                        for (int k = 0; k < b.Length; k++)
                        {
                            acc += ScaleB(b[k][q][m] * v * g, ex[n - q] + ((k + 1) * ee));
                            g *= e;
                        }
                    }
                }
                y[n] = acc;
            }
        }
        return y;
    }

    private static void CheckTable(Complex[][] table, string name)
    {
        ArgumentNullException.ThrowIfNull(table, name);
        if (table.Length == 0)
            throw new ArgumentException("must have at least one row", name);
        foreach (Complex[] row in table)
        {
            if (row is null)
                throw new ArgumentNullException(name, "a row is null");
            if (row.Length == 0 || row.Length != table[0].Length)
                throw new ArgumentException("rows must have the same length, at least 1", name);
            foreach (Complex c in row)
            {
                if (!double.IsFinite(c.Real) || !double.IsFinite(c.Imaginary))
                    throw new ArgumentException($"{name} must be finite", name);
            }
        }
    }

    private static void CheckCube(Complex[][][]? cube, string name)
    {
        if (cube is null)
            return;
        if (cube.Length == 0)
            throw new ArgumentException("must have at least one plane", name);
        foreach (Complex[][] plane in cube)
        {
            CheckTable(plane, name); // a null plane is null there
            if (plane.Length != cube[0].Length || plane[0].Length != cube[0][0].Length)
                throw new ArgumentException("planes must have the same shape", name);
        }
    }

    /// <summary>samples + offset (conventions: Channel, DC offset).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="offset">The constant added, finite in both parts.</param>
    public static Complex[] DcOffset(ReadOnlySpan<Complex> samples, Complex offset)
    {
        if (!double.IsFinite(offset.Real) || !double.IsFinite(offset.Imaginary))
            throw new ArgumentOutOfRangeException(nameof(offset), offset, "must be finite");
        var y = new Complex[samples.Length];
        for (int n = 0; n < y.Length; n++)
            y[n] = samples[n] + offset;
        return y;
    }

    /// <summary>Static tapped delay line: y[n] = Σᵢ gains[i]·x[n − delays[i]], as long as the input
    /// (conventions: Channel, Multipath).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="delays">Path delays in samples, each not negative.</param>
    /// <param name="gains">Path gains, finite, as many as <paramref name="delays"/>.</param>
    public static Complex[] Multipath(ReadOnlySpan<Complex> samples, ReadOnlySpan<int> delays, ReadOnlySpan<Complex> gains)
    {
        if (delays.Length == 0 || delays.Length != gains.Length)
            throw new ArgumentException("delays and gains must have equal non-zero length", nameof(gains));
        // Every delay before every gain, as in Python (ADR 0990).
        foreach (int d in delays)
            if (d < 0)
                throw new ArgumentOutOfRangeException(nameof(delays), d, "must not be negative");
        foreach (Complex g in gains)
            if (!double.IsFinite(g.Real) || !double.IsFinite(g.Imaginary))
                throw new ArgumentOutOfRangeException(nameof(gains), g, "must be finite");
        var y = new Complex[samples.Length];
        for (int i = 0; i < delays.Length; i++)
            for (int n = delays[i]; n < y.Length; n++)
                y[n] += gains[i] * samples[n - delays[i]];
        return y;
    }

    /// <summary>Flat block fading: each block of <paramref name="blockLength"/> samples times one
    /// Rician gain of unit mean power, K = 0 for Rayleigh (conventions: Channel, Block fading).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="kFactor">Rician K factor, not negative; infinity means no fading.</param>
    /// <param name="blockLength">Samples per gain, at least 1; the last block may be short.</param>
    /// <param name="seed">Seed for the gains, at least 0.</param>
    public static Complex[] RicianFading(ReadOnlySpan<Complex> samples, double kFactor, int blockLength, int seed) =>
        RicianFading(samples, kFactor, blockLength, new PendingSeed(seed));

    /// <summary>As <see cref="RicianFading(ReadOnlySpan{Complex}, double, int, int)"/>, drawing from
    /// <paramref name="rng"/>.</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="kFactor">Rician K factor, not negative; infinity means no fading.</param>
    /// <param name="blockLength">Samples per gain, at least 1; the last block may be short.</param>
    /// <param name="rng">Source of the gains.</param>
    public static Complex[] RicianFading(ReadOnlySpan<Complex> samples, double kFactor, int blockLength, Random rng)
    {
        ArgumentNullException.ThrowIfNull(rng);
        if (!(kFactor >= 0))
            throw new ArgumentOutOfRangeException(nameof(kFactor), kFactor, "must not be negative or NaN");
        ArgumentOutOfRangeException.ThrowIfLessThan(blockLength, 1);
        rng = Ready(rng);
        if (double.IsPositiveInfinity(kFactor))
            return samples.ToArray();
        double los = Math.Sqrt(kFactor / (kFactor + 1)), spread = Math.Sqrt(1 / (kFactor + 1) / 2);
        var y = new Complex[samples.Length];
        Complex g = Complex.Zero;
        for (int n = 0; n < y.Length; n++)
        {
            if (n % blockLength == 0)
            {
                double a = Gaussian(rng), b = Gaussian(rng);
                g = new Complex(los + spread * a, spread * b);
            }
            y[n] = g * samples[n];
        }
        return y;
    }

    /// <summary>Flat fading from a sum of sinusoids: x[n]·g[n],
    /// g[n] = M^(−1/2) Σₘ e^{j(2π·ν·cos(aₘ)·n + pₘ)}, ν = fd/fs, the cycles reduced to the nearest
    /// whole one (conventions: Channel, Doppler fading; ADR 0931).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="dopplerHz">Maximum Doppler shift in Hz, finite, not negative.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="angles">Arrival angle of each sinusoid in radians, at least one, finite.</param>
    /// <param name="phases">Phase of each sinusoid in radians, as many as the angles, finite.</param>
    /// <returns>The faded samples.</returns>
    public static Complex[] SinusoidFading(ReadOnlySpan<Complex> samples, double dopplerHz, double sampleRate,
        ReadOnlySpan<double> angles, ReadOnlySpan<double> phases)
    {
        if (angles.Length < 1)
            throw new ArgumentException("needs at least 1", nameof(angles));
        if (phases.Length != angles.Length)
            throw new ArgumentException("must be as many as the angles", nameof(phases));
        foreach (double v in angles)
            if (!double.IsFinite(v))
                throw new ArgumentOutOfRangeException(nameof(angles), v, "must be finite");
        foreach (double v in phases)
            if (!double.IsFinite(v))
                throw new ArgumentOutOfRangeException(nameof(phases), v, "must be finite");
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        if (!(dopplerHz >= 0 && double.IsFinite(dopplerHz)))
            throw new ArgumentOutOfRangeException(nameof(dopplerHz), dopplerHz, "must be finite and not negative");
        double nu = dopplerHz / sampleRate;
        if (!double.IsFinite(nu))
            throw new ArgumentOutOfRangeException(nameof(dopplerHz), dopplerHz, "over the sample rate must be finite");
        var f = new double[angles.Length];
        for (int m = 0; m < f.Length; m++)
            f[m] = nu * Math.Cos(angles[m]);
        double scale = 1 / Math.Sqrt(angles.Length);
        var y = new Complex[samples.Length];
        for (int i = 0; i < y.Length; i++)
        {
            double n = i;
            Complex g = Complex.Zero;
            for (int m = 0; m < f.Length; m++)
            {
                double c = f[m] * n;
                g += Complex.FromPolarCoordinates(1, (2 * Math.PI * (c - Math.Round(c))) + phases[m]);
            }
            y[i] = samples[i] * (scale * g);
        }
        return y;
    }

    /// <summary>Rayleigh fading with the Clarke spectrum: <see cref="SinusoidFading"/> with
    /// M = <paramref name="numSinusoids"/> angles (2π·m + θ)/M, m = 1..M, and phases, θ and then the
    /// phases drawn uniform on [−π, π); the gain's autocorrelation is J0(2π·fd·k/fs) (conventions:
    /// Channel, Doppler fading; ADR 0931).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="dopplerHz">Maximum Doppler shift in Hz, finite, not negative.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="seed">Seed for the draws, at least 0; the stream differs from the Python one.</param>
    /// <param name="numSinusoids">Number of sinusoids M, at least 1.</param>
    /// <returns>The faded samples.</returns>
    public static Complex[] DopplerFading(ReadOnlySpan<Complex> samples, double dopplerHz, double sampleRate, int seed,
        int numSinusoids = 16) =>
        DopplerFading(samples, dopplerHz, sampleRate, new PendingSeed(seed), numSinusoids);

    /// <summary>As <see cref="DopplerFading(ReadOnlySpan{Complex}, double, double, int, int)"/>, drawing
    /// from <paramref name="rng"/>.</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="dopplerHz">Maximum Doppler shift in Hz, finite, not negative.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="rng">Source of the draws.</param>
    /// <param name="numSinusoids">Number of sinusoids M, at least 1.</param>
    /// <returns>The faded samples.</returns>
    public static Complex[] DopplerFading(ReadOnlySpan<Complex> samples, double dopplerHz, double sampleRate, Random rng,
        int numSinusoids = 16)
    {
        ArgumentNullException.ThrowIfNull(rng);
        CheckSinusoids(numSinusoids);
        rng = Ready(rng);
        double theta = Math.PI * ((2 * rng.NextDouble()) - 1);
        var phases = new double[numSinusoids];
        for (int m = 0; m < numSinusoids; m++)
            phases[m] = Math.PI * ((2 * rng.NextDouble()) - 1);
        var angles = new double[numSinusoids];
        for (int m = 0; m < numSinusoids; m++)
            angles[m] = ((2 * Math.PI * (m + 1)) + theta) / numSinusoids;
        return SinusoidFading(samples, dopplerHz, sampleRate, angles, phases);
    }

    /// <summary>The largest number of sinusoids the Doppler models take, 2^20: a Clarke model takes tens, and
    /// the cap keeps a slip such as 10^9 from allocating gigabytes (ADR 0947).</summary>
    public const int MaxSinusoids = 1 << 20;

    private static void CheckSinusoids(int numSinusoids)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(numSinusoids, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(numSinusoids, MaxSinusoids);
    }

    /// <summary>Rician fading with the Clarke spectrum: √(K/(K+1)) times the line of sight, one
    /// sinusoid at <paramref name="losAngle"/> and phase 0, plus √(1/(K+1)) times
    /// <see cref="DopplerFading(ReadOnlySpan{Complex}, double, double, Random, int)"/>; K = ∞ is the
    /// line of sight alone and draws nothing (conventions: Channel, Doppler fading; ADR 0932).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="dopplerHz">Maximum Doppler shift in Hz, finite, not negative.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="kFactor">Rician K factor, not negative; infinity means the line of sight alone.</param>
    /// <param name="seed">Seed for the draws, at least 0; the stream differs from the Python one.</param>
    /// <param name="losAngle">Arrival angle of the line of sight in radians, finite.</param>
    /// <param name="numSinusoids">Number of scatter sinusoids M, at least 1.</param>
    /// <returns>The faded samples.</returns>
    public static Complex[] RicianDopplerFading(ReadOnlySpan<Complex> samples, double dopplerHz, double sampleRate,
        double kFactor, int seed, double losAngle = 0, int numSinusoids = 16) =>
        RicianDopplerFading(samples, dopplerHz, sampleRate, kFactor, new PendingSeed(seed), losAngle, numSinusoids);

    /// <summary>As <see cref="RicianDopplerFading(ReadOnlySpan{Complex}, double, double, double, int, double, int)"/>,
    /// drawing from <paramref name="rng"/>.</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="dopplerHz">Maximum Doppler shift in Hz, finite, not negative.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="kFactor">Rician K factor, not negative; infinity means the line of sight alone.</param>
    /// <param name="rng">Source of the draws.</param>
    /// <param name="losAngle">Arrival angle of the line of sight in radians, finite.</param>
    /// <param name="numSinusoids">Number of scatter sinusoids M, at least 1.</param>
    /// <returns>The faded samples.</returns>
    public static Complex[] RicianDopplerFading(ReadOnlySpan<Complex> samples, double dopplerHz, double sampleRate,
        double kFactor, Random rng, double losAngle = 0, int numSinusoids = 16)
    {
        ArgumentNullException.ThrowIfNull(rng);
        if (!(kFactor >= 0))
            throw new ArgumentOutOfRangeException(nameof(kFactor), kFactor, "must not be negative or NaN");
        if (!double.IsFinite(losAngle))
            throw new ArgumentOutOfRangeException(nameof(losAngle), losAngle, "must be finite");
        CheckSinusoids(numSinusoids);
        rng = Ready(rng);
        Complex[] y = SinusoidFading(samples, dopplerHz, sampleRate, [losAngle], [0.0]);
        if (double.IsPositiveInfinity(kFactor))
            return y;
        Complex[] scatter = DopplerFading(samples, dopplerHz, sampleRate, rng, numSinusoids);
        double los = Math.Sqrt(kFactor / (kFactor + 1)), spread = Math.Sqrt(1 / (kFactor + 1));
        for (int n = 0; n < y.Length; n++)
            y[n] = (los * y[n]) + (spread * scatter[n]);
        return y;
    }

    /// <summary>Time-varying tapped delay line: y[n] = Σᵢ gains[i][n]·x[n − delays[i]], one row of
    /// gains per path, each as long as the samples, the gain taken at the output sample
    /// (conventions: Channel, Multipath; ADR 0933).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="delays">Path delays in samples, at least one, each not negative.</param>
    /// <param name="gains">One row of finite gains per delay, each as long as <paramref name="samples"/>.</param>
    /// <returns>The output, as long as the input.</returns>
    public static Complex[] TimeVaryingMultipath(ReadOnlySpan<Complex> samples, ReadOnlySpan<int> delays, Complex[][] gains)
    {
        ArgumentNullException.ThrowIfNull(gains);
        CheckPathDelays(delays);
        if (gains.Length != delays.Length)
            throw new ArgumentException("must have one row per delay", nameof(gains));
        foreach (Complex[] row in gains)
        {
            if (row is null || row.Length != samples.Length)
                throw new ArgumentException("each row must be as long as the samples", nameof(gains));
            foreach (Complex g in row)
                if (!double.IsFinite(g.Real) || !double.IsFinite(g.Imaginary))
                    throw new ArgumentOutOfRangeException(nameof(gains), g, "must be finite");
        }
        var y = new Complex[samples.Length];
        for (int i = 0; i < delays.Length; i++)
            for (int n = delays[i]; n < y.Length; n++)
                y[n] += gains[i][n] * samples[n - delays[i]];
        return y;
    }

    private static void CheckPathDelays(ReadOnlySpan<int> delays)
    {
        if (delays.Length == 0)
            throw new ArgumentException("needs at least one path", nameof(delays));
        foreach (int d in delays)
            ArgumentOutOfRangeException.ThrowIfNegative(d, nameof(delays));
    }

    /// <summary>Frequency-selective fading: <see cref="TimeVaryingMultipath"/> with path i's gains
    /// √powers[i] times a <see cref="DopplerFading(ReadOnlySpan{Complex}, double, double, Random, int)"/>
    /// gain, drawn path by path in order (conventions: Channel, Multipath; ADR 0933).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="delays">Path delays in samples, at least one, each not negative.</param>
    /// <param name="powers">Mean power of each path, finite, not negative, one per delay.</param>
    /// <param name="dopplerHz">Maximum Doppler shift in Hz, finite, not negative.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="seed">Seed for the draws, at least 0; the stream differs from the Python one.</param>
    /// <param name="numSinusoids">Number of sinusoids per path, at least 1.</param>
    /// <returns>The output, as long as the input.</returns>
    public static Complex[] DopplerMultipath(ReadOnlySpan<Complex> samples, ReadOnlySpan<int> delays, ReadOnlySpan<double> powers,
        double dopplerHz, double sampleRate, int seed, int numSinusoids = 16) =>
        DopplerMultipath(samples, delays, powers, dopplerHz, sampleRate, new PendingSeed(seed), numSinusoids);

    /// <summary>As <see cref="DopplerMultipath(ReadOnlySpan{Complex}, ReadOnlySpan{int}, ReadOnlySpan{double}, double, double, int, int)"/>,
    /// drawing from <paramref name="rng"/>.</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="delays">Path delays in samples, at least one, each not negative.</param>
    /// <param name="powers">Mean power of each path, finite, not negative, one per delay.</param>
    /// <param name="dopplerHz">Maximum Doppler shift in Hz, finite, not negative.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="rng">Source of the draws.</param>
    /// <param name="numSinusoids">Number of sinusoids per path, at least 1.</param>
    /// <returns>The output, as long as the input.</returns>
    public static Complex[] DopplerMultipath(ReadOnlySpan<Complex> samples, ReadOnlySpan<int> delays, ReadOnlySpan<double> powers,
        double dopplerHz, double sampleRate, Random rng, int numSinusoids = 16)
    {
        ArgumentNullException.ThrowIfNull(rng);
        CheckPathDelays(delays);
        if (powers.Length != delays.Length)
            throw new ArgumentException("must be one per delay", nameof(powers));
        foreach (double p in powers)
            if (!(p >= 0 && double.IsFinite(p)))
                throw new ArgumentOutOfRangeException(nameof(powers), p, "must be finite and not negative");
        // Before the row of ones (ADR 0947).
        CheckSinusoids(numSinusoids);
        rng = Ready(rng);
        Complex[] ones = new Complex[samples.Length];
        Array.Fill(ones, Complex.One);
        var rows = new Complex[delays.Length][];
        for (int i = 0; i < rows.Length; i++)
        {
            rows[i] = DopplerFading(ones, dopplerHz, sampleRate, rng, numSinusoids);
            double a = Math.Sqrt(powers[i]);
            for (int n = 0; n < rows[i].Length; n++)
                rows[i][n] = a * rows[i][n];
        }
        return TimeVaryingMultipath(samples, delays, rows);
    }

    private static double Probability(double value, string name) =>
        value is >= 0 and <= 1 ? value : throw new ArgumentOutOfRangeException(name, value, "must be in [0, 1]");

    private static void CheckBits(ReadOnlySpan<byte> bits)
    {
        foreach (byte b in bits)
        {
            if (b > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
        }
    }

    /// <summary>The binary symmetric channel: each bit flips when a uniform draw on [0, 1) is below
    /// <paramref name="errorProbability"/> (conventions: Channel, Bit errors; ADR 0935).</summary>
    /// <param name="bits">Bits, each 0 or 1.</param>
    /// <param name="errorProbability">Probability of a flip, in [0, 1].</param>
    /// <param name="seed">Seed for the draws, at least 0; the stream differs from the Python one.</param>
    /// <returns>The bits after the channel.</returns>
    public static byte[] BinarySymmetric(ReadOnlySpan<byte> bits, double errorProbability, int seed)
    {
        CheckBits(bits);
        Probability(errorProbability, nameof(errorProbability));
        return BinarySymmetric(bits, errorProbability, Seeded(seed));
    }

    /// <summary>As <see cref="BinarySymmetric(ReadOnlySpan{byte}, double, int)"/>, drawing from
    /// <paramref name="rng"/>.</summary>
    /// <param name="bits">Bits, each 0 or 1.</param>
    /// <param name="errorProbability">Probability of a flip, in [0, 1].</param>
    /// <param name="rng">Source of the draws.</param>
    /// <returns>The bits after the channel.</returns>
    public static byte[] BinarySymmetric(ReadOnlySpan<byte> bits, double errorProbability, Random rng)
    {
        ArgumentNullException.ThrowIfNull(rng);
        CheckBits(bits);
        double p = Probability(errorProbability, nameof(errorProbability));
        var y = new byte[bits.Length];
        for (int k = 0; k < y.Length; k++)
            y[k] = (byte)(bits[k] ^ (rng.NextDouble() < p ? 1 : 0));
        return y;
    }

    /// <summary>The binary erasure channel as LLRs, positive for bit 0 as the demappers give them: each bit is
    /// erased to 0 when a uniform draw on [0, 1) is below <paramref name="erasureProbability"/> and arrives as
    /// 1 − 2b otherwise, ready for <see cref="Coding.ViterbiDecodeSoft"/> (conventions: Channel, Bit errors;
    /// ADR 0938).</summary>
    /// <param name="bits">Bits, each 0 or 1.</param>
    /// <param name="erasureProbability">Probability of an erasure, in [0, 1].</param>
    /// <param name="seed">Seed for the draws, at least 0; the stream differs from the Python one.</param>
    /// <returns>One LLR per bit: 1, −1 or 0.</returns>
    public static double[] BinaryErasure(ReadOnlySpan<byte> bits, double erasureProbability, int seed)
    {
        CheckBits(bits);
        Probability(erasureProbability, nameof(erasureProbability));
        return BinaryErasure(bits, erasureProbability, Seeded(seed));
    }

    /// <summary>As <see cref="BinaryErasure(ReadOnlySpan{byte}, double, int)"/>, drawing from
    /// <paramref name="rng"/>.</summary>
    /// <param name="bits">Bits, each 0 or 1.</param>
    /// <param name="erasureProbability">Probability of an erasure, in [0, 1].</param>
    /// <param name="rng">Source of the draws.</param>
    /// <returns>One LLR per bit: 1, −1 or 0.</returns>
    public static double[] BinaryErasure(ReadOnlySpan<byte> bits, double erasureProbability, Random rng)
    {
        ArgumentNullException.ThrowIfNull(rng);
        CheckBits(bits);
        double p = Probability(erasureProbability, nameof(erasureProbability));
        var y = new double[bits.Length];
        for (int k = 0; k < y.Length; k++)
            y[k] = rng.NextDouble() < p ? 0.0 : 1.0 - (2.0 * bits[k]);
        return y;
    }

    private static void CheckGilbertElliott(double pGoodToBad, double pBadToGood, double errorGood, double errorBad)
    {
        Probability(pGoodToBad, nameof(pGoodToBad));
        Probability(pBadToGood, nameof(pBadToGood));
        Probability(errorGood, nameof(errorGood));
        Probability(errorBad, nameof(errorBad));
        if (pGoodToBad + pBadToGood == 0)
            throw new ArgumentException("pGoodToBad + pBadToGood must be positive", nameof(pGoodToBad));
    }

    /// <summary>The Gilbert–Elliott channel's mean error rate, (p_bg·e_g + p_gb·e_b)/(p_gb + p_bg)
    /// (conventions: Channel, Bit errors; ADR 0935).</summary>
    /// <param name="pGoodToBad">Probability p_gb of going from the good state to the bad, in [0, 1].</param>
    /// <param name="pBadToGood">Probability p_bg of going from the bad state to the good, in [0, 1]; the two not both 0.</param>
    /// <param name="errorGood">Error probability e_g in the good state, in [0, 1].</param>
    /// <param name="errorBad">Error probability e_b in the bad state, in [0, 1].</param>
    /// <returns>The stationary error rate.</returns>
    public static double GilbertElliottErrorRate(double pGoodToBad, double pBadToGood, double errorGood, double errorBad)
    {
        CheckGilbertElliott(pGoodToBad, pBadToGood, errorGood, errorBad);
        double s = pGoodToBad + pBadToGood;
        return (pBadToGood / s * errorGood) + (pGoodToBad / s * errorBad);
    }

    /// <summary>The Gilbert–Elliott burst-error channel: a two-state Markov chain, the first state
    /// bad when a uniform is below p_gb/(p_gb + p_bg), each bit flipping when a uniform is below its
    /// state's error probability, then good going bad when a uniform is below p_gb and bad going good
    /// when one is below p_bg (conventions: Channel, Bit errors; ADR 0935).</summary>
    /// <param name="bits">Bits, each 0 or 1.</param>
    /// <param name="pGoodToBad">Probability p_gb of going from the good state to the bad, in [0, 1].</param>
    /// <param name="pBadToGood">Probability p_bg of going from the bad state to the good, in [0, 1]; the two not both 0.</param>
    /// <param name="errorGood">Error probability e_g in the good state, in [0, 1].</param>
    /// <param name="errorBad">Error probability e_b in the bad state, in [0, 1].</param>
    /// <param name="seed">Seed for the draws, at least 0; the stream differs from the Python one.</param>
    /// <returns>The bits after the channel.</returns>
    public static byte[] GilbertElliott(ReadOnlySpan<byte> bits, double pGoodToBad, double pBadToGood, double errorGood,
        double errorBad, int seed)
    {
        CheckBits(bits);
        CheckGilbertElliott(pGoodToBad, pBadToGood, errorGood, errorBad);
        return GilbertElliott(bits, pGoodToBad, pBadToGood, errorGood, errorBad, Seeded(seed));
    }

    /// <summary>As <see cref="GilbertElliott(ReadOnlySpan{byte}, double, double, double, double, int)"/>,
    /// drawing from <paramref name="rng"/>.</summary>
    /// <param name="bits">Bits, each 0 or 1.</param>
    /// <param name="pGoodToBad">Probability p_gb of going from the good state to the bad, in [0, 1].</param>
    /// <param name="pBadToGood">Probability p_bg of going from the bad state to the good, in [0, 1]; the two not both 0.</param>
    /// <param name="errorGood">Error probability e_g in the good state, in [0, 1].</param>
    /// <param name="errorBad">Error probability e_b in the bad state, in [0, 1].</param>
    /// <param name="rng">Source of the draws.</param>
    /// <returns>The bits after the channel.</returns>
    public static byte[] GilbertElliott(ReadOnlySpan<byte> bits, double pGoodToBad, double pBadToGood, double errorGood,
        double errorBad, Random rng)
    {
        ArgumentNullException.ThrowIfNull(rng);
        CheckBits(bits);
        CheckGilbertElliott(pGoodToBad, pBadToGood, errorGood, errorBad);
        var y = new byte[bits.Length];
        if (y.Length == 0)
            return y;
        bool bad = rng.NextDouble() < pGoodToBad / (pGoodToBad + pBadToGood);
        for (int k = 0; k < y.Length; k++)
        {
            y[k] = (byte)(bits[k] ^ (rng.NextDouble() < (bad ? errorBad : errorGood) ? 1 : 0));
            if (k < y.Length - 1)
                bad = bad ? rng.NextDouble() >= pBadToGood : rng.NextDouble() < pGoodToBad;
        }
        return y;
    }

    // The Class A weights e^−A·A^m/m! and variances P·((m/A + G)/(1 + G)), m = 0..M, M the first
    // m > A whose weight is under 1e-20; each variance positive and finite (ADR 0941).
    private static (List<double> Weights, List<double> Variances) ClassATerms(double noisePower, double impulsiveIndex,
        double gaussianRatio)
    {
        Check.PositiveFinite(noisePower, nameof(noisePower));
        if (!(impulsiveIndex > 0 && impulsiveIndex <= 100))
            throw new ArgumentOutOfRangeException(nameof(impulsiveIndex), impulsiveIndex, "must be positive and at most 100");
        Check.PositiveFinite(gaussianRatio, nameof(gaussianRatio));
        var weights = new List<double>();
        var variances = new List<double>();
        double w = Math.Exp(-impulsiveIndex);
        for (int m = 0; ; m++)
        {
            if (m > 0)
                w = w * impulsiveIndex / m;
            weights.Add(w);
            // The ratio first, so P near the largest double does not overflow.
            double s = noisePower * (((m / impulsiveIndex) + gaussianRatio) / (1 + gaussianRatio));
            if (!(double.IsFinite(s) && s > 0))
                throw new ArgumentException("a Class A variance is past the doubles", nameof(noisePower));
            variances.Add(s);
            if (m > impulsiveIndex && w < 1e-20)
                return (weights, variances);
        }
    }

    /// <summary>Middleton Class A density of complex values, Σₘ wₘ/(π·sₘ)·e^(−|z|²/sₘ),
    /// wₘ = e^−A·A^m/m!, sₘ = P·((m/A + G)/(1 + G)) (conventions: Channel, Impulsive noise;
    /// ADRs 0934, 0941).</summary>
    /// <param name="values">Complex values, finite.</param>
    /// <param name="noisePower">Mean noise power P, positive and finite.</param>
    /// <param name="impulsiveIndex">Impulsive index A, above 0 and at most 100.</param>
    /// <param name="gaussianRatio">Ratio G of the Gaussian to the impulsive power, positive and finite.</param>
    /// <returns>The density at each value.</returns>
    public static double[] ClassAPdf(ReadOnlySpan<Complex> values, double noisePower, double impulsiveIndex, double gaussianRatio)
    {
        (List<double> weights, List<double> variances) = ClassATerms(noisePower, impulsiveIndex, gaussianRatio);
        // An sₘ under the normal doubles at P < 1/2: the sum is taken at P·2^−2h, z·2^−h, h the floor of
        // half P's exponent, and each term times 2^−2h, since p(z; P) = 2^−2h·p(z·2^−h; P·2^−2h) (ADR 0953).
        int h = 0;
        var lifts = new int[variances.Count];
        if (variances.Min() < MinNormal && (Math.ILogB(noisePower) + 1) >> 1 < 0)
        {
            h = (Math.ILogB(noisePower) + 1) >> 1;
            double p = Math.ScaleB(noisePower, -2 * h);
            variances = ClassATerms(p, impulsiveIndex, gaussianRatio).Variances;
            // An sₘ still under the normal doubles at P·2^−2h (a ratio that small) is P·2^−2h times the ratio at
            // 2^600, the 2^−600 carried into r²/sₘ and ln sₘ, its term in logs (ADR 0954).
            List<double> ratios = ClassATerms(1, impulsiveIndex, gaussianRatio).Variances;
            for (int m = 0; m < ratios.Count; m++)
            {
                if (variances[m] < MinNormal)
                {
                    variances[m] = p * Math.ScaleB(ratios[m], 600);
                    lifts[m] = 600;
                }
            }
        }
        var y = new double[values.Length];
        for (int i = 0; i < y.Length; i++)
        {
            Complex z = values[i];
            if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary))
                throw new ArgumentOutOfRangeException(nameof(values), z, "must be finite");
            double zr = Math.ScaleB(z.Real, -h), zi = Math.ScaleB(z.Imaginary, -h);
            double r2 = (zr * zr) + (zi * zi);
            int k = h;
            if (double.IsInfinity(r2) || (r2 < MinNormal && z != Complex.Zero))
            {
                // |z|² taken at 2^−2k and the 2^2k put back after dividing by sₘ: past the doubles, k the
                // larger part's exponent less 500 (ADR 0951); under the normal doubles and not 0, that
                // exponent plus 251, so |z|²·2^−2k is near 2^−500 and stays in the doubles over any sₘ
                // (ADR 0953).
                int top = Math.ILogB(Math.Max(Math.Abs(z.Real), Math.Abs(z.Imaginary)));
                k = double.IsInfinity(r2) ? top - 500 : top + 251;
                double a = Math.ScaleB(z.Real, -k), b = Math.ScaleB(z.Imaginary, -k);
                r2 = (a * a) + (b * b);
            }
            double sum = 0;
            for (int m = 0; m < weights.Count; m++)
            {
                // π·sₘ past the doubles: wₘ/π first (ADR 0951).
                double s = variances[m], ps = Math.PI * s;
                double c = double.IsInfinity(ps) ? weights[m] / Math.PI / s : weights[m] / ps;
                double t = Math.ScaleB(r2 / s, (2 * (k - h)) + lifts[m]), e = Math.Exp(-t), term = c * e;
                // A subnormal sₘ (π·sₘ keeps only its few bits even where c is finite), or e^(−r²/sₘ) or
                // (with h) the term under the normal doubles: the term in logs, 0 where e^(−r²/sₘ) is
                // (ADRs 0950, 0953, 0954, 0962).
                if (double.IsFinite(c) && lifts[m] == 0 && s >= MinNormal && e >= MinNormal && (h == 0 || term >= MinNormal))
                    sum += Math.ScaleB(term, -2 * h);
                else
                    sum += Math.Exp(Math.Log(weights[m] / Math.PI) - (Math.Log(s) + ((2 * h - lifts[m]) * Math.Log(2))) - t);
            }
            if (!double.IsFinite(sum))
                throw new ArgumentException("the Class A density is past the doubles", nameof(values));
            y[i] = sum;
        }
        return y;
    }

    /// <summary>Adds Middleton Class A noise: for each sample, m drawn by inverting one uniform
    /// against the cumulative weights of <see cref="ClassAPdf"/>, then circular complex Gaussian
    /// noise of variance sₘ (conventions: Channel, Impulsive noise; ADR 0934).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="noisePower">Mean noise power P, positive and finite.</param>
    /// <param name="impulsiveIndex">Impulsive index A, above 0 and at most 100.</param>
    /// <param name="gaussianRatio">Ratio G of the Gaussian to the impulsive power, positive and finite.</param>
    /// <param name="seed">Seed for the draws, at least 0; the stream differs from the Python one.</param>
    /// <returns>The samples with the noise added.</returns>
    public static Complex[] ClassANoise(ReadOnlySpan<Complex> samples, double noisePower, double impulsiveIndex,
        double gaussianRatio, int seed) =>
        ClassANoise(samples, noisePower, impulsiveIndex, gaussianRatio, new PendingSeed(seed));

    /// <summary>As <see cref="ClassANoise(ReadOnlySpan{Complex}, double, double, double, int)"/>, drawing
    /// from <paramref name="rng"/>.</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="noisePower">Mean noise power P, positive and finite.</param>
    /// <param name="impulsiveIndex">Impulsive index A, above 0 and at most 100.</param>
    /// <param name="gaussianRatio">Ratio G of the Gaussian to the impulsive power, positive and finite.</param>
    /// <param name="rng">Source of the draws.</param>
    /// <returns>The samples with the noise added.</returns>
    public static Complex[] ClassANoise(ReadOnlySpan<Complex> samples, double noisePower, double impulsiveIndex,
        double gaussianRatio, Random rng)
    {
        ArgumentNullException.ThrowIfNull(rng);
        (List<double> weights, List<double> variances) = ClassATerms(noisePower, impulsiveIndex, gaussianRatio);
        rng = Ready(rng);
        var cumulative = new double[weights.Count];
        double total = 0;
        for (int m = 0; m < cumulative.Length; m++)
            cumulative[m] = total += weights[m];
        var y = new Complex[samples.Length];
        for (int n = 0; n < y.Length; n++)
        {
            double u = rng.NextDouble();
            int m = 0;
            while (m < cumulative.Length - 1 && u >= cumulative[m])
                m++;
            double sigma = Math.Sqrt(variances[m] / 2);
            double a = Gaussian(rng), b = Gaussian(rng);
            y[n] = samples[n] + new Complex(sigma * a, sigma * b);
        }
        return y;
    }

    // Box–Muller, the cosine branch: one pair of uniforms gives one standard Gaussian.
    private static double Gaussian(Random rng) =>
        Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble())) * Math.Cos(2 * Math.PI * rng.NextDouble());

    // The smallest normal double, 2^−1022.
    private const double MinNormal = 2.2250738585072014e-308;

    private const double FractionalDelayBeta = 8;

    /// <summary>Delay by <paramref name="delay"/> samples through a Kaiser-windowed sinc of
    /// 2·<paramref name="halfWidth"/> taps, as long as the input (conventions: Channel, Fractional
    /// delay).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="delay">Delay in samples, finite; negative advances.</param>
    /// <param name="halfWidth">Half the interpolator's length in samples, at least 1.</param>
    public static Complex[] FractionalDelay(ReadOnlySpan<Complex> samples, double delay, int halfWidth = 16)
    {
        if (!double.IsFinite(delay))
            throw new ArgumentOutOfRangeException(nameof(delay), delay, "must be finite");
        ArgumentOutOfRangeException.ThrowIfLessThan(halfWidth, 1);
        double norm = Spectral.BesselI0(FractionalDelayBeta);
        int n = samples.Length;
        var y = new Complex[n];
        // the kernel depends on the sample only through its fraction, which takes few distinct
        // values: evaluate it once per fraction (the same arithmetic) and reuse it
        var kernels = new Dictionary<double, double[]>();
        for (int i = 0; i < n; i++)
        {
            double pos = i - delay, b = Math.Floor(pos), f = pos - b;
            if (!kernels.TryGetValue(f, out double[]? taps))
            {
                taps = DelayKernel(f, halfWidth, norm);
                kernels[f] = taps;
            }
            for (int j = -halfWidth + 1; j <= halfWidth; j++)
            {
                double m = b + j;
                if (m >= 0 && m < n)
                    y[i] += taps[j + halfWidth - 1] * samples[(int)m];
            }
        }
        return y;
    }

    /// <summary>Delay each sample by its own <c>delays[n]</c> through the order-<paramref name="order"/>
    /// Lagrange interpolator in Farrow form, as long as the input (conventions: Channel, Farrow
    /// variable delay; ADR 0226).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="delays">One delay per sample, in samples, finite; negative advances.</param>
    /// <param name="order">The interpolation order, at least 1; odd orders shift exactly at integer
    /// delays.</param>
    /// <returns><c>y[n]</c>, the input read at <c>n − delays[n]</c>, zero outside the input.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] FarrowDelay(ReadOnlySpan<Complex> samples, ReadOnlySpan<double> delays, int order = 3)
    {
        if (delays.Length != samples.Length)
            throw new ArgumentException("delays must be as long as samples", nameof(delays));
        foreach (double d in delays)
        {
            if (!double.IsFinite(d))
                throw new ArgumentOutOfRangeException(nameof(delays), d, "must be finite");
        }
        ArgumentOutOfRangeException.ThrowIfLessThan(order, 1);
        var pos = new double[samples.Length];
        for (int i = 0; i < pos.Length; i++)
            pos[i] = i - delays[i];
        return FarrowRead(samples, pos, order);
    }

    /// <summary>The input read at <c>k / ratio</c> for <c>k = 0, 1, …</c> through the Farrow
    /// interpolator: resampling by <paramref name="ratio"/> = output rate / input rate, with no
    /// anti-alias filtering (conventions: Channel, Farrow resampler; ADR 0228).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="ratio">Output rate over input rate, finite, within [1e-6, 1e6].</param>
    /// <param name="order">The interpolation order, at least 1.</param>
    /// <returns>The reads at <c>k / ratio</c> while that is at most the last sample's index.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] FarrowResample(ReadOnlySpan<Complex> samples, double ratio, int order = 3)
    {
        if (!(ratio >= 1e-6 && ratio <= 1e6))
            throw new ArgumentOutOfRangeException(nameof(ratio), ratio, "must be finite and within [1e-6, 1e6]");
        ArgumentOutOfRangeException.ThrowIfLessThan(order, 1);
        var pos = new List<double>();
        for (int k = 0; samples.Length > 0; k++)
        {
            double t = k / ratio;
            if (!(t <= samples.Length - 1))
                break;
            pos.Add(t);
        }
        return FarrowRead(samples, [.. pos], order);
    }

    // The order-`order` Lagrange interpolator in Farrow form read at each position, the input
    // zero outside (conventions: Channel, Farrow variable delay).
    private static Complex[] FarrowRead(ReadOnlySpan<Complex> samples, double[] pos, int order)
    {
        int len = samples.Length;
        double half = (order - 1) / 2.0;
        var c = new double[order + 1][];
        for (int j = 0; j <= order; j++)
        {
            double[] poly = [1.0];
            for (int m = 0; m <= order; m++)
            {
                if (m == j)
                    continue;
                double s = half - m, g = j - m;
                var next = new double[poly.Length + 1];
                for (int k = 0; k < poly.Length; k++)
                {
                    next[k] += poly[k] * s / g;
                    next[k + 1] += poly[k] / g;
                }
                poly = next;
            }
            c[j] = poly;
        }
        var y = new Complex[pos.Length];
        var v = new Complex[order + 1];
        for (int i = 0; i < pos.Length; i++)
        {
            double q = pos[i] - half, b = Math.Floor(q), mu = q - b;
            Array.Clear(v);
            for (int j = 0; j <= order; j++)
            {
                double m = b + j;
                Complex xj = m >= 0 && m < len ? samples[(int)m] : Complex.Zero;
                for (int k = 0; k <= order; k++)
                    v[k] += c[j][k] * xj;
            }
            Complex acc = v[order];
            for (int k = order - 1; k >= 0; k--)
                acc = acc * mu + v[k];
            y[i] = acc;
        }
        return y;
    }

    /// <summary>The input read every 1 + ppm/1e6 samples through the fractional-delay kernel: a
    /// receiver whose sample clock is off by <paramref name="ppm"/> (conventions: Channel, Sample
    /// clock offset).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="ppm">Clock offset in parts per million, finite, within ±1e5; positive spreads
    /// the samples further apart.</param>
    /// <param name="halfWidth">Half the interpolator's length in samples, at least 1.</param>
    public static Complex[] ClockOffset(ReadOnlySpan<Complex> samples, double ppm, int halfWidth = 16)
    {
        if (!(Math.Abs(ppm) <= 1e5))
            throw new ArgumentOutOfRangeException(nameof(ppm), ppm, "must be finite and within 1e5");
        ArgumentOutOfRangeException.ThrowIfLessThan(halfWidth, 1);
        double r = 1 + ppm / 1e6;
        var y = new List<Complex>();
        for (int n = 0; n * r <= samples.Length - 1; n++)
            y.Add(Interpolate(samples, n * r, halfWidth));
        return [.. y];
    }

    /// <summary>The input read by a receiver whose clock offset moves linearly from
    /// <paramref name="ppmStart"/> at the first input sample to <paramref name="ppmEnd"/> at the
    /// last (conventions: Channel, Sample clock drift; ADR 0102).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="ppmStart">Clock offset at the first input sample in parts per million, finite,
    /// within ±1e5; positive spreads the samples further apart.</param>
    /// <param name="ppmEnd">Clock offset at the last input sample, as <paramref name="ppmStart"/>.</param>
    /// <param name="halfWidth">Half the interpolator's length in samples, at least 1.</param>
    /// <returns>The samples read at each position up to the last input sample.</returns>
    /// <exception cref="ArgumentOutOfRangeException">An argument is out of range.</exception>
    public static Complex[] ClockDrift(ReadOnlySpan<Complex> samples, double ppmStart, double ppmEnd, int halfWidth = 16)
    {
        if (!(Math.Abs(ppmStart) <= 1e5))
            throw new ArgumentOutOfRangeException(nameof(ppmStart), ppmStart, "must be finite and within 1e5");
        if (!(Math.Abs(ppmEnd) <= 1e5))
            throw new ArgumentOutOfRangeException(nameof(ppmEnd), ppmEnd, "must be finite and within 1e5");
        ArgumentOutOfRangeException.ThrowIfLessThan(halfWidth, 1);
        int last = samples.Length - 1;
        double r = 1 + ppmStart / 1e6;
        double d = last > 0 ? (ppmEnd - ppmStart) / 1e6 / last : 0;
        double g = Spectral.LogP1(d);
        var y = new List<Complex>();
        for (int n = 0; ; n++)
        {
            double t = d == 0 ? n * r : r * Spectral.ExpM1(n * g) / d;
            if (!(t <= last))
                break;
            y.Add(Interpolate(samples, t, halfWidth));
        }
        return [.. y];
    }

    /// <summary>The input read at n + rms·gₙ, gₙ independent standard Gaussians, through the
    /// fractional-delay kernel: white sampling jitter (conventions: Channel, Sample clock jitter;
    /// ADR 0104).</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="rms">The jitter's standard deviation in samples, finite, from 0 to 0.5.</param>
    /// <param name="seed">Seed for the jitter, at least 0; the stream differs from the Python one.</param>
    /// <param name="halfWidth">Half the interpolator's length in samples, at least 1.</param>
    /// <returns>One sample per input sample.</returns>
    /// <exception cref="ArgumentOutOfRangeException">An argument is out of range.</exception>
    public static Complex[] ClockJitter(ReadOnlySpan<Complex> samples, double rms, int seed, int halfWidth = 16) =>
        ClockJitter(samples, rms, new PendingSeed(seed), halfWidth);

    /// <summary>As <see cref="ClockJitter(ReadOnlySpan{Complex}, double, int, int)"/>, drawing from
    /// <paramref name="rng"/>.</summary>
    /// <param name="samples">Complex samples.</param>
    /// <param name="rms">The jitter's standard deviation in samples, finite, from 0 to 0.5.</param>
    /// <param name="rng">Source of the jitter.</param>
    /// <param name="halfWidth">Half the interpolator's length in samples, at least 1.</param>
    /// <returns>One sample per input sample.</returns>
    /// <exception cref="ArgumentOutOfRangeException">An argument is out of range.</exception>
    public static Complex[] ClockJitter(ReadOnlySpan<Complex> samples, double rms, Random rng, int halfWidth = 16)
    {
        ArgumentNullException.ThrowIfNull(rng);
        if (!(rms >= 0 && rms <= 0.5))
            throw new ArgumentOutOfRangeException(nameof(rms), rms, "must be between 0 and 0.5 samples");
        ArgumentOutOfRangeException.ThrowIfLessThan(halfWidth, 1);
        rng = Ready(rng);
        var y = new Complex[samples.Length];
        for (int n = 0; n < y.Length; n++)
        {
            // Box–Muller, the cosine branch: one pair of uniforms gives one Gaussian.
            double r = Math.Sqrt(-2 * Math.Log(1 - rng.NextDouble()));
            double g = r * Math.Cos(2 * Math.PI * rng.NextDouble());
            y[n] = Interpolate(samples, n + rms * g, halfWidth);
        }
        return y;
    }

    // h(f − j) for j = −H+1 … H (conventions: Channel, Fractional delay).
    private static double[] DelayKernel(double f, int halfWidth, double norm)
    {
        var taps = new double[2 * halfWidth];
        for (int j = -halfWidth + 1; j <= halfWidth; j++)
        {
            double t = f - j;
            if (Math.Abs(t) >= halfWidth)
                continue;
            double s = t == 0 ? 1 : f == 0 ? 0 : Math.Sin(Math.PI * t) / (Math.PI * t);
            double u = t / halfWidth;
            taps[j + halfWidth - 1] = s * (Spectral.BesselI0(FractionalDelayBeta * Math.Sqrt(Math.Max(1 - u * u, 0))) / norm);
        }
        return taps;
    }

    /// <summary>z(t) through the fractional-delay kernel (conventions: Synchronization, Tracking
    /// loops); the same arithmetic as <see cref="FractionalDelay"/>.</summary>
    internal static Complex Interpolate(ReadOnlySpan<Complex> y, double t, int halfWidth)
    {
        double b = Math.Floor(t);
        double[] taps = DelayKernel(t - b, halfWidth, Spectral.BesselI0(FractionalDelayBeta));
        Complex acc = Complex.Zero;
        for (int j = -halfWidth + 1; j <= halfWidth; j++)
        {
            double m = b + j;
            if (m >= 0 && m < y.Length)
                acc += taps[j + halfWidth - 1] * y[(int)m];
        }
        return acc;
    }

    /// <summary>Shapes real white samples to a 1/f^<paramref name="exponent"/> power spectrum:
    /// DFT bin <c>k</c> scaled by <c>min(k, N − k)^(−exponent/2)</c>, bin 0 by 0 (conventions:
    /// Colored noise; ADR 0318).</summary>
    /// <param name="white">The white samples, finite; may be empty.</param>
    /// <param name="exponent">The spectral exponent, finite: 1 pink, 2 brown, −1 blue.</param>
    /// <returns>The shaped samples, as many as <paramref name="white"/>.</returns>
    /// <exception cref="ArgumentException">A sample or the exponent is not finite.</exception>
    public static double[] ColorNoise(ReadOnlySpan<double> white, double exponent)
    {
        foreach (double v in white)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("white must be finite", nameof(white));
        }
        if (!double.IsFinite(exponent))
            throw new ArgumentOutOfRangeException(nameof(exponent), exponent, "must be finite");
        int n = white.Length;
        if (n == 0)
            return [];
        double top = 0;
        foreach (double v in white)
            top = Math.Max(top, Math.Abs(v));
        if (top == 0)
            return new double[n];
        // Shaped at 2^−s, so the DFT's sums cannot overflow (ADR 0637).
        int s = Math.ILogB(top);
        var scaled = new double[n];
        for (int i = 0; i < n; i++)
            scaled[i] = Math.ScaleB(white[i], -s);
        Complex[] x = Spectral.Fft(scaled);
        for (int k = 0; k < n; k++)
        {
            int m = Math.Min(k, n - k);
            x[k] *= m == 0 ? 0.0 : Math.Pow(m, -exponent / 2);
        }
        Complex[] y = Spectral.Ifft(x);
        var r = new double[n];
        for (int i = 0; i < n; i++)
            r[i] = Math.ScaleB(y[i].Real, s);
        return r;
    }

    private static double ImbalanceGain(double gainDb, double phase)
    {
        if (!double.IsFinite(gainDb))
            throw new ArgumentOutOfRangeException(nameof(gainDb), gainDb, "must be finite");
        if (!double.IsFinite(phase))
            throw new ArgumentOutOfRangeException(nameof(phase), phase, "must be finite");
        double g = Math.Pow(10, gainDb / 20);
        if (!(g > 0 && double.IsFinite(g)))
            throw new ArgumentOutOfRangeException(nameof(gainDb), gainDb, "gain out of range");
        return g;
    }
}
