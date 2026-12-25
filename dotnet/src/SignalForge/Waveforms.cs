using System.Numerics;

namespace SignalForge;

/// <summary>Waveform generators: tones, multitones, chirps, oscillators (naive, band-limited,
/// PolyBLEP, DPW, BLIT, hard-synced, phase distortion, feedback FM, wavetable, supersaw), pulse
/// trains, ADSR envelopes, PRBS, LFSR sequences, Gold, Barker and Zadoff–Chu codes. Definitions in
/// docs/conventions.md.</summary>
public static class Waveforms
{
    /// <summary>ITU-T O.150 PRBS polynomials xᵐ + xᵏ + 1 as order → k.</summary>
    public static IReadOnlyDictionary<int, int> PrbsTaps { get; } = new Dictionary<int, int>
    {
        [7] = 6,
        [9] = 5,
        [11] = 9,
        [15] = 14,
        [20] = 3,
        [23] = 18,
        [31] = 28,
    };

    /// <summary>A·e^{j(2π·f·n/fs + φ)}. <paramref name="amplitude"/> is peak; phase in radians.</summary>
    public static Complex[] Tone(double sampleRate, int numSamples, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(numSamples);
        var x = new Complex[numSamples];
        Tone(x, sampleRate, frequency, amplitude, phase);
        return x;
    }

    /// <summary>Fills <paramref name="destination"/> with a complex tone; see <see cref="Tone(double, int, double, double, double)"/>.</summary>
    public static void Tone(Span<Complex> destination, double sampleRate, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        CheckTone(frequency, amplitude, phase);
        double w = 2.0 * Math.PI * (frequency % sampleRate / sampleRate); // the exact remainder first (ADR 0667)
        for (int n = 0; n < destination.Length; n++)
        {
            double arg = w * n + phase;
            destination[n] = new Complex(amplitude * Math.Cos(arg), amplitude * Math.Sin(arg));
        }
    }

    /// <summary>A·cos(2π·f·n/fs + φ). <paramref name="amplitude"/> is peak; phase in radians.</summary>
    public static double[] RealTone(double sampleRate, int numSamples, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        ArgumentOutOfRangeException.ThrowIfNegative(numSamples);
        CheckTone(frequency, amplitude, phase);
        double w = 2.0 * Math.PI * (frequency % sampleRate / sampleRate); // the exact remainder first (ADR 0667)
        var x = new double[numSamples];
        for (int n = 0; n < x.Length; n++)
            x[n] = amplitude * Math.Cos(w * n + phase);
        return x;
    }

    /// <summary>The sum, in order, of one complex <see cref="Tone(double, int, double, double, double)"/>
    /// per frequency (conventions: Tones, Multitone).</summary>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    /// <param name="numSamples">Number of samples.</param>
    /// <param name="frequencies">Tone frequencies in Hz, at least one, finite.</param>
    /// <param name="amplitudes">Peak amplitude per tone; all 1 when null.</param>
    /// <param name="phases">Phase per tone in radians; all 0 when null.</param>
    public static Complex[] Multitone(double sampleRate, int numSamples, ReadOnlySpan<double> frequencies,
        double[]? amplitudes = null, double[]? phases = null)
    {
        var (a, p) = CheckMultitone(frequencies, amplitudes, phases);
        var x = Tone(sampleRate, numSamples, frequencies[0], a[0], p[0]);
        for (int k = 1; k < frequencies.Length; k++)
        {
            Complex[] t = Tone(sampleRate, numSamples, frequencies[k], a[k], p[k]);
            for (int n = 0; n < x.Length; n++)
                x[n] += t[n];
        }
        int[] bad = [.. Enumerable.Range(0, x.Length).Where(n => !double.IsFinite(x[n].Real) || !double.IsFinite(x[n].Imaginary))];
        if (bad.Length == 0)
            return x;
        // those samples summed again at 2^-b, 2^b above the tone count (ADR 0977)
        int b = BitLength(frequencies.Length);
        var part = new Complex[bad.Length];
        for (int k = 0; k < frequencies.Length; k++)
        {
            Complex[] t = Tone(sampleRate, numSamples, frequencies[k], a[k], p[k]);
            for (int i = 0; i < bad.Length; i++)
                part[i] += new Complex(Math.ScaleB(t[bad[i]].Real, -b), Math.ScaleB(t[bad[i]].Imaginary, -b));
        }
        for (int i = 0; i < bad.Length; i++)
        {
            x[bad[i]] = new Complex(Math.ScaleB(part[i].Real, b), Math.ScaleB(part[i].Imaginary, b));
            if (!double.IsFinite(x[bad[i]].Real) || !double.IsFinite(x[bad[i]].Imaginary))
                throw new ArgumentException("the sum of the tones is past the doubles", nameof(amplitudes));
        }
        return x;
    }

    /// <summary>The sum, in order, of one <see cref="RealTone"/> per frequency (conventions: Tones,
    /// Multitone).</summary>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    /// <param name="numSamples">Number of samples.</param>
    /// <param name="frequencies">Tone frequencies in Hz, at least one, finite.</param>
    /// <param name="amplitudes">Peak amplitude per tone; all 1 when null.</param>
    /// <param name="phases">Phase per tone in radians; all 0 when null.</param>
    public static double[] RealMultitone(double sampleRate, int numSamples, ReadOnlySpan<double> frequencies,
        double[]? amplitudes = null, double[]? phases = null)
    {
        var (a, p) = CheckMultitone(frequencies, amplitudes, phases);
        var x = RealTone(sampleRate, numSamples, frequencies[0], a[0], p[0]);
        for (int k = 1; k < frequencies.Length; k++)
        {
            double[] t = RealTone(sampleRate, numSamples, frequencies[k], a[k], p[k]);
            for (int n = 0; n < x.Length; n++)
                x[n] += t[n];
        }
        int[] bad = [.. Enumerable.Range(0, x.Length).Where(n => !double.IsFinite(x[n]))];
        if (bad.Length == 0)
            return x;
        // those samples summed again at 2^-b, 2^b above the tone count (ADR 0977)
        int b = BitLength(frequencies.Length);
        var part = new double[bad.Length];
        for (int k = 0; k < frequencies.Length; k++)
        {
            double[] t = RealTone(sampleRate, numSamples, frequencies[k], a[k], p[k]);
            for (int i = 0; i < bad.Length; i++)
                part[i] += Math.ScaleB(t[bad[i]], -b);
        }
        for (int i = 0; i < bad.Length; i++)
        {
            x[bad[i]] = Math.ScaleB(part[i], b);
            if (!double.IsFinite(x[bad[i]]))
                throw new ArgumentException("the sum of the tones is past the doubles", nameof(amplitudes));
        }
        return x;
    }

    private static int BitLength(int value) => 32 - System.Numerics.BitOperations.LeadingZeroCount((uint)value);

    /// <summary>Newman's low-crest-factor phases π·k²/count for k = 0 … count − 1 (conventions:
    /// Tones, Newman phases).</summary>
    /// <param name="count">Number of tones, at least 1.</param>
    public static double[] NewmanPhases(int count)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(count, 1);
        var p = new double[count];
        for (int k = 0; k < count; k++)
            p[k] = Math.PI * ((double)k * k) / count;
        return p;
    }

    /// <summary>Complex linear chirp A·e^{jθ[n]} from <paramref name="start"/> Hz at the first sample
    /// to <paramref name="stop"/> Hz at numSamples/fs (conventions: Tones, Linear chirp).</summary>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    /// <param name="numSamples">Number of samples.</param>
    /// <param name="start">Frequency at the first sample, Hz.</param>
    /// <param name="stop">Frequency one sample after the last, Hz.</param>
    /// <param name="amplitude">Peak amplitude.</param>
    /// <param name="phase">Phase at the first sample, radians.</param>
    public static Complex[] Chirp(double sampleRate, int numSamples, double start, double stop,
        double amplitude = 1.0, double phase = 0.0)
    {
        double[] theta = ChirpPhase(sampleRate, numSamples, start, stop, amplitude, phase);
        return [.. theta.Select(t => new Complex(amplitude * Math.Cos(t), amplitude * Math.Sin(t)))];
    }

    /// <summary>Real linear chirp A·cos θ[n]; see <see cref="Chirp"/>.</summary>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    /// <param name="numSamples">Number of samples.</param>
    /// <param name="start">Frequency at the first sample, Hz.</param>
    /// <param name="stop">Frequency one sample after the last, Hz.</param>
    /// <param name="amplitude">Peak amplitude.</param>
    /// <param name="phase">Phase at the first sample, radians.</param>
    public static double[] RealChirp(double sampleRate, int numSamples, double start, double stop,
        double amplitude = 1.0, double phase = 0.0)
    {
        double[] theta = ChirpPhase(sampleRate, numSamples, start, stop, amplitude, phase);
        return [.. theta.Select(t => amplitude * Math.Cos(t))];
    }

    /// <summary>Rectangular pulses in whole samples: <paramref name="amplitude"/> where
    /// (n − delay) mod period &lt; width, the floored modulo (conventions: Tones, Pulse train).</summary>
    /// <param name="numSamples">Number of samples.</param>
    /// <param name="period">Pulse period in samples, at least 1.</param>
    /// <param name="width">Pulse width in samples, 0 to period.</param>
    /// <param name="amplitude">Pulse level.</param>
    /// <param name="delay">Start of the first pulse in samples; any integer.</param>
    public static double[] PulseTrain(int numSamples, int period, int width, double amplitude = 1.0, int delay = 0)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(numSamples);
        ArgumentOutOfRangeException.ThrowIfLessThan(period, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(width);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(width, period);
        Check.Finite(amplitude, nameof(amplitude));
        var x = new double[numSamples];
        for (int n = 0; n < numSamples; n++)
        {
            long r = ((long)n - delay) % period;
            if (r < 0)
                r += period;
            x[n] = r < width ? amplitude : 0;
        }
        return x;
    }

    private static (double[] Amplitudes, double[] Phases) CheckMultitone(ReadOnlySpan<double> frequencies,
        double[]? amplitudes, double[]? phases)
    {
        if (frequencies.IsEmpty)
            throw new ArgumentException("frequencies needs at least one value", nameof(frequencies));
        double[] a = amplitudes ?? [.. Enumerable.Repeat(1.0, frequencies.Length)];
        double[] p = phases ?? new double[frequencies.Length];
        if (a.Length != frequencies.Length)
            throw new ArgumentException("amplitudes needs one value per frequency", nameof(amplitudes));
        if (p.Length != frequencies.Length)
            throw new ArgumentException("phases needs one value per frequency", nameof(phases));
        // the tones' own checks would name frequency, amplitude and phase (ADR 0853)
        for (int k = 0; k < frequencies.Length; k++)
        {
            Check.Finite(frequencies[k], nameof(frequencies));
            Check.Finite(a[k], nameof(amplitudes));
            Check.Finite(p[k], nameof(phases));
        }
        return (a, p);
    }

    private static double[] ChirpPhase(double sampleRate, int numSamples, double start, double stop,
        double amplitude, double phase)
    {
        double fs = Check.PositiveFinite(sampleRate, nameof(sampleRate));
        ArgumentOutOfRangeException.ThrowIfNegative(numSamples);
        Check.Finite(start, nameof(start));
        Check.Finite(stop, nameof(stop));
        Check.Finite(amplitude, nameof(amplitude));
        Check.Finite(phase, nameof(phase));
        // in cycles per sample, f/fs first: n/fs overflows at a subnormal rate
        double nu0 = start / fs, nu1 = stop / fs;
        var theta = new double[numSamples];
        for (int n = 0; n < numSamples; n++)
        {
            theta[n] = 2.0 * Math.PI * (nu0 * n + (nu1 - nu0) * ((double)n * n) / (2.0 * numSamples)) + phase;
            // a phase past the doubles would give NaN samples (ADR 0866)
            if (!double.IsFinite(theta[n]))
                throw new ArgumentException("the phase is past the doubles");
        }
        return theta;
    }

    private static void CheckTone(double frequency, double amplitude, double phase)
    {
        Check.Finite(frequency, nameof(frequency));
        Check.Finite(amplitude, nameof(amplitude));
        Check.Finite(phase, nameof(phase));
    }

    /// <summary>
    /// Maximal-length PRBS bits for the O.150 polynomial of <paramref name="order"/>. The sequence
    /// satisfies a[i] = a[i−m] XOR a[i−k] for xᵐ + xᵏ + 1. <paramref name="seed"/> gives the first m
    /// bits, first bit in the most significant position; the default is all ones.
    /// </summary>
    public static byte[] Prbs(int order, int numBits, uint? seed = null, bool invert = false)
    {
        if (!PrbsTaps.TryGetValue(order, out int k))
            throw new ArgumentOutOfRangeException(nameof(order), order,
                $"unsupported PRBS order; supported: {string.Join(", ", PrbsTaps.Keys.Order())}");
        ArgumentOutOfRangeException.ThrowIfNegative(numBits);
        int m = order;
        uint full = (uint)((1UL << m) - 1);
        uint state = seed ?? full;
        if (state == 0 || state > full)
            throw new ArgumentOutOfRangeException(nameof(seed), seed, $"must be in 1..{full}");

        var output = new byte[numBits];
        int count = (int)Math.Min(numBits, (long)full);
        // state holds the last m bits, oldest (a[i-m]) in the most significant position.
        for (int i = 0; i < count; i++)
        {
            uint bit = (state >> (m - 1)) & 1;
            output[i] = (byte)bit;
            uint next = bit ^ ((state >> (k - 1)) & 1);
            state = ((state << 1) & full) | next;
        }
        for (int i = count; i < numBits; i++)
            output[i] = output[i - count];
        if (invert)
            for (int i = 0; i < output.Length; i++)
                output[i] ^= 1;
        return output;
    }

    internal static int Degree(long poly, string paramName, int top)
    {
        if (poly < 0)
            throw new ArgumentOutOfRangeException(paramName, poly, "must not be negative");
        if ((poly & 1) == 0)
            throw new ArgumentException($"{paramName} must have its constant term 1", paramName);
        int m = 63 - System.Numerics.BitOperations.LeadingZeroCount((ulong)poly);
        if (m < 1 || m > top)
            throw new ArgumentOutOfRangeException(paramName, poly, $"must have degree 1 .. {top}");
        return m;
    }

    private static byte[] Lfsr(long poly, int m, int numBits, long state)
    {
        long taps = poly >> 1, full = (1L << m) - 1;
        var output = new byte[numBits];
        // state holds the next m bits, the next one out in the most significant position; the bit m
        // ahead is the parity of the taps, a[t - i] sitting at position i - 1
        for (int i = 0; i < numBits; i++)
        {
            output[i] = (byte)(state >> (m - 1));
            state = ((state << 1) & full) | (long)(System.Numerics.BitOperations.PopCount((ulong)(state & taps)) & 1);
        }
        return output;
    }

    /// <summary>The bits of a Fibonacci LFSR for the polynomial 1 + Σ gᵢxⁱ of degree m (conventions:
    /// LFSR sequences and Gold codes; ADR 0909): a[t] = XOR over gᵢ = 1 of a[t − i].</summary>
    /// <param name="poly">The polynomial, gᵢ in bit i, bit 0 set, degree 1 … 30.</param>
    /// <param name="numBits">The number of bits.</param>
    /// <param name="seed">The first m bits, a[0] in the most significant position, in 1 … 2ᵐ − 1; all
    /// ones by default, as for <see cref="Prbs"/>.</param>
    /// <returns>The bits, 0 or 1.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] LfsrSequence(long poly, int numBits, long? seed = null)
    {
        int m = Degree(poly, nameof(poly), 30);
        ArgumentOutOfRangeException.ThrowIfNegative(numBits);
        long state = seed ?? (1L << m) - 1;
        if (state <= 0 || state >= 1L << m)
            throw new ArgumentOutOfRangeException(nameof(seed), seed, "must be in 1 .. 2^m - 1");
        return Lfsr(poly, m, numBits, state);
    }

    /// <summary>One period of a Gold code, c[t] = a[t] XOR b[(t − shift) mod N] for N = 2ᵐ − 1
    /// (conventions: LFSR sequences and Gold codes; ADR 0909). a and b are <see cref="LfsrSequence"/>
    /// of the two polynomials from all ones. Gold's three-valued correlation needs a preferred pair of
    /// primitive polynomials, which is not checked.</summary>
    /// <param name="poly1">The first polynomial, as for <see cref="LfsrSequence"/>, degree 2 … 24.</param>
    /// <param name="poly2">The second polynomial, of the same degree.</param>
    /// <param name="shift">The delay of the second sequence, in 0 … N − 1.</param>
    /// <returns>The N chips, 0 or 1.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] GoldCode(long poly1, long poly2, long shift)
    {
        int m = Degree(poly1, nameof(poly1), 24);
        if (m < 2)
            throw new ArgumentOutOfRangeException(nameof(poly1), poly1, "must have degree 2 .. 24");
        if (Degree(poly2, nameof(poly2), 24) != m)
            throw new ArgumentException("poly2 must have the degree of poly1", nameof(poly2));
        int n = (1 << m) - 1;
        if (shift < 0 || shift >= n)
            throw new ArgumentOutOfRangeException(nameof(shift), shift, "must be in 0 .. 2^m - 2");
        byte[] a = Lfsr(poly1, m, n, n), b = Lfsr(poly2, m, n, n);
        var output = new byte[n];
        for (int t = 0; t < n; t++)
            output[t] = (byte)(a[t] ^ b[(int)((t - shift + n) % n)]);
        return output;
    }

    /// <summary>The Barker code of length 2, 3, 4, 5, 7, 11 or 13 as +1 and −1, starting with +1
    /// (conventions: Barker codes; ADR 0913): every aperiodic autocorrelation sidelobe is at most 1 in
    /// magnitude. Of the two codes of length 2 and of length 4, +− and ++−+.</summary>
    /// <param name="length">The length: 2, 3, 4, 5, 7, 11 or 13.</param>
    /// <returns>A new array of <paramref name="length"/> values.</returns>
    /// <exception cref="ArgumentException">No Barker code has this length.</exception>
    public static double[] BarkerCode(int length)
    {
        string signs = length switch
        {
            2 => "+-",
            3 => "++-",
            4 => "++-+",
            5 => "+++-+",
            7 => "+++--+-",
            11 => "+++---+--+-",
            13 => "+++++--++-+-+",
            _ => throw new ArgumentOutOfRangeException(nameof(length), length, "must be 2, 3, 4, 5, 7, 11 or 13"),
        };
        return [.. signs.Select(c => c == '+' ? 1.0 : -1.0)];
    }

    /// <summary>The Zadoff–Chu sequence exp(−jπ·u·n·(n + c_f + 2q)/N), c_f = N mod 2, for a root u in
    /// 1 … N − 1 coprime to N (conventions: Zadoff–Chu sequences; ADR 0905).</summary>
    /// <param name="root">The root u, in 1 … <paramref name="length"/> − 1 and coprime to it.</param>
    /// <param name="length">The length N, in 2 … 2^30.</param>
    /// <param name="q">Any integer; it enters as 2q mod 2N.</param>
    /// <returns>The <paramref name="length"/> values, each of magnitude 1.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] ZadoffChu(int root, int length, int q = 0)
    {
        if (length < 2 || length > (1 << 30))
            throw new ArgumentOutOfRangeException(nameof(length), length, "must be in 2 .. 2^30");
        if (root <= 0 || root >= length || BigInteger.GreatestCommonDivisor(root, length) != 1)
            throw new ArgumentOutOfRangeException(nameof(root), root, "must be in 1 .. length - 1 and coprime to length");
        long m = 2L * length;
        long shift = ((q % length) + length) % length;
        var x = new Complex[length];
        for (int n = 0; n < length; n++)
        {
            // the phase index u·n·(n + c_f + 2q) mod 2N, exact in long since N ≤ 2^30
            long k = (long)root * n % m * ((n + (length % 2) + (2 * shift)) % m) % m;
            double theta = Math.PI * k / length;
            x[n] = new Complex(Math.Cos(theta), -Math.Sin(theta));
        }
        return x;
    }

    /// <summary>Attack-decay-sustain-release envelope in whole samples, let go at
    /// <paramref name="gate"/> (conventions: ADSR envelope; ADR 0303).</summary>
    /// <param name="numSamples">The length, at least 1.</param>
    /// <param name="attack">The rise from 0 to 1, in samples, at least 0.</param>
    /// <param name="decay">The fall from 1 to the sustain level, in samples, at least 0.</param>
    /// <param name="sustain">The held level, in [0, 1].</param>
    /// <param name="release">The fall to 0 after the gate, in samples, at least 0.</param>
    /// <param name="gate">The sample where the key is let go, at least 0.</param>
    /// <returns>The envelope, <paramref name="numSamples"/> values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Adsr(int numSamples, int attack, int decay, double sustain, int release, int gate)
    {
        if (numSamples < 1)
            throw new ArgumentOutOfRangeException(nameof(numSamples), "numSamples must be at least 1");
        if (attack < 0)
            throw new ArgumentOutOfRangeException(nameof(attack), "attack must be at least 0");
        if (decay < 0)
            throw new ArgumentOutOfRangeException(nameof(decay), "decay must be at least 0");
        if (release < 0)
            throw new ArgumentOutOfRangeException(nameof(release), "release must be at least 0");
        if (gate < 0)
            throw new ArgumentOutOfRangeException(nameof(gate), "gate must be at least 0");
        if (!(sustain >= 0 && sustain <= 1))
            throw new ArgumentOutOfRangeException(nameof(sustain), "sustain must be in [0, 1]");

        double Held(long n)
        {
            if (n < attack)
                return (double)n / attack;
            if (n < (long)attack + decay)
                return 1 - ((1 - sustain) * ((double)(n - attack) / decay));
            return sustain;
        }

        double level = Held(gate);
        var output = new double[numSamples];
        for (int n = 0; n < numSamples; n++)
        {
            long k = (long)n - gate;
            if (k < 0)
                output[n] = Held(n);
            else if (k < release)
                output[n] = level * (1 - ((double)k / release));
        }
        return output;
    }

    /// <summary>Naive sawtooth <c>A·(2u − 1)</c>, with <c>u</c> the phase in cycles
    /// (conventions: Oscillators; ADR 0305).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Sawtooth(double sampleRate, int numSamples, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        for (int n = 0; n < u.Length; n++)
            u[n] = amplitude * ((2 * u[n]) - 1);
        return u;
    }

    /// <summary>Naive square: <paramref name="amplitude"/> for the first
    /// <paramref name="duty"/> of each cycle and its negative after (conventions: Oscillators;
    /// ADR 0305).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite.</param>
    /// <param name="duty">The high fraction of each cycle, in [0, 1].</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Square(double sampleRate, int numSamples, double frequency,
        double duty = 0.5, double amplitude = 1.0, double phase = 0.0)
    {
        if (!(duty >= 0 && duty <= 1))
            throw new ArgumentOutOfRangeException(nameof(duty), "duty must be in [0, 1]");
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        for (int n = 0; n < u.Length; n++)
            u[n] = u[n] < duty ? amplitude : -amplitude;
        return u;
    }

    /// <summary>Naive triangle <c>A·(4·|u − 1/2| − 1)</c>, peaking at the start of each cycle
    /// (conventions: Oscillators; ADR 0305).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Triangle(double sampleRate, int numSamples, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        for (int n = 0; n < u.Length; n++)
            u[n] = amplitude * ((4 * Math.Abs(u[n] - 0.5)) - 1);
        return u;
    }

    private static double[] Cycle(double sampleRate, int numSamples, double frequency,
        double amplitude, double phase)
    {
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        ArgumentOutOfRangeException.ThrowIfNegative(numSamples);
        CheckTone(frequency, amplitude, phase);
        var u = new double[numSamples];
        double nu = frequency % sampleRate / sampleRate; // the exact remainder first (ADR 0668)
        for (int n = 0; n < numSamples; n++)
        {
            double t = (nu * n) + phase;
            u[n] = t - Math.Floor(t);
        }
        return u;
    }

    /// <summary>Two-operator FM, <c>A·cos(2π·fc·n/fs + I·sin(2π·fm·n/fs))</c> (conventions: FM
    /// tone; ADR 0306).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="carrier">The carrier frequency in Hz, finite.</param>
    /// <param name="modulator">The modulator frequency in Hz, finite.</param>
    /// <param name="index">The peak phase deviation in radians, finite.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] FmTone(double sampleRate, int numSamples, double carrier,
        double modulator, double index, double amplitude = 1.0)
    {
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        ArgumentOutOfRangeException.ThrowIfNegative(numSamples);
        Check.Finite(carrier, nameof(carrier));
        Check.Finite(modulator, nameof(modulator));
        Check.Finite(index, nameof(index));
        Check.Finite(amplitude, nameof(amplitude));
        // The exact remainders first (ADR 0667): n/fs overflows at a subnormal rate, f/fs past 2^1023
        double wc = 2.0 * Math.PI * (carrier % sampleRate / sampleRate), wm = 2.0 * Math.PI * (modulator % sampleRate / sampleRate);
        var y = new double[numSamples];
        for (int n = 0; n < numSamples; n++)
            y[n] = amplitude * Math.Cos((wc * n) + (index * Math.Sin(wm * n)));
        return y;
    }

    /// <summary>Sawtooth from its Fourier series up to the Nyquist frequency, with the phase in
    /// cycles (conventions: Band-limited sawtooth; ADR 0307).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite and not 0.</param>
    /// <param name="amplitude">The peak amplitude of the full series, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] BandlimitedSawtooth(double sampleRate, int numSamples, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        if (frequency == 0)
            throw new ArgumentOutOfRangeException(nameof(frequency), "frequency must not be 0");
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        long top = TopHarmonic(sampleRate, frequency);
        double c = (-2 * amplitude) / Math.PI;
        for (int n = 0; n < u.Length; n++)
        {
            double acc = 0;
            for (long k = 1; k <= top; k++)
                acc += Math.Sin((2 * Math.PI * k) * u[n]) / k;
            u[n] = c * acc;
        }
        return u;
    }

    /// <summary>One cycle of <paramref name="table"/> played at <paramref name="frequency"/>
    /// with linear interpolation that wraps, the phase in cycles (conventions: Wavetable
    /// oscillator; ADR 0308).</summary>
    /// <param name="table">One cycle, real and finite, at least one entry.</param>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Wavetable(ReadOnlySpan<double> table, double sampleRate, int numSamples,
        double frequency, double phase = 0.0)
    {
        if (table.IsEmpty)
            throw new ArgumentException("table must hold at least one entry", nameof(table));
        foreach (double v in table)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("table must be finite", nameof(table));
        }
        double[] u = Cycle(sampleRate, numSamples, frequency, 1.0, phase);
        int size = table.Length;
        for (int n = 0; n < u.Length; n++)
        {
            double p = u[n] * size;
            double fi = Math.Floor(p);
            double r = p - fi;
            int i = (int)fi;
            if (i >= size)
                i -= size;
            u[n] = (table[i] * (1 - r)) + (table[(i + 1) % size] * r);
        }
        return u;
    }

    /// <summary>Square at duty 1/2 from its odd harmonics up to the Nyquist frequency, with the
    /// phase in cycles (conventions: Band-limited square and triangle; ADR 0309).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite and not 0.</param>
    /// <param name="amplitude">The peak amplitude of the full series, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] BandlimitedSquare(double sampleRate, int numSamples, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        if (frequency == 0)
            throw new ArgumentOutOfRangeException(nameof(frequency), "frequency must not be 0");
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        long top = TopHarmonic(sampleRate, frequency);
        double c = (4 * amplitude) / Math.PI;
        for (int n = 0; n < u.Length; n++)
        {
            double acc = 0;
            for (long k = 1; k <= top; k += 2)
                acc += Math.Sin((2 * Math.PI * k) * u[n]) / k;
            u[n] = c * acc;
        }
        return u;
    }

    /// <summary>Triangle from its odd harmonics up to the Nyquist frequency, peaking at the
    /// start of each cycle, with the phase in cycles (conventions: Band-limited square and
    /// triangle; ADR 0309).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite and not 0.</param>
    /// <param name="amplitude">The peak amplitude of the full series, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] BandlimitedTriangle(double sampleRate, int numSamples, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        if (frequency == 0)
            throw new ArgumentOutOfRangeException(nameof(frequency), "frequency must not be 0");
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        long top = TopHarmonic(sampleRate, frequency);
        double c = (8 * amplitude) / (Math.PI * Math.PI);
        for (int n = 0; n < u.Length; n++)
        {
            double acc = 0;
            for (long k = 1; k <= top; k += 2)
                acc += Math.Cos((2 * Math.PI * k) * u[n]) / (double)(k * k);
            u[n] = c * acc;
        }
        return u;
    }

    private const int MaxHarmonics = 1 << 20;

    private static long TopHarmonic(double sampleRate, double frequency)
    {
        double half = 0.5 * sampleRate, af = Math.Abs(frequency);
        // K past 2^20 ran for ever (ADR 0868); the product may overflow to infinity
        if ((MaxHarmonics + 1.0) * af < half)
            throw new ArgumentException("frequency is too low: over 2^20 harmonics below Nyquist", nameof(frequency));
        long top = (long)Math.Min(half / af, int.MaxValue);
        while ((top + 1) * af < half)
            top++;
        while (top > 0 && top * af >= half)
            top--;
        return top;
    }

    /// <summary>Naive sawtooth with the PolyBLEP residual taken off at the jump, with the phase
    /// in cycles (conventions: PolyBLEP sawtooth; ADR 0310).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite, with magnitude at most half the sample
    /// rate.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] PolyblepSawtooth(double sampleRate, int numSamples, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        if (!(Math.Abs(frequency) <= 0.5 * sampleRate))
            throw new ArgumentOutOfRangeException(nameof(frequency), "|frequency| must be at most sampleRate/2");
        double dt = Math.Abs(frequency) / sampleRate;
        for (int n = 0; n < u.Length; n++)
            u[n] = amplitude * (((2 * u[n]) - 1) - Blep(u[n], dt));
        return u;
    }

    /// <summary>The PolyBLEP residual at phase <paramref name="v"/> for a jump at 0 (ADR 0310).</summary>
    private static double Blep(double v, double dt)
    {
        if (v < dt)
        {
            double t = v / dt;
            return t + t - (t * t) - 1;
        }
        if (v > 1 - dt)
        {
            double t = (v - 1) / dt;
            return (t * t) + t + t + 1;
        }
        return 0;
    }

    /// <summary>Naive square with the PolyBLEP residual at both edges, with the phase in cycles
    /// (conventions: PolyBLEP square; ADR 0311).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite, with magnitude at most half the sample
    /// rate.</param>
    /// <param name="duty">The fraction of each cycle at <paramref name="amplitude"/>, in [0, 1].</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] PolyblepSquare(double sampleRate, int numSamples, double frequency,
        double duty = 0.5, double amplitude = 1.0, double phase = 0.0)
    {
        if (!(duty >= 0 && duty <= 1))
            throw new ArgumentOutOfRangeException(nameof(duty), "duty must be in [0, 1]");
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        if (!(Math.Abs(frequency) <= 0.5 * sampleRate))
            throw new ArgumentOutOfRangeException(nameof(frequency), "|frequency| must be at most sampleRate/2");
        double dt = Math.Abs(frequency) / sampleRate;
        for (int n = 0; n < u.Length; n++)
            u[n] = BlepSquare(u[n], duty, amplitude, dt);
        return u;
    }

    /// <summary>One sample of the square with duty <paramref name="d"/> and the PolyBLEP
    /// residual at both edges (ADR 0311).</summary>
    private static double BlepSquare(double u, double d, double amplitude, double dt)
    {
        bool low = u < d;
        double v = u - d;
        if (low)
            v += 1;
        double naive = low ? amplitude : -amplitude;
        return naive + (amplitude * Blep(u, dt)) - (amplitude * Blep(v, dt));
    }

    /// <summary>Pulse-width modulation with the PolyBLEP residual at both edges, the phase in
    /// cycles (conventions: PolyBLEP pulse-width modulation; ADR 0313).</summary>
    /// <param name="duty">One duty per output sample, each in [0, 1]; may be empty.</param>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="frequency">The frequency, finite, with magnitude at most half the sample
    /// rate.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns>One sample per entry of <paramref name="duty"/>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] PolyblepPwm(ReadOnlySpan<double> duty, double sampleRate,
        double frequency, double amplitude = 1.0, double phase = 0.0)
    {
        foreach (double d in duty)
        {
            if (!(d >= 0 && d <= 1))
                throw new ArgumentOutOfRangeException(nameof(duty), "duty must be in [0, 1]");
        }
        double[] u = Cycle(sampleRate, duty.Length, frequency, amplitude, phase);
        if (!(Math.Abs(frequency) <= 0.5 * sampleRate))
            throw new ArgumentOutOfRangeException(nameof(frequency), "|frequency| must be at most sampleRate/2");
        double dt = Math.Abs(frequency) / sampleRate;
        for (int n = 0; n < u.Length; n++)
            u[n] = BlepSquare(u[n], duty[n], amplitude, dt);
        return u;
    }

    /// <summary>Square whose duty changes every sample: <paramref name="amplitude"/> while the
    /// phase is below <c>duty[n]</c>, its negative after, the phase in cycles (conventions:
    /// Pulse-width modulation; ADR 0312).</summary>
    /// <param name="duty">One duty per output sample, each in [0, 1]; may be empty.</param>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="frequency">The frequency, finite.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns>One sample per entry of <paramref name="duty"/>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Pwm(ReadOnlySpan<double> duty, double sampleRate, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        foreach (double d in duty)
        {
            if (!(d >= 0 && d <= 1))
                throw new ArgumentOutOfRangeException(nameof(duty), "duty must be in [0, 1]");
        }
        double[] u = Cycle(sampleRate, duty.Length, frequency, amplitude, phase);
        for (int n = 0; n < u.Length; n++)
            u[n] = u[n] < duty[n] ? amplitude : -amplitude;
        return u;
    }

    /// <summary>Naive triangle with the PolyBLAMP residual at both corners, with the phase in
    /// cycles (conventions: PolyBLEP triangle; ADR 0314).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite, with magnitude at most half the sample
    /// rate.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] PolyblepTriangle(double sampleRate, int numSamples, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        if (!(Math.Abs(frequency) <= 0.5 * sampleRate))
            throw new ArgumentOutOfRangeException(nameof(frequency), "|frequency| must be at most sampleRate/2");
        double dt = Math.Abs(frequency) / sampleRate;
        for (int n = 0; n < u.Length; n++)
        {
            double v = u[n], c = 0;
            double d = Math.Min(v, 1 - v);
            if (d < dt)
            {
                double w = 1 - (d / dt);
                c -= w * w * w / 6;
            }
            d = Math.Abs(v - 0.5);
            if (d < dt)
            {
                double w = 1 - (d / dt);
                c += w * w * w / 6;
            }
            u[n] = amplitude * (((4 * Math.Abs(v - 0.5)) - 1) + (8 * dt * c));
        }
        return u;
    }

    /// <summary>Naive sawtooth at <paramref name="frequency"/> restarted each time a master at
    /// <paramref name="syncFrequency"/> starts a cycle (conventions: Hard-synced sawtooth;
    /// ADR 0315).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The slave frequency, finite.</param>
    /// <param name="syncFrequency">The master frequency, positive and finite.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] HardSyncSawtooth(double sampleRate, int numSamples, double frequency,
        double syncFrequency, double amplitude = 1.0)
    {
        double[] m = Cycle(sampleRate, numSamples, syncFrequency, amplitude, 0.0);
        if (!(syncFrequency > 0))
            throw new ArgumentOutOfRangeException(nameof(syncFrequency), "syncFrequency must be positive");
        if (!double.IsFinite(frequency))
            throw new ArgumentOutOfRangeException(nameof(frequency), "frequency must be finite");
        double ratio = frequency / syncFrequency;
        // past the doubles it gave NaN samples (ADR 0869)
        if (double.IsInfinity(ratio))
            throw new ArgumentException("frequency/syncFrequency is past the doubles", nameof(frequency));
        for (int n = 0; n < m.Length; n++)
        {
            double s = ratio * m[n];
            m[n] = amplitude * ((2 * (s - Math.Floor(s))) - 1);
        }
        return m;
    }

    /// <summary>The mean of <paramref name="voices"/> PolyBLEP sawtooths spread evenly over
    /// ±<paramref name="detune"/> cents, voice <c>k</c> starting at phase <c>k/voices</c>
    /// (conventions: Supersaw; ADR 0316).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The centre frequency, finite.</param>
    /// <param name="detune">The spread each side in cents, finite and at least 0.</param>
    /// <param name="voices">The number of sawtooths, at least 1.</param>
    /// <param name="amplitude">The scale of the mean, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a voice is above
    /// half the sample rate.</exception>
    public static double[] Supersaw(double sampleRate, int numSamples, double frequency,
        double detune, int voices = 7, double amplitude = 1.0)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(voices, 1);
        if (!(detune >= 0 && double.IsFinite(detune)))
            throw new ArgumentOutOfRangeException(nameof(detune), "detune must be finite and at least 0");
        CheckTone(frequency, amplitude, 0.0);
        ArgumentOutOfRangeException.ThrowIfNegative(numSamples);
        var acc = new double[numSamples];
        for (int k = 0; k < voices; k++)
        {
            double cents = voices == 1 ? 0.0 : detune * ((2.0 * k / (voices - 1)) - 1);
            double[] saw = PolyblepSawtooth(sampleRate, numSamples,
                frequency * Math.Pow(2, cents / 1200), 1.0, (double)k / voices);
            for (int n = 0; n < numSamples; n++)
                acc[n] += saw[n];
        }
        for (int n = 0; n < numSamples; n++)
            acc[n] = amplitude * (acc[n] / voices);
        return acc;
    }

    /// <summary>Differentiated parabolic waveform: the scaled first difference of the squared
    /// naive sawtooth, with the phase in cycles (conventions: DPW sawtooth; ADR 0317).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite, with magnitude at most half the sample
    /// rate.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] DpwSawtooth(double sampleRate, int numSamples, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        if (!(Math.Abs(frequency) <= 0.5 * sampleRate))
            throw new ArgumentOutOfRangeException(nameof(frequency), "|frequency| must be at most sampleRate/2");
        if (frequency == 0)
        {
            for (int n = 0; n < u.Length; n++)
                u[n] = amplitude * ((2 * u[n]) - 1);
            return u;
        }
        double t = -(frequency / sampleRate) + phase; // -1/fs overflows at a subnormal rate
        double prev = (2 * (t - Math.Floor(t))) - 1;
        double scale = sampleRate / frequency / 4; // 4f overflows at fs/2 near 2^1023
        for (int n = 0; n < u.Length; n++)
        {
            double x = (2 * u[n]) - 1;
            u[n] = amplitude * (((x * x) - (prev * prev)) * scale);
            // fs/f/4 past the doubles gave NaN samples (ADR 0867)
            if (!double.IsFinite(u[n]))
                throw new ArgumentException("the samples are past the doubles: fs/f too large for DPW");
            prev = x;
        }
        return u;
    }

    /// <summary>Phase-distortion oscillator: <c>−A·cos(2π·w(u))</c> with <c>w</c> piecewise
    /// linear through (0, 0), (knee, 1/2) and (1, 1) (conventions: Phase-distortion oscillator;
    /// ADR 0319).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite.</param>
    /// <param name="knee">Where in the cycle the phase reaches 1/2, finite, strictly between
    /// 0 and 1; 1/2 gives a cosine.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] PhaseDistortion(double sampleRate, int numSamples, double frequency,
        double knee, double amplitude = 1.0, double phase = 0.0)
    {
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        if (!(knee > 0 && knee < 1))
            throw new ArgumentOutOfRangeException(nameof(knee), knee, "must be strictly between 0 and 1");
        for (int n = 0; n < u.Length; n++)
        {
            double w = u[n] < knee ? u[n] / (2 * knee) : 0.5 + ((u[n] - knee) / (2 * (1 - knee)));
            u[n] = -amplitude * Math.Cos(2 * Math.PI * w);
        }
        return u;
    }

    /// <summary>Bandlimited impulse train: every harmonic below half the sample rate at
    /// amplitude <c>2A/M</c>, peak <c>A</c> (conventions: Bandlimited impulse train;
    /// ADR 0320).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite and non-zero, with magnitude at most half
    /// the sample rate.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Blit(double sampleRate, int numSamples, double frequency,
        double amplitude = 1.0, double phase = 0.0)
    {
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        double f = Math.Abs(frequency);
        if (!(f > 0 && f <= 0.5 * sampleRate))
            throw new ArgumentOutOfRangeException(nameof(frequency), frequency, "must be non-zero with magnitude at most sampleRate/2");
        double q = sampleRate / (2 * f);
        // from 2^52 M = 2H + 1 is no exact odd integer and M pi v keeps no phase; past the
        // doubles it gave NaN (ADR 0871)
        if (!(q < 4503599627370496.0))
            throw new ArgumentOutOfRangeException(nameof(frequency), frequency, "too low: sampleRate/(2|frequency|) must be below 2^52");
        double h = Math.Floor(q);
        if (h * f >= sampleRate / 2)
            h -= 1;
        double m = (2 * h) + 1;
        for (int n = 0; n < u.Length; n++)
        {
            double v = u[n] <= 0.5 ? u[n] : u[n] - 1;
            u[n] = v == 0 ? amplitude : amplitude * (Math.Sin(m * (Math.PI * v)) / (m * Math.Sin(Math.PI * v)));
        }
        return u;
    }

    /// <summary>An FM operator modulated by its own last output:
    /// <c>s[n] = sin(2π·u[n] + feedback·s[n−1])</c>, <c>y = A·s</c> (conventions: Feedback FM
    /// operator; ADR 0322).</summary>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <param name="numSamples">The length, at least 0.</param>
    /// <param name="frequency">The frequency, finite.</param>
    /// <param name="feedback">The feedback, finite, from 0 (a sine) to 1.5.</param>
    /// <param name="amplitude">The peak amplitude, finite.</param>
    /// <param name="phase">The starting phase in cycles, finite.</param>
    /// <returns><paramref name="numSamples"/> samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] FeedbackFm(double sampleRate, int numSamples, double frequency,
        double feedback, double amplitude = 1.0, double phase = 0.0)
    {
        double[] u = Cycle(sampleRate, numSamples, frequency, amplitude, phase);
        if (!(feedback >= 0 && feedback <= 1.5))
            throw new ArgumentOutOfRangeException(nameof(feedback), feedback, "must be from 0 to 1.5");
        double prev = 0;
        for (int n = 0; n < u.Length; n++)
        {
            prev = Math.Sin((2 * Math.PI * u[n]) + (feedback * prev));
            u[n] = amplitude * prev;
        }
        return u;
    }
}
