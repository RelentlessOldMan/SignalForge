using System.Numerics;

namespace SignalForge;

/// <summary>What a timing loop took (conventions: Synchronization, Tracking loops).</summary>
/// <param name="Symbols">The symbols, one per loop step.</param>
/// <param name="Positions">Where each symbol was taken, in samples.</param>
/// <param name="Errors">The timing detector's output at each symbol: 0 for the first from Gardner's
/// and Mueller–Müller's detectors, which need the symbol before; early-late's at every symbol.</param>
public sealed record TimingRecovery(Complex[] Symbols, double[] Positions, double[] Errors);

/// <summary>What a carrier loop gave (conventions: Synchronization, Tracking loops).</summary>
/// <param name="Symbols">The corrected symbols.</param>
/// <param name="Phases">The phase removed from each symbol, in radians, not wrapped.</param>
/// <param name="Errors">The phase detector's output at each symbol.</param>
public sealed record CarrierRecovery(Complex[] Symbols, double[] Phases, double[] Errors);

/// <summary>What an equalizer gave (conventions: Synchronization, LMS equalizer).</summary>
/// <param name="Symbols">The output symbols, one per <c>samples_per_symbol</c> input samples.</param>
/// <param name="Errors">The error each update used, at each symbol: the reference minus the output,
/// before the update, for the LMS and RLS equalizers (0 where there is no reference); the blind
/// error, y(R − |y|²) or its per-axis form, for the constant-modulus and multimodulus
/// equalizers.</param>
/// <param name="Taps">The taps after the last output.</param>
public sealed record Equalization(Complex[] Symbols, Complex[] Errors, Complex[] Taps);

/// <summary>What a decision-feedback equalizer gave (conventions: Synchronization,
/// Decision-feedback equalizer).</summary>
/// <param name="Symbols">The output symbols, one per <c>samples_per_symbol</c> input samples.</param>
/// <param name="Errors">The reference minus the output at each symbol, before the update; 0 where
/// there is no reference.</param>
/// <param name="Taps">The forward taps after the last output.</param>
/// <param name="FeedbackTaps">The feedback taps after the last output, on the references one,
/// two, … symbols back.</param>
public sealed record DfeEqualization(Complex[] Symbols, Complex[] Errors, Complex[] Taps, Complex[] FeedbackTaps);

/// <summary>Equalizer taps (conventions: Synchronization, Least-squares equalizer taps).</summary>
/// <param name="Taps">The forward taps.</param>
/// <param name="FeedbackTaps">The feedback taps, on the references one, two, … symbols back.</param>
public sealed record DfeTaps(Complex[] Taps, Complex[] FeedbackTaps);

/// <summary>What an AGC gave (conventions: Synchronization, Automatic gain control).</summary>
/// <param name="Samples">The scaled samples.</param>
/// <param name="Gains">The gain used for each sample.</param>
public sealed record GainControl(Complex[] Samples, double[] Gains);

/// <summary>Synchronization: block estimators of symbol timing, QPSK carrier frequency and phase,
/// and tracking loops. Definitions in docs/conventions.md (Synchronization).</summary>
public static class Sync
{
    /// <summary>(kp, ki) of a second-order loop with noise bandwidth <paramref name="loopBandwidth"/>
    /// per update (conventions: Synchronization, Tracking loops).</summary>
    /// <param name="loopBandwidth">One-sided noise bandwidth per update, in (0, 0.5).</param>
    /// <param name="damping">Damping factor, positive and finite.</param>
    /// <param name="detectorGain">Slope of the detector at lock, positive and finite.</param>
    public static (double Kp, double Ki) PiLoopGains(double loopBandwidth, double damping, double detectorGain)
    {
        if (!(loopBandwidth > 0 && loopBandwidth < 0.5))
            throw new ArgumentOutOfRangeException(nameof(loopBandwidth), loopBandwidth, "must be in (0, 0.5)");
        Check.PositiveFinite(damping, nameof(damping));
        Check.PositiveFinite(detectorGain, nameof(detectorGain));
        double z = damping, kd = detectorGain;
        double theta = loopBandwidth / (z + 1 / (4 * z));
        double d = 1 + 2 * z * theta + theta * theta;
        double kp = 4 * z * theta / d / kd, ki = 4 * theta * theta / d / kd;
        // NaN or infinite at a huge damping or a tiny detector gain (ADR 0870)
        if (!double.IsFinite(kp) || !double.IsFinite(ki))
            throw new ArgumentException("the gains are past the doubles");
        return (kp, ki);
    }

    /// <summary>Feedback automatic gain control (conventions: Synchronization, Automatic gain
    /// control; ADR 0922): <c>y[n] = g[n]·x[n]</c>, then <c>g[n+1] = g[n] + rate·(reference − |y[n]|)</c>,
    /// held at 0 or above and at <paramref name="maxGain"/> or below when given; <c>g[0] = gain</c>.</summary>
    /// <param name="samples">The samples, all finite.</param>
    /// <param name="rate">The step on the error, finite, not negative.</param>
    /// <param name="reference">The magnitude to settle on, finite, not negative.</param>
    /// <param name="gain">The first gain, finite, not negative, at most <paramref name="maxGain"/>.</param>
    /// <param name="maxGain">The upper limit on the gain, positive and finite; none when null.</param>
    /// <returns>The scaled samples and the gain used for each.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static GainControl Agc(ReadOnlySpan<Complex> samples, double rate, double reference = 1, double gain = 1,
        double? maxGain = null)
    {
        foreach (Complex v in samples)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("must be finite", nameof(samples));
        }
        NotNegativeFinite(rate, nameof(rate));
        NotNegativeFinite(reference, nameof(reference));
        NotNegativeFinite(gain, nameof(gain));
        if (maxGain is double top)
        {
            Check.PositiveFinite(top, nameof(maxGain));
            if (gain > top)
                throw new ArgumentOutOfRangeException(nameof(gain), gain, "must not exceed maxGain");
        }
        var output = new Complex[samples.Length];
        var gains = new double[samples.Length];
        double g = gain;
        for (int n = 0; n < samples.Length; n++)
        {
            var z = new Complex(g * samples[n].Real, g * samples[n].Imaginary);
            output[n] = z;
            gains[n] = g;
            g = Math.Max(g + rate * (reference - double.Hypot(z.Real, z.Imaginary)), 0);
            if (maxGain is double limit)
                g = Math.Min(g, limit);
        }
        return new GainControl(output, gains);
    }

    /// <summary>Feedback automatic gain control of real samples; see
    /// <see cref="Agc(ReadOnlySpan{Complex}, double, double, double, double?)"/>.</summary>
    /// <param name="samples">The samples, all finite.</param>
    /// <param name="rate">The step on the error, finite, not negative.</param>
    /// <param name="reference">The magnitude to settle on, finite, not negative.</param>
    /// <param name="gain">The first gain, finite, not negative, at most <paramref name="maxGain"/>.</param>
    /// <param name="maxGain">The upper limit on the gain, positive and finite; none when null.</param>
    /// <returns>The scaled samples and the gain used for each.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static GainControl Agc(ReadOnlySpan<double> samples, double rate, double reference = 1, double gain = 1,
        double? maxGain = null)
    {
        var z = new Complex[samples.Length];
        for (int n = 0; n < z.Length; n++)
            z[n] = samples[n];
        return Agc(z, rate, reference, gain, maxGain);
    }

    /// <summary>Gardner timing recovery: a PI loop on the step between symbols, reading between
    /// samples by the fractional-delay kernel (conventions: Synchronization, Tracking loops).</summary>
    /// <param name="samples">Matched-filter output, all finite.</param>
    /// <param name="samplesPerSymbol">Nominal samples per symbol, at least 2.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="start">Position of the first symbol in samples, finite, not negative.</param>
    /// <param name="halfWidth">Half the interpolator's length, at least 1.</param>
    public static TimingRecovery GardnerTiming(ReadOnlySpan<Complex> samples, int samplesPerSymbol, double kp, double ki, double start = 0, int halfWidth = 8) =>
        TimingLoop(samples, samplesPerSymbol, kp, ki, start, halfWidth, TimingDetector.Gardner);

    /// <summary>Mueller and Muller timing recovery: the Gardner loop with the decision-directed
    /// detector <c>Re{conj(d_k)·z_(k−1) − conj(d_(k−1))·z_k}</c>, <c>d = sgn(re) + j·sgn(im)</c>,
    /// one sample per symbol read (conventions: Synchronization, Tracking loops; ADR 0924).</summary>
    /// <param name="samples">Matched-filter output, all finite.</param>
    /// <param name="samplesPerSymbol">Nominal samples per symbol, at least 2.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="start">Position of the first symbol in samples, finite, not negative.</param>
    /// <param name="halfWidth">Half the interpolator's length, at least 1.</param>
    public static TimingRecovery MuellerMullerTiming(ReadOnlySpan<Complex> samples, int samplesPerSymbol, double kp, double ki, double start = 0, int halfWidth = 8) =>
        TimingLoop(samples, samplesPerSymbol, kp, ki, start, halfWidth, TimingDetector.MuellerMuller);

    /// <summary>Early-late gate timing recovery: the Gardner loop with the detector
    /// <c>Re{conj(z_k)·(z(τ_k − sps/2) − z(τ_k + sps/2))}</c> on every symbol (conventions:
    /// Synchronization, Tracking loops; ADR 0925).</summary>
    /// <param name="samples">Matched-filter output, all finite.</param>
    /// <param name="samplesPerSymbol">Nominal samples per symbol, at least 2.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="start">Position of the first symbol in samples, finite, not negative.</param>
    /// <param name="halfWidth">Half the interpolator's length, at least 1.</param>
    public static TimingRecovery EarlyLateTiming(ReadOnlySpan<Complex> samples, int samplesPerSymbol, double kp, double ki, double start = 0, int halfWidth = 8) =>
        TimingLoop(samples, samplesPerSymbol, kp, ki, start, halfWidth, TimingDetector.EarlyLate);

    private enum TimingDetector
    {
        Gardner,
        MuellerMuller,
        EarlyLate,
    }

    private static double Sgn(double x) => x >= 0 ? 1 : -1;

    private static TimingRecovery TimingLoop(ReadOnlySpan<Complex> samples, int samplesPerSymbol, double kp, double ki, double start, int halfWidth,
        TimingDetector detector)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(samplesPerSymbol, 2);
        foreach (Complex y in samples)
            if (!double.IsFinite(y.Real) || !double.IsFinite(y.Imaginary))
                throw new ArgumentException("must be finite", nameof(samples));
        NotNegativeFinite(kp, nameof(kp));
        NotNegativeFinite(ki, nameof(ki));
        NotNegativeFinite(start, nameof(start));
        ArgumentOutOfRangeException.ThrowIfLessThan(halfWidth, 1);
        var symbols = new List<Complex>();
        var positions = new List<double>();
        var errors = new List<double>();
        double tau = start, v = 0, sps = samplesPerSymbol;
        while (tau <= samples.Length - 1)
        {
            Complex z = Channel.Interpolate(samples, tau, halfWidth);
            double e = 0;
            if (detector == TimingDetector.EarlyLate)
            {
                Complex d = Channel.Interpolate(samples, tau - sps / 2, halfWidth) - Channel.Interpolate(samples, tau + sps / 2, halfWidth);
                e = z.Real * d.Real + z.Imaginary * d.Imaginary;
            }
            else if (symbols.Count > 0 && detector == TimingDetector.MuellerMuller)
            {
                Complex q = symbols[^1];
                e = Sgn(z.Real) * q.Real + Sgn(z.Imaginary) * q.Imaginary;
                e -= Sgn(q.Real) * z.Real + Sgn(q.Imaginary) * z.Imaginary;
            }
            else if (symbols.Count > 0)
            {
                Complex mid = Channel.Interpolate(samples, (positions[^1] + tau) / 2, halfWidth);
                Complex delta = z - symbols[^1];
                e = mid.Real * delta.Real + mid.Imaginary * delta.Imaginary;
            }
            symbols.Add(z);
            positions.Add(tau);
            errors.Add(e);
            v += ki * e;
            double step = Math.Min(Math.Max(sps - kp * e - v, sps / 2), 3 * sps / 2);
            tau += step;
        }
        return new TimingRecovery([.. symbols], [.. positions], [.. errors]);
    }

    /// <summary>Decision-directed BPSK carrier loop: the QPSK loop's recurrence with the decision
    /// <c>sgn(r.re)</c>, so <c>e = sgn(r.re)·r.im</c> (conventions: Synchronization, Tracking loops;
    /// ADR 0923).</summary>
    /// <param name="symbols">BPSK symbols, all finite.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="phase">Phase removed from the first symbol, in radians, finite.</param>
    public static CarrierRecovery BpskCarrierTracking(ReadOnlySpan<Complex> symbols, double kp, double ki, double phase = 0) =>
        CarrierLoop(symbols, kp, ki, phase, static (re, im) => (re >= 0 ? 1 : -1, 0));

    /// <summary>Decision-directed QPSK carrier loop: a PI loop on the phase, one update per symbol
    /// (conventions: Synchronization, Tracking loops).</summary>
    /// <param name="symbols">QPSK symbols, all finite.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="phase">Phase removed from the first symbol, in radians, finite.</param>
    public static CarrierRecovery QpskCarrierTracking(ReadOnlySpan<Complex> symbols, double kp, double ki, double phase = 0) =>
        CarrierLoop(symbols, kp, ki, phase, static (re, im) => (re >= 0 ? 1 : -1, im >= 0 ? 1 : -1));

    /// <summary>Decision-directed 8-PSK carrier loop (conventions: Synchronization, Tracking
    /// loops).</summary>
    /// <param name="symbols">8-PSK symbols, all finite.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="phase">Phase removed from the first symbol, in radians, finite.</param>
    public static CarrierRecovery Psk8CarrierTracking(ReadOnlySpan<Complex> symbols, double kp, double ki, double phase = 0) =>
        CarrierLoop(symbols, kp, ki, phase, static (re, im) =>
            Psk8Points[(int)(((long)Math.Floor(Math.Atan2(im, re) / (Math.PI / 4) + 0.5) % 8 + 8) % 8)]);

    /// <summary>Decision-directed 16-PSK carrier loop (conventions: Synchronization, Tracking
    /// loops; ADR 0784).</summary>
    /// <param name="symbols">16-PSK symbols, all finite.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="phase">Phase removed from the first symbol, in radians, finite.</param>
    public static CarrierRecovery Psk16CarrierTracking(ReadOnlySpan<Complex> symbols, double kp, double ki, double phase = 0) =>
        CarrierLoop(symbols, kp, ki, phase, static (re, im) =>
            Psk16Points[(int)(((long)Math.Floor(Math.Atan2(im, re) / (Math.PI / 8) + 0.5) % 16 + 16) % 16)]);

    /// <summary>Decision-directed 16-QAM carrier loop (conventions: Synchronization, Tracking
    /// loops).</summary>
    /// <param name="symbols">16-QAM symbols, all finite.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="phase">Phase removed from the first symbol, in radians, finite.</param>
    public static CarrierRecovery Qam16CarrierTracking(ReadOnlySpan<Complex> symbols, double kp, double ki, double phase = 0) =>
        CarrierLoop(symbols, kp, ki, phase, static (re, im) => (Qam16Level(re), Qam16Level(im)));

    /// <summary>Decision-directed 64-QAM carrier loop (conventions: Synchronization, Tracking
    /// loops; ADR 0053).</summary>
    /// <param name="symbols">64-QAM symbols, all finite.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="phase">Phase removed from the first symbol, in radians, finite.</param>
    public static CarrierRecovery Qam64CarrierTracking(ReadOnlySpan<Complex> symbols, double kp, double ki, double phase = 0) =>
        CarrierLoop(symbols, kp, ki, phase, static (re, im) => (Qam64Level(re), Qam64Level(im)));

    /// <summary>Decision-directed 256-QAM carrier loop (conventions: Synchronization, Tracking
    /// loops; ADR 0787).</summary>
    /// <param name="symbols">256-QAM symbols, all finite.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="phase">Phase removed from the first symbol, in radians, finite.</param>
    public static CarrierRecovery Qam256CarrierTracking(ReadOnlySpan<Complex> symbols, double kp, double ki, double phase = 0) =>
        CarrierLoop(symbols, kp, ki, phase, static (re, im) => (Qam256Level(re), Qam256Level(im)));

    /// <summary>Decision-directed 4-PAM carrier loop: the QPSK loop's recurrence with the decision the level
    /// <see cref="Modulation.Pam4DemapHard"/> gives r.re, so e = level(r.re)·r.im (conventions: Synchronization,
    /// Tracking loops; ADR 0940).</summary>
    /// <param name="symbols">4-PAM symbols, all finite.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="phase">Phase removed from the first symbol, in radians, finite.</param>
    public static CarrierRecovery Pam4CarrierTracking(ReadOnlySpan<Complex> symbols, double kp, double ki, double phase = 0) =>
        CarrierLoop(symbols, kp, ki, phase, static (re, im) => (Pam4Level(re), 0));

    /// <summary>Decision-directed 8-PAM carrier loop: the QPSK loop's recurrence with the decision the level
    /// <see cref="Modulation.Pam8DemapHard"/> gives r.re, so e = level(r.re)·r.im (conventions: Synchronization,
    /// Tracking loops; ADR 0940).</summary>
    /// <param name="symbols">8-PAM symbols, all finite.</param>
    /// <param name="kp">Proportional gain, finite, not negative.</param>
    /// <param name="ki">Integral gain, finite, not negative.</param>
    /// <param name="phase">Phase removed from the first symbol, in radians, finite.</param>
    public static CarrierRecovery Pam8CarrierTracking(ReadOnlySpan<Complex> symbols, double kp, double ki, double phase = 0) =>
        CarrierLoop(symbols, kp, ki, phase, static (re, im) => (Pam8Level(re), 0));

    private static readonly double InvSqrt5 = 1.0 / Math.Sqrt(5.0);
    private static readonly double Pam4T2 = 2.0 / Math.Sqrt(5.0);
    private static readonly double InvSqrt21 = 1.0 / Math.Sqrt(21.0);
    private static readonly double Pam8T2 = 2.0 / Math.Sqrt(21.0);
    private static readonly double Pam8T4 = 4.0 / Math.Sqrt(21.0);
    private static readonly double Pam8T6 = 6.0 / Math.Sqrt(21.0);

    // Pam4DemapHard's bits, then the level Pam4Map gives them.
    private static double Pam4Level(double v)
    {
        double m = Math.Abs(v) < Pam4T2 ? 1.0 : 3.0;
        return (v < 0 ? -m : m) * InvSqrt5;
    }

    // Pam8DemapHard's bits, then the level Pam8Map gives them.
    private static double Pam8Level(double v)
    {
        double a = Math.Abs(v);
        double m = 4.0 + (a < Pam8T4 ? -1.0 : 1.0) * (a > Pam8T2 && a < Pam8T6 ? 1.0 : 3.0);
        return (v < 0 ? -m : m) * InvSqrt21;
    }

    /// <summary>Normalized LMS equalizer, fractionally spaced, trained on known symbols and then on
    /// its own decisions (conventions: Synchronization, LMS equalizer; ADR 0066).</summary>
    /// <param name="samples">The input, at least one sample, all finite.</param>
    /// <param name="training">Known symbols for the first outputs, finite, at most the output
    /// count.</param>
    /// <param name="numTaps">Number of taps, at least 1.</param>
    /// <param name="step">Normalized step size, in [0, 2].</param>
    /// <param name="samplesPerSymbol">Input samples per output symbol, at least 1.</param>
    /// <param name="center">The tap that starts at 1, in [0, numTaps); null for (numTaps − 1)/2.</param>
    /// <param name="decision">After training, adapt to the hard decision of this modulation
    /// ("qpsk", "psk8", "psk16", "qam16", "qam64", "qam256"); null holds the taps.</param>
    /// <param name="initialTaps">The taps to start from, <paramref name="numTaps"/> finite values;
    /// null for the unit impulse at <paramref name="center"/> (ADR 0072).</param>
    public static Equalization LmsEqualizer(ReadOnlySpan<Complex> samples, ReadOnlySpan<Complex> training, int numTaps,
        double step, int samplesPerSymbol = 1, int? center = null, string? decision = null, Complex[]? initialTaps = null)
    {
        DfeEqualization r = Equalize(samples, training, numTaps, 0, step, samplesPerSymbol, center, decision, initialTaps, null, null);
        return new Equalization(r.Symbols, r.Errors, r.Taps);
    }

    /// <summary>Exponentially weighted recursive-least-squares equalizer, fractionally spaced,
    /// trained on known symbols and then on its own decisions (conventions: Synchronization, RLS
    /// equalizer; ADR 0076). Converges in a few times <paramref name="numTaps"/> symbols however
    /// the channel is conditioned.</summary>
    /// <param name="samples">The input, at least one sample, all finite.</param>
    /// <param name="training">Known symbols for the first outputs, at most the output count.</param>
    /// <param name="numTaps">Number of taps, at least 1.</param>
    /// <param name="forgetting">The forgetting factor λ, in (0, 1]; 1 is growing-window least
    /// squares.</param>
    /// <param name="delta">δ, finite and above 0, with 1/δ finite: the inverse correlation starts at I/δ.</param>
    /// <param name="samplesPerSymbol">Input samples per output symbol, at least 1.</param>
    /// <param name="center">The tap that starts at 1, in [0, numTaps); null for (numTaps − 1)/2.</param>
    /// <param name="decision">After training, adapt to the hard decision of this modulation
    /// ("qpsk", "psk8", "psk16", "qam16", "qam64", "qam256"); null holds the taps.</param>
    /// <param name="initialTaps">The taps to start from, <paramref name="numTaps"/> finite values;
    /// null for the unit impulse at <paramref name="center"/>.</param>
    public static Equalization RlsEqualizer(ReadOnlySpan<Complex> samples, ReadOnlySpan<Complex> training, int numTaps,
        double forgetting, double delta = 0.01, int samplesPerSymbol = 1, int? center = null, string? decision = null,
        Complex[]? initialTaps = null)
    {
        int c = CheckEqualizer(samples, training, numTaps, 0, samplesPerSymbol, center);
        if (!(forgetting > 0 && forgetting <= 1))
            throw new ArgumentOutOfRangeException(nameof(forgetting), forgetting, "must be in (0, 1]");
        if (!(double.IsFinite(delta) && delta > 0 && double.IsFinite(1 / delta)))
            throw new ArgumentOutOfRangeException(nameof(delta), delta, "must be finite and above 0, with 1/delta finite");
        Func<Complex, Complex>? decide = Decider(decision);
        Complex[] w;
        if (initialTaps is null)
        {
            w = new Complex[numTaps];
            w[c] = 1;
        }
        else
        {
            w = StartTaps(initialTaps, numTaps, nameof(initialTaps));
        }
        var p = new Complex[numTaps, numTaps];
        for (int i = 0; i < numTaps; i++)
            p[i, i] = 1 / delta;
        int n = (samples.Length + samplesPerSymbol - 1) / samplesPerSymbol;
        var u = new Complex[numTaps];
        var q = new Complex[numTaps];
        var g = new Complex[numTaps];
        var r = new Complex[numTaps];
        var output = new Complex[n];
        var errors = new Complex[n];
        for (int k = 0; k < n; k++)
        {
            int b = k * samplesPerSymbol + c;
            Complex y = Complex.Zero;
            for (int i = 0; i < numTaps; i++)
            {
                u[i] = b - i >= 0 && b - i < samples.Length ? samples[b - i] : Complex.Zero;
                y += w[i] * u[i];
            }
            output[k] = y;
            Complex? d = k < training.Length ? training[k] : Decide(decide, y, nameof(samples));
            if (d is not { } dk)
                continue;
            Complex e = dk - y;
            errors[k] = e;
            double power = 0;
            for (int i = 0; i < numTaps; i++)
                power += (u[i].Real * u[i].Real) + (u[i].Imaginary * u[i].Imaginary);
            if (!(power > 0))
                continue;
            Complex s = forgetting;
            for (int i = 0; i < numTaps; i++)
            {
                Complex qi = Complex.Zero;
                for (int j = 0; j < numTaps; j++)
                    qi += p[i, j] * Complex.Conjugate(u[j]);
                q[i] = qi;
            }
            for (int i = 0; i < numTaps; i++)
                s += u[i] * q[i];
            for (int i = 0; i < numTaps; i++)
            {
                g[i] = q[i] / s;
                w[i] += g[i] * e;
            }
            for (int j = 0; j < numTaps; j++)
            {
                Complex rj = Complex.Zero;
                for (int i = 0; i < numTaps; i++)
                    rj += u[i] * p[i, j];
                r[j] = rj;
            }
            for (int i = 0; i < numTaps; i++)
                for (int j = 0; j < numTaps; j++)
                    p[i, j] = (p[i, j] - (g[i] * r[j])) / forgetting;
        }
        return new Equalization(output, errors, w);
    }

    /// <summary>Blind constant-modulus equalizer, normalized, fractionally spaced; its output
    /// keeps the channel's phase (conventions: Synchronization, Constant-modulus equalizer; ADR
    /// 0074).</summary>
    /// <param name="samples">The input, at least one sample, all finite.</param>
    /// <param name="numTaps">Number of taps, at least 1.</param>
    /// <param name="step">Normalized step size, in [0, 2].</param>
    /// <param name="samplesPerSymbol">Input samples per output symbol, at least 1.</param>
    /// <param name="center">The tap that starts at 1, in [0, numTaps); null for (numTaps − 1)/2.</param>
    /// <param name="modulus">The modulus R the output is pulled to, finite and above 0:
    /// E|a|⁴ / E|a|² of the constellation.</param>
    /// <param name="initialTaps">The taps to start from, <paramref name="numTaps"/> finite values;
    /// null for the unit impulse at <paramref name="center"/>.</param>
    public static Equalization CmaEqualizer(ReadOnlySpan<Complex> samples, int numTaps, double step,
        int samplesPerSymbol = 1, int? center = null, double modulus = 1.0, Complex[]? initialTaps = null) =>
        BlindEqualizer(samples, numTaps, step, samplesPerSymbol, center, modulus, initialTaps,
            static (y, r) => y * (r - ((y.Real * y.Real) + (y.Imaginary * y.Imaginary))));

    /// <summary>Blind multimodulus equalizer, normalized, fractionally spaced: the constant-modulus
    /// loop with the error <c>re(y)(R − re(y)²) + j·im(y)(R − im(y)²)</c>, which also takes out the
    /// channel's phase to a quarter turn (conventions: Synchronization, Multimodulus equalizer; ADR
    /// 0929).</summary>
    /// <param name="samples">The input, at least one sample, all finite.</param>
    /// <param name="numTaps">Number of taps, at least 1.</param>
    /// <param name="step">Normalized step size, in [0, 2].</param>
    /// <param name="samplesPerSymbol">Input samples per output symbol, at least 1.</param>
    /// <param name="center">The tap that starts at 1, in [0, numTaps); null for (numTaps − 1)/2.</param>
    /// <param name="modulus">The modulus R each axis is pulled to, finite and above 0:
    /// E[re(a)⁴] / E[re(a)²] of the constellation (1/2 for QPSK of unit energy).</param>
    /// <param name="initialTaps">The taps to start from, <paramref name="numTaps"/> finite values;
    /// null for the unit impulse at <paramref name="center"/>.</param>
    /// <returns>The output symbols, the error each update used and the final taps.</returns>
    public static Equalization MmaEqualizer(ReadOnlySpan<Complex> samples, int numTaps, double step,
        int samplesPerSymbol = 1, int? center = null, double modulus = 0.5, Complex[]? initialTaps = null) =>
        BlindEqualizer(samples, numTaps, step, samplesPerSymbol, center, modulus, initialTaps,
            static (y, r) => new Complex(y.Real * (r - (y.Real * y.Real)), y.Imaginary * (r - (y.Imaginary * y.Imaginary))));

    private static Equalization BlindEqualizer(ReadOnlySpan<Complex> samples, int numTaps, double step,
        int samplesPerSymbol, int? center, double modulus, Complex[]? initialTaps, Func<Complex, double, Complex> error)
    {
        int c = CheckEqualizer(samples, [], numTaps, 0, samplesPerSymbol, center);
        if (!(step >= 0 && step <= 2))
            throw new ArgumentOutOfRangeException(nameof(step), step, "must be in [0, 2]");
        if (!(double.IsFinite(modulus) && modulus > 0))
            throw new ArgumentOutOfRangeException(nameof(modulus), modulus, "must be finite and above 0");
        Complex[] w;
        if (initialTaps is null)
        {
            w = new Complex[numTaps];
            w[c] = 1;
        }
        else
        {
            w = StartTaps(initialTaps, numTaps, nameof(initialTaps));
        }
        int n = (samples.Length + samplesPerSymbol - 1) / samplesPerSymbol;
        var u = new Complex[numTaps];
        var us = new Complex[numTaps];
        var output = new Complex[n];
        var errors = new Complex[n];
        for (int k = 0; k < n; k++)
        {
            int b = k * samplesPerSymbol + c;
            Complex y = Complex.Zero;
            for (int i = 0; i < numTaps; i++)
            {
                u[i] = b - i >= 0 && b - i < samples.Length ? samples[b - i] : Complex.Zero;
                y += w[i] * u[i];
            }
            output[k] = y;
            Complex e = error(y, modulus);
            errors[k] = e;
            int sk = PartExponent(u);
            double p = ScaledRegressor(u, sk, us);
            if (p > 0)
            {
                Complex ge = StepFactor(step / p, e, sk);
                for (int i = 0; i < numTaps; i++)
                    w[i] += ge * Complex.Conjugate(us[i]);
            }
        }
        return new Equalization(output, errors, w);
    }

    /// <summary>Decision-feedback equalizer: the LMS equalizer plus feedback taps on the past
    /// references, one normalized LMS update over both (conventions: Synchronization,
    /// Decision-feedback equalizer; ADR 0069).</summary>
    /// <param name="samples">The input, at least one sample, all finite.</param>
    /// <param name="training">Known symbols for the first outputs, finite, at most the output
    /// count.</param>
    /// <param name="numTaps">Number of forward taps, at least 1.</param>
    /// <param name="numFeedback">Number of feedback taps, not negative; with any, every output
    /// needs a reference (a <paramref name="decision"/>, or training for all of them).</param>
    /// <param name="step">Normalized step size, in [0, 2].</param>
    /// <param name="samplesPerSymbol">Input samples per output symbol, at least 1.</param>
    /// <param name="center">The forward tap that starts at 1, in [0, numTaps); null for
    /// (numTaps − 1)/2.</param>
    /// <param name="decision">After training, adapt to the hard decision of this modulation
    /// ("qpsk", "psk8", "psk16", "qam16", "qam64", "qam256"); null holds the taps.</param>
    /// <param name="initialTaps">The forward taps to start from, <paramref name="numTaps"/> finite
    /// values; null for the unit impulse at <paramref name="center"/> (ADR 0072).</param>
    /// <param name="initialFeedback">The feedback taps to start from, <paramref name="numFeedback"/>
    /// finite values; null for zeros.</param>
    /// <param name="phaseLoopGains">(kp, ki) of a second-order carrier loop on the forward part,
    /// finite, not negative; null for none (ADR 0073).</param>
    /// <param name="pilots">Known symbols at the pilot outputs, ⌊(N − T)/K⌋ finite values, with
    /// <paramref name="pilotInterval"/>; they are references there and correct the loop's cycle
    /// slips. Need <paramref name="phaseLoopGains"/> and <paramref name="decision"/>; null for none
    /// (ADR 0075).</param>
    /// <param name="pilotInterval">K, at least 1: output n ≥ T is a pilot when (n − T) mod K =
    /// K − 1; null for none, with <paramref name="pilots"/>.</param>
    /// <param name="slipWindow">Pilots summed per slip correction, at least 1.</param>
    /// <param name="forgetting">λ in (0, 1]: train the forward and feedback taps by recursive least
    /// squares instead of LMS (<paramref name="step"/> is then not used); null for LMS (ADR
    /// 0077).</param>
    /// <param name="delta">δ for <paramref name="forgetting"/>, finite and above 0, with 1/δ finite: the inverse
    /// correlation starts at I/δ.</param>
    public static DfeEqualization DfeEqualizer(ReadOnlySpan<Complex> samples, ReadOnlySpan<Complex> training, int numTaps,
        int numFeedback, double step, int samplesPerSymbol = 1, int? center = null, string? decision = null,
        Complex[]? initialTaps = null, Complex[]? initialFeedback = null, (double Kp, double Ki)? phaseLoopGains = null,
        Complex[]? pilots = null, int? pilotInterval = null, int slipWindow = 2, double? forgetting = null,
        double delta = 0.01) =>
        Equalize(samples, training, numTaps, numFeedback, step, samplesPerSymbol, center, decision, initialTaps, initialFeedback,
            phaseLoopGains, pilots, pilotInterval, slipWindow, forgetting, delta);

    /// <summary>The forward and feedback taps that minimize the squared error over the training,
    /// by Gaussian elimination on the normal equations (conventions: Synchronization, Least-squares
    /// equalizer taps; ADRs 0072 and 0635).</summary>
    /// <param name="samples">The input, at least one sample, all finite.</param>
    /// <param name="training">Known symbols for the first outputs, finite, at least
    /// <paramref name="numTaps"/> + <paramref name="numFeedback"/> and at most the output count.</param>
    /// <param name="numTaps">Number of forward taps, at least 1.</param>
    /// <param name="numFeedback">Number of feedback taps, not negative.</param>
    /// <param name="samplesPerSymbol">Input samples per output symbol, at least 1.</param>
    /// <param name="center">The forward tap on the output's own sample, in [0, numTaps); null for
    /// (numTaps − 1)/2.</param>
    /// <exception cref="ArgumentException">Also when the training does not determine the taps (a
    /// zero pivot).</exception>
    public static DfeTaps DfeLeastSquares(ReadOnlySpan<Complex> samples, ReadOnlySpan<Complex> training, int numTaps,
        int numFeedback, int samplesPerSymbol = 1, int? center = null)
    {
        int c = CheckEqualizer(samples, training, numTaps, numFeedback, samplesPerSymbol, center);
        int kAll = numTaps + numFeedback;
        if (training.Length < kAll)
            throw new ArgumentException("needs at least numTaps + numFeedback symbols", nameof(training));
        // Each record at its own power-of-2 scale, so no product overflows or underflows: the
        // feedback taps do not change, and the forward taps scale by 2^(ex − et) (ADR 0635).
        int ex = PartExponent(samples), et = PartExponent(training);
        samples = ScaledBy(samples, -ex);
        training = ScaledBy(training, -et);
        var g = new Complex[kAll][];
        for (int k = 0; k < kAll; k++)
            g[k] = new Complex[kAll];
        var h = new Complex[kAll];
        var v = new Complex[kAll];
        for (int n = 0; n < training.Length; n++)
        {
            int b = n * samplesPerSymbol + c;
            for (int i = 0; i < numTaps; i++)
                v[i] = b - i >= 0 && b - i < samples.Length ? samples[b - i] : Complex.Zero;
            for (int j = 1; j <= numFeedback; j++)
                v[numTaps + j - 1] = n - j >= 0 ? training[n - j] : Complex.Zero;
            for (int k = 0; k < kAll; k++)
            {
                Complex ck = Complex.Conjugate(v[k]);
                for (int l = 0; l < kAll; l++)
                    g[k][l] += ck * v[l];
                h[k] += ck * training[n];
            }
        }
        for (int k = 0; k < kAll; k++)
        {
            int r = k;
            double big = -1;
            for (int i = k; i < kAll; i++)
            {
                double mag = g[i][k].Real * g[i][k].Real + g[i][k].Imaginary * g[i][k].Imaginary;
                if (mag > big)
                {
                    r = i;
                    big = mag;
                }
            }
            if (big == 0)
                throw new ArgumentException("the training does not determine the taps", nameof(training));
            (g[k], g[r]) = (g[r], g[k]);
            (h[k], h[r]) = (h[r], h[k]);
            for (int i = k + 1; i < kAll; i++)
            {
                Complex f = g[i][k] / g[k][k];
                for (int l = k + 1; l < kAll; l++)
                    g[i][l] -= f * g[k][l];
                h[i] -= f * h[k];
            }
        }
        var th = new Complex[kAll];
        for (int k = kAll - 1; k >= 0; k--)
        {
            Complex acc = h[k];
            for (int l = k + 1; l < kAll; l++)
                acc -= g[k][l] * th[l];
            th[k] = acc / g[k][k];
        }
        Complex[] w = ScaledBy(th.AsSpan(0, numTaps), et - ex);
        return new DfeTaps(w, th[numTaps..]);
    }

    /// <summary>The exponent e with 2^e ≤ top &lt; 2^(e + 1), top the largest real or imaginary
    /// magnitude among the finite values, when that is positive; 0 otherwise (ADR 0635).</summary>
    private static int PartExponent(ReadOnlySpan<Complex> values)
    {
        double top = 0;
        foreach (Complex z in values)
            top = Math.Max(top, Math.Max(Math.Abs(z.Real), Math.Abs(z.Imaginary)));
        return top > 0 ? Math.ILogB(top) : 0;
    }

    /// <summary>Writes the regressor times 2^−<paramref name="k"/> into <paramref name="scaled"/> and
    /// returns its power P after scaling (ADR 0942).</summary>
    private static double ScaledRegressor(ReadOnlySpan<Complex> u, int k, Span<Complex> scaled)
    {
        double p = 0;
        for (int i = 0; i < u.Length; i++)
        {
            scaled[i] = new Complex(Math.ScaleB(u[i].Real, -k), Math.ScaleB(u[i].Imaginary, -k));
            p += (scaled[i].Real * scaled[i].Real) + (scaled[i].Imaginary * scaled[i].Imaginary);
        }
        return p;
    }

    /// <summary>g·e·2^−k, g = μ/P of the scaled regressor: times a scaled conj(uᵢ) it is the unscaled
    /// update (μ/P)·e·conj(uᵢ) (ADR 0942).</summary>
    private static Complex StepFactor(double g, Complex e, int k) =>
        new(StepPart(g, e.Real, k), StepPart(g, e.Imaginary, k));

    // g·v past the doubles, or under the normal doubles, though g·v·2^−k may not be: take v at [1, 2),
    // times 2^−j, and put 2^(j − k) back once (ADRs 0948, 0952).
    private static double StepPart(double g, double v, int k)
    {
        if (v == 0 || !double.IsFinite(v))
            return Math.ScaleB(g * v, -k);
        int j = Math.ILogB(v);
        return Math.ScaleB(g * Math.ScaleB(v, -j), j - k);
    }

    /// <summary>The values times 2^<paramref name="k"/>, part by part (ADR 0635).</summary>
    private static Complex[] ScaledBy(ReadOnlySpan<Complex> values, int k)
    {
        var scaled = new Complex[values.Length];
        for (int i = 0; i < values.Length; i++)
            scaled[i] = new Complex(Math.ScaleB(values[i].Real, k), Math.ScaleB(values[i].Imaginary, k));
        return scaled;
    }

    private static int CheckEqualizer(ReadOnlySpan<Complex> samples, ReadOnlySpan<Complex> training, int numTaps,
        int numFeedback, int samplesPerSymbol, int? center)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("needs at least 1 sample", nameof(samples));
        foreach (Complex z in samples)
            if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary))
                throw new ArgumentException("must be finite", nameof(samples));
        foreach (Complex z in training)
            if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary))
                throw new ArgumentException("must be finite", nameof(training));
        ArgumentOutOfRangeException.ThrowIfLessThan(numTaps, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(samplesPerSymbol, 1);
        int c = center ?? (numTaps - 1) / 2;
        if (c < 0 || c >= numTaps)
            throw new ArgumentOutOfRangeException(nameof(center), center, "must be in [0, numTaps)");
        ArgumentOutOfRangeException.ThrowIfNegative(numFeedback);
        int n = (samples.Length + samplesPerSymbol - 1) / samplesPerSymbol;
        if (training.Length > n)
            throw new ArgumentException($"must be at most {n} symbols (the output count)", nameof(training));
        return c;
    }

    private static Complex[] StartTaps(Complex[] values, int size, string name)
    {
        if (values.Length != size)
            throw new ArgumentException($"must hold {size} values", name);
        foreach (Complex z in values)
            if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary))
                throw new ArgumentException("must be finite", name);
        return (Complex[])values.Clone();
    }

    private static Func<Complex, Complex>? Decider(string? decision) => decision switch
    {
        null => null,
        "qpsk" => static y => Modulation.QpskMap(Modulation.QpskDemapHard([y]))[0],
        "psk8" => static y => Modulation.Psk8Map(Modulation.Psk8DemapHard([y]))[0],
        "psk16" => static y => Modulation.Psk16Map(Modulation.Psk16DemapHard([y]))[0],
        "qam16" => static y => Modulation.Qam16Map(Modulation.Qam16DemapHard([y]))[0],
        "qam64" => static y => Modulation.Qam64Map(Modulation.Qam64DemapHard([y]))[0],
        "qam256" => static y => Modulation.Qam256Map(Modulation.Qam256DemapHard([y]))[0],
        _ => throw new ArgumentException("must be null, qpsk, psk8, psk16, qam16, qam64 or qam256", nameof(decision)),
    };

    // a decision needs an output that is not NaN; only samples too large make one (ADR 0857)
    private static Complex? Decide(Func<Complex, Complex>? decide, Complex y, string name)
    {
        if (decide is null)
            return null;
        if (double.IsNaN(y.Real) || double.IsNaN(y.Imaginary))
            throw new ArgumentException($"{name} are too large: the equalizer output overflowed to NaN", name);
        return decide(y);
    }

    private static DfeEqualization Equalize(ReadOnlySpan<Complex> samples, ReadOnlySpan<Complex> training, int numTaps,
        int numFeedback, double step, int samplesPerSymbol, int? center, string? decision, Complex[]? initialTaps,
        Complex[]? initialFeedback, (double Kp, double Ki)? phaseLoopGains, Complex[]? pilots = null, int? pilotInterval = null,
        int slipWindow = 2, double? forgetting = null, double delta = 0.01)
    {
        if (phaseLoopGains is { } lg && !(double.IsFinite(lg.Kp) && double.IsFinite(lg.Ki) && lg.Kp >= 0 && lg.Ki >= 0))
            throw new ArgumentOutOfRangeException(nameof(phaseLoopGains), lg, "phase loop gains must be finite and not negative");
        int c = CheckEqualizer(samples, training, numTaps, numFeedback, samplesPerSymbol, center);
        if (!(step >= 0 && step <= 2))
            throw new ArgumentOutOfRangeException(nameof(step), step, "must be in [0, 2]");
        Func<Complex, Complex>? decide = Decider(decision);
        int n = (samples.Length + samplesPerSymbol - 1) / samplesPerSymbol;
        if (numFeedback > 0 && decide is null && training.Length < n)
            throw new ArgumentException("with feedback taps, needs a decision or training for every output", nameof(decision));
        if ((pilots is null) != (pilotInterval is null))
            throw new ArgumentException("pilots and pilotInterval go together", nameof(pilots));
        if (slipWindow < 1)
            throw new ArgumentOutOfRangeException(nameof(slipWindow), slipWindow, "must be at least 1");
        int kp = 0;
        Complex[] known = [];
        if (pilots is not null && pilotInterval is { } interval)
        {
            if (interval < 1)
                throw new ArgumentOutOfRangeException(nameof(pilotInterval), interval, "must be at least 1");
            if (phaseLoopGains is null || decide is null)
                throw new ArgumentException("pilots need phaseLoopGains and decision", nameof(pilots));
            kp = interval;
            known = StartTaps(pilots, Math.Max(n - training.Length, 0) / kp, nameof(pilots));
        }
        double sigma = decision switch { "psk8" => Math.PI / 4, "psk16" => Math.PI / 8, _ => Math.PI / 2 };
        int all = numTaps + numFeedback;
        Complex[,]? qm = null;
        if (forgetting is { } lam0)
        {
            if (!(lam0 > 0 && lam0 <= 1))
                throw new ArgumentOutOfRangeException(nameof(forgetting), lam0, "must be in (0, 1]");
            if (!(double.IsFinite(delta) && delta > 0 && double.IsFinite(1 / delta)))
                throw new ArgumentOutOfRangeException(nameof(delta), delta, "must be finite and above 0, with 1/delta finite");
            qm = new Complex[all, all];
            for (int i = 0; i < all; i++)
                qm[i, i] = 1 / delta;
        }
        var z = new Complex[all];
        var qv = new Complex[all];
        var gv = new Complex[all];
        var tv = new Complex[all];
        Complex sp = Complex.Zero;
        int cp = 0;
        var fb = initialFeedback is null ? new Complex[numFeedback] : StartTaps(initialFeedback, numFeedback, nameof(initialFeedback));
        var past = new Complex[numFeedback]; // past[j - 1] is d_{k-j}
        Complex[] w;
        if (initialTaps is null)
        {
            w = new Complex[numTaps];
            w[c] = Complex.One;
        }
        else
        {
            w = StartTaps(initialTaps, numTaps, nameof(initialTaps));
        }
        var u = new Complex[numTaps];
        var up = new Complex[numTaps + numFeedback];
        var ups = new Complex[numTaps + numFeedback];
        var output = new Complex[n];
        var errors = new Complex[n];
        double theta = 0, nu = 0;
        for (int k = 0; k < n; k++)
        {
            int b = k * samplesPerSymbol + c;
            Complex v = Complex.Zero;
            for (int i = 0; i < numTaps; i++)
            {
                u[i] = b - i >= 0 && b - i < samples.Length ? samples[b - i] : Complex.Zero;
                v += w[i] * u[i];
            }
            var rot = new Complex(Math.Cos(theta), -Math.Sin(theta));
            Complex y = phaseLoopGains is null ? v : v * rot;
            for (int j = 0; j < numFeedback; j++)
                y += fb[j] * past[j];
            output[k] = y;
            bool pilot = kp > 0 && k >= training.Length && (k - training.Length) % kp == kp - 1;
            Complex? d = k < training.Length ? training[k] : pilot ? known[(k - training.Length) / kp] : Decide(decide, y, nameof(samples));
            if (d is not { } r)
                continue;
            Complex e = r - y;
            errors[k] = e;
            Complex f = Complex.Zero;
            for (int j = 0; j < numFeedback; j++)
                f += fb[j] * past[j];
            u.CopyTo(up, 0);
            past.CopyTo(up, numTaps);
            int sk = PartExponent(up);
            double p = ScaledRegressor(up, sk, ups);
            if (p > 0 && qm is not null && forgetting is { } lam)
            {
                for (int i = 0; i < numTaps; i++)
                    z[i] = phaseLoopGains is null ? u[i] : u[i] * rot;
                for (int j = 0; j < numFeedback; j++)
                    z[numTaps + j] = past[j];
                Complex s = lam;
                for (int i = 0; i < all; i++)
                {
                    Complex qi = Complex.Zero;
                    for (int j = 0; j < all; j++)
                        qi += qm[i, j] * Complex.Conjugate(z[j]);
                    qv[i] = qi;
                }
                for (int i = 0; i < all; i++)
                    s += z[i] * qv[i];
                for (int i = 0; i < all; i++)
                    gv[i] = qv[i] / s;
                for (int i = 0; i < numTaps; i++)
                    w[i] += gv[i] * e;
                for (int j = 0; j < numFeedback; j++)
                    fb[j] += gv[numTaps + j] * e;
                for (int j = 0; j < all; j++)
                {
                    Complex tj = Complex.Zero;
                    for (int i = 0; i < all; i++)
                        tj += z[i] * qm[i, j];
                    tv[j] = tj;
                }
                for (int i = 0; i < all; i++)
                    for (int j = 0; j < all; j++)
                        qm[i, j] = (qm[i, j] - (gv[i] * tv[j])) / lam;
            }
            else if (p > 0)
            {
                double g = step / p;
                Complex gf = StepFactor(g, phaseLoopGains is null ? e : e * Complex.Conjugate(rot), sk);
                Complex gb = StepFactor(g, e, sk);
                for (int i = 0; i < numTaps; i++)
                    w[i] += gf * Complex.Conjugate(ups[i]);
                for (int j = 0; j < numFeedback; j++)
                    fb[j] += gb * Complex.Conjugate(ups[numTaps + j]);
            }
            if (phaseLoopGains is { } gains)
            {
                Complex q = r - f;
                Complex cc = v * rot * Complex.Conjugate(q);
                double ph = v != Complex.Zero && q != Complex.Zero ? Math.Atan2(cc.Imaginary, cc.Real) : 0;
                nu += gains.Ki * ph;
                theta += gains.Kp * ph + nu;
            }
            if (pilot)
            {
                sp += y * Complex.Conjugate(r);
                if (++cp == slipWindow)
                {
                    theta += Math.Round(Math.Atan2(sp.Imaginary, sp.Real) / sigma) * sigma;
                    sp = Complex.Zero;
                    cp = 0;
                }
            }
            if (numFeedback > 0)
            {
                Array.Copy(past, 0, past, 1, numFeedback - 1);
                past[0] = r;
            }
        }
        return new DfeEqualization(output, errors, w, fb);
    }

    private static readonly double InvSqrt42 = 1.0 / Math.Sqrt(42.0);
    private static readonly double Qam64T2 = 2.0 / Math.Sqrt(42.0);
    private static readonly double Qam64T4 = 4.0 / Math.Sqrt(42.0);
    private static readonly double Qam64T6 = 6.0 / Math.Sqrt(42.0);

    private static double Qam64Level(double v)
    {
        double a = Math.Abs(v);
        double m = 4.0 + (a < Qam64T4 ? -1.0 : 1.0) * (a > Qam64T2 && a < Qam64T6 ? 1.0 : 3.0);
        return (v < 0 ? -m : m) * InvSqrt42;
    }

    private static readonly double InvSqrt170 = 1.0 / Math.Sqrt(170.0);
    private static readonly double[] Qam256T = [.. Enumerable.Range(0, 15).Select(k => k / Math.Sqrt(170.0))]; // index k holds k/√170

    // the bits Qam256DemapHard gives, then the level Qam256Map gives them
    private static double Qam256Level(double v)
    {
        double a = Math.Abs(v);
        double[] t = Qam256T;
        double sb = a < t[8] ? -1.0 : 1.0;
        double sc = a > t[4] && a < t[12] ? -1.0 : 1.0;
        double sd = (a > t[2] && a < t[6]) || (a > t[10] && a < t[14]) ? -1.0 : 1.0;
        double m = 8.0 + sb * (4.0 + sc * (2.0 + sd));
        return (v < 0 ? -m : m) * InvSqrt170;
    }

    private static readonly double C8 = 1 / Math.Sqrt(2);
    private static readonly (double, double)[] Psk8Points =
        [(1, 0), (C8, C8), (0, 1), (-C8, C8), (-1, 0), (-C8, -C8), (0, -1), (C8, -C8)];

    // cos and sin of p·π/8 from square roots, so both languages use the same numbers
    private static readonly double C16 = Math.Sqrt(2 + Math.Sqrt(2)) / 2, S16 = Math.Sqrt(2 - Math.Sqrt(2)) / 2;
    private static readonly (double, double)[] Psk16Points =
    [
        (1, 0), (C16, S16), (C8, C8), (S16, C16), (0, 1), (-S16, C16), (-C8, C8), (-C16, S16),
        (-1, 0), (-C16, -S16), (-C8, -C8), (-S16, -C16), (0, -1), (S16, -C16), (C8, -C8), (C16, -S16),
    ];
    private static readonly double InvSqrt10 = 1.0 / Math.Sqrt(10.0);
    private static readonly double Qam16Threshold = 2.0 / Math.Sqrt(10.0);

    private static double Qam16Level(double v)
    {
        double m = Math.Abs(v) < Qam16Threshold ? 1 : 3;
        return (v >= 0 ? m : -m) * InvSqrt10;
    }

    private static CarrierRecovery CarrierLoop(ReadOnlySpan<Complex> symbols, double kp, double ki, double phase,
        Func<double, double, (double Re, double Im)> decide)
    {
        foreach (Complex z in symbols)
            if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary))
                throw new ArgumentException("must be finite", nameof(symbols));
        NotNegativeFinite(kp, nameof(kp));
        NotNegativeFinite(ki, nameof(ki));
        if (!double.IsFinite(phase))
            throw new ArgumentOutOfRangeException(nameof(phase), phase, "must be finite");
        var output = new Complex[symbols.Length];
        var phases = new double[symbols.Length];
        var errors = new double[symbols.Length];
        double phi = phase, v = 0;
        for (int k = 0; k < symbols.Length; k++)
        {
            Complex z = symbols[k];
            double c = Math.Cos(phi), s = Math.Sin(phi);
            double re = z.Real * c + z.Imaginary * s;
            double im = z.Imaginary * c - z.Real * s;
            var (dre, dim) = decide(re, im);
            double e = dre * im - dim * re;
            output[k] = new Complex(re, im);
            phases[k] = phi;
            errors[k] = e;
            v += ki * e;
            phi = phi + kp * e + v;
        }
        return new CarrierRecovery(output, phases, errors);
    }

    private static void NotNegativeFinite(double x, string name)
    {
        if (!(x >= 0 && double.IsFinite(x)))
            throw new ArgumentOutOfRangeException(name, x, "must be finite and not negative");
    }

    /// <summary>Oerder–Meyr symbol timing estimate in samples, in [0, sps): the phase of the
    /// symbol-rate line in |y|².</summary>
    /// <param name="samples">Matched-filter output, at least one sample, all finite.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 2.</param>
    public static double TimingOffset(ReadOnlySpan<Complex> samples, int samplesPerSymbol)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(samplesPerSymbol, 2);
        int scale = CheckFinite(samples, 1, nameof(samples));
        Complex s = Complex.Zero;
        for (int n = 0; n < samples.Length; n++)
        {
            Complex y = Scale(samples[n], scale);
            double p = y.Real * y.Real + y.Imaginary * y.Imaginary;
            s += p * Complex.FromPolarCoordinates(1, -2 * Math.PI * (n % samplesPerSymbol) / samplesPerSymbol);
        }
        double tau = -samplesPerSymbol * Arg(s) / (2 * Math.PI);
        if (tau < 0)
            tau += samplesPerSymbol;

        // A zero arg gives −0.0, and a result that rounds to sps is 0: both +0.0 (ADR 0970).
        return tau >= samplesPerSymbol || tau == 0 ? 0 : tau;
    }

    /// <summary>Carrier frequency offset of QPSK symbols in Hz, in (−Rs/8, Rs/8], from the mean phase
    /// step of z⁴.</summary>
    /// <param name="symbols">One complex value per symbol, at least two, all finite.</param>
    /// <param name="symbolRate">Symbol rate in Hz, positive and finite.</param>
    public static double QpskFrequencyOffset(ReadOnlySpan<Complex> symbols, double symbolRate)
    {
        Check.PositiveFinite(symbolRate, nameof(symbolRate));
        int scale = CheckFinite(symbols, 2, nameof(symbols));
        Complex s = Complex.Zero, prev = Fourth(Scale(symbols[0], scale));
        for (int k = 1; k < symbols.Length; k++)
        {
            Complex w = Fourth(Scale(symbols[k], scale));
            s += w * Complex.Conjugate(prev);
            prev = w;
        }
        double a = Arg(s), t = a * symbolRate;

        // The offset is at most Rs/8: where arg(S)·Rs is past the doubles, scale first (ADR 0967).
        return double.IsInfinity(t) ? a * (symbolRate / 8) / Math.PI : t / (8 * Math.PI);
    }

    /// <summary>Carrier frequency offset in Hz, in (−Rs/(2p), Rs/(2p)], from the peak of the
    /// spectrum of zᵖ (conventions: Synchronization; ADR 0049). Works for any constellation whose
    /// p-th power has a non-zero mean: QPSK and 16-QAM at 4, 8-PSK at 8.</summary>
    /// <param name="symbols">One complex value per symbol, at least two, all finite.</param>
    /// <param name="symbolRate">Symbol rate in Hz, positive and finite.</param>
    /// <param name="power">The power p, from 1 to 16.</param>
    public static double PowerFrequencyOffset(ReadOnlySpan<Complex> symbols, double symbolRate, int power)
    {
        Check.PositiveFinite(symbolRate, nameof(symbolRate));
        ArgumentOutOfRangeException.ThrowIfLessThan(power, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(power, 16);
        int scale = CheckFinite(symbols, 2, nameof(symbols));
        int n = symbols.Length;
        var w = new Complex[n];
        for (int k = 0; k < n; k++)
        {
            Complex z = Scale(symbols[k], scale), v = z;
            for (int j = 1; j < power; j++)
                v *= z;
            w[k] = v;
        }
        int big = 1;
        while (big < 4 * n)
            big *= 2;
        var padded = new Complex[big];
        w.CopyTo(padded, 0);
        Complex[] spectrum = Spectral.Fft(padded);
        int i = 0;
        double best = 0;
        for (int b = 0; b < big; b++)
        {
            double p = spectrum[b].Real * spectrum[b].Real + spectrum[b].Imaginary * spectrum[b].Imaginary;
            if (p > best)
            {
                best = p;
                i = b;
            }
        }
        if (!(best > 0))
            return 0;
        if (i > big / 2)
            i -= big;
        double lo = (i - 1) / (double)big, hi = (i + 1) / (double)big;
        for (int step = 0; step < 60; step++)
        {
            double m = (lo + hi) / 2;
            if (Slope(w, m) > 0)
                lo = m;
            else
                hi = m;
        }
        double nu = (lo + hi) / 2;
        if (nu > 0.5)
            nu -= 1;
        else if (nu <= -0.5)
            nu += 1;
        return nu * symbolRate / power;
    }

    /// <summary>S.re·T.im − S.im·T.re with S = Σ w[k]·e^{−j2πνk}, T = Σ k·w[k]·e^{−j2πνk}: the sign
    /// of the periodogram's slope at ν.</summary>
    private static double Slope(Complex[] w, double nu)
    {
        Complex s = Complex.Zero, t = Complex.Zero;
        for (int k = 0; k < w.Length; k++)
        {
            double a = -2 * Math.PI * nu * k;
            Complex v = w[k] * new Complex(Math.Cos(a), Math.Sin(a));
            s += v;
            t += k * v;
        }
        return s.Real * t.Imaginary - s.Imaginary * t.Real;
    }

    /// <summary>Carrier phase of QPSK symbols in radians, in (−π/4, π/4]; the true phase is this
    /// plus a multiple of π/2.</summary>
    /// <param name="symbols">One complex value per symbol, at least one, all finite.</param>
    public static double QpskPhaseOffset(ReadOnlySpan<Complex> symbols)
    {
        int scale = CheckFinite(symbols, 1, nameof(symbols));
        Complex s = Complex.Zero;
        foreach (var z in symbols)
            s += Fourth(Scale(z, scale));
        return Arg(-s) / 4;
    }

    /// <summary>QPSK carrier phase of each block of <paramref name="blockSymbols"/> symbols,
    /// unwrapped in steps of π/2: the first is in (−π/4, π/4], each later one within π/4 of the one
    /// before. A last, shorter block is included.</summary>
    /// <param name="symbols">One complex value per symbol, at least one, all finite.</param>
    /// <param name="blockSymbols">Symbols per block, at least 1.</param>
    public static double[] QpskBlockPhases(ReadOnlySpan<Complex> symbols, int blockSymbols)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(blockSymbols, 1);
        CheckFinite(symbols, 1, nameof(symbols));
        var phases = new double[(symbols.Length + blockSymbols - 1) / blockSymbols];
        for (int b = 0; b < phases.Length; b++)
        {
            int start = b * blockSymbols;
            double phi = QpskPhaseOffset(symbols.Slice(start, Math.Min(blockSymbols, symbols.Length - start)));
            if (b > 0)
                phi += Math.PI / 2 * Math.Round((phases[b - 1] - phi) / (Math.PI / 2));
            phases[b] = phi;
        }
        return phases;
    }

    /// <summary>Carrier phase of 8-PSK symbols in radians, in (−π/8, π/8]; the true phase is this
    /// plus a multiple of π/4 (conventions: Synchronization; ADR 0051).</summary>
    /// <param name="symbols">One complex value per symbol, at least one, all finite.</param>
    public static double Psk8PhaseOffset(ReadOnlySpan<Complex> symbols)
    {
        int scale = CheckFinite(symbols, 1, nameof(symbols));
        Complex s = Complex.Zero;
        foreach (var z in symbols)
        {
            Complex z4 = Fourth(Scale(z, scale));
            s += z4 * z4;
        }
        return Arg(s) / 8;
    }

    /// <summary>8-PSK carrier phase of each block of <paramref name="blockSymbols"/> symbols,
    /// unwrapped in steps of π/4: the first is in (−π/8, π/8], each later one within π/8 of the one
    /// before. A last, shorter block is included.</summary>
    /// <param name="symbols">One complex value per symbol, at least one, all finite.</param>
    /// <param name="blockSymbols">Symbols per block, at least 1.</param>
    public static double[] Psk8BlockPhases(ReadOnlySpan<Complex> symbols, int blockSymbols)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(blockSymbols, 1);
        CheckFinite(symbols, 1, nameof(symbols));
        var phases = new double[(symbols.Length + blockSymbols - 1) / blockSymbols];
        for (int b = 0; b < phases.Length; b++)
        {
            int start = b * blockSymbols;
            double phi = Psk8PhaseOffset(symbols.Slice(start, Math.Min(blockSymbols, symbols.Length - start)));
            if (b > 0)
                phi += Math.PI / 4 * Math.Round((phases[b - 1] - phi) / (Math.PI / 4));
            phases[b] = phi;
        }
        return phases;
    }

    /// <summary>Carrier phase of 16-PSK symbols in radians, in (−π/16, π/16]; the true phase is
    /// this plus a multiple of π/8 (conventions: Synchronization; ADR 0784).</summary>
    /// <param name="symbols">One complex value per symbol, at least one, all finite.</param>
    public static double Psk16PhaseOffset(ReadOnlySpan<Complex> symbols)
    {
        int scale = CheckFinite(symbols, 1, nameof(symbols));
        Complex s = Complex.Zero;
        foreach (var z in symbols)
        {
            Complex z4 = Fourth(Scale(z, scale));
            Complex z8 = z4 * z4;
            s += z8 * z8;
        }
        return Arg(s) / 16;
    }

    /// <summary>16-PSK carrier phase of each block of <paramref name="blockSymbols"/> symbols,
    /// unwrapped in steps of π/8: the first is in (−π/16, π/16], each later one within π/16 of
    /// the one before. A last, shorter block is included (conventions: Synchronization;
    /// ADR 0784).</summary>
    /// <param name="symbols">One complex value per symbol, at least one, all finite.</param>
    /// <param name="blockSymbols">Symbols per block, at least 1.</param>
    public static double[] Psk16BlockPhases(ReadOnlySpan<Complex> symbols, int blockSymbols)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(blockSymbols, 1);
        CheckFinite(symbols, 1, nameof(symbols));
        var phases = new double[(symbols.Length + blockSymbols - 1) / blockSymbols];
        for (int b = 0; b < phases.Length; b++)
        {
            int start = b * blockSymbols;
            double phi = Psk16PhaseOffset(symbols.Slice(start, Math.Min(blockSymbols, symbols.Length - start)));
            if (b > 0)
                phi += Math.PI / 8 * Math.Round((phases[b - 1] - phi) / (Math.PI / 8));
            phases[b] = phi;
        }
        return phases;
    }

    private static Complex Fourth(Complex z)
    {
        Complex z2 = z * z;
        return z2 * z2;
    }

    /// <summary>Phase in (−π, π]; 0 for an exact zero.</summary>
    private static double Arg(Complex s)
    {
        if (s == Complex.Zero)
            return 0;
        double a = Math.Atan2(s.Imaginary, s.Real);
        return a == -Math.PI ? Math.PI : a;
    }

    /// <summary>Checks the length and that every value is finite; returns the power of two that
    /// brings the largest component into [0.5, 1). The estimates do not depend on scale, and the
    /// exact scaling keeps |z|⁴ from overflowing or underflowing.</summary>
    // the exponent e that puts the largest part in [1/2, 1) times 2^e: a factor 2^e would overflow
    // for subnormal values (ADR 0887)
    private static int CheckFinite(ReadOnlySpan<Complex> x, int minimum, string name)
    {
        if (x.Length < minimum)
            throw new ArgumentException($"needs at least {minimum} value(s)", name);
        double m = 0;
        foreach (var z in x)
        {
            if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary))
                throw new ArgumentException("values must be finite", name);
            m = Math.Max(m, Math.Max(Math.Abs(z.Real), Math.Abs(z.Imaginary)));
        }
        return m > 0 ? -(Math.ILogB(m) + 1) : 0;
    }

    private static Complex Scale(Complex z, int e) => new(Math.ScaleB(z.Real, e), Math.ScaleB(z.Imaginary, e));
}
