namespace SignalForge;

/// <summary>Rise time, settling time, overshoot and undershoot of a step (conventions: Step response; ADR 0714).</summary>
/// <param name="RiseTime">Seconds from the first reach of the low level to the first reach of the high level; NaN if the
/// high level is never reached.</param>
/// <param name="SettlingTime">Seconds until the response enters the band about the final value for good; NaN if the
/// last sample is outside it.</param>
/// <param name="Overshoot">How far the response goes past the final value, as a fraction of the step.</param>
/// <param name="Undershoot">How far the response goes past the initial value away from the final one, as a fraction of
/// the step.</param>
/// <param name="Peak">The sample furthest along the step (the first if tied), in the samples' units.</param>
/// <param name="PeakTime">The time of <paramref name="Peak"/> in seconds.</param>
public sealed record StepResponse(double RiseTime, double SettlingTime, double Overshoot, double Undershoot, double Peak,
    double PeakTime);

public static partial class Measurements
{
    /// <summary>Rise time, settling time, overshoot and undershoot of a step from <paramref name="initial"/> to
    /// <paramref name="final"/>, times interpolated between samples (conventions: Step response; ADR 0714).</summary>
    /// <param name="samples">Finite real samples, at least 2.</param>
    /// <param name="sampleRate">Samples per second, finite and positive.</param>
    /// <param name="initial">The value before the step; null for the first sample.</param>
    /// <param name="final">The value after the step; null for the last sample. It must differ from the initial
    /// value.</param>
    /// <param name="settlingBand">The half-width of the settling band as a fraction of the step, finite and
    /// positive.</param>
    /// <param name="riseLow">The low rise level as a fraction of the step, above 0.</param>
    /// <param name="riseHigh">The high rise level, above <paramref name="riseLow"/> and at most 1.</param>
    /// <returns>The metrics; times in seconds, NaN for an event that does not happen.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a sample is so far from the step that its
    /// fraction of it is not a double.</exception>
    public static StepResponse StepResponse(ReadOnlySpan<double> samples, double sampleRate, double? initial = null,
        double? final = null, double settlingBand = 0.02, double riseLow = 0.1, double riseHigh = 0.9)
    {
        int n = samples.Length;
        if (n < 2)
            throw new ArgumentException("there must be at least two samples", nameof(samples));
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        if (!double.IsFinite(sampleRate) || sampleRate <= 0)
            throw new ArgumentOutOfRangeException(nameof(sampleRate), "sampleRate must be finite and positive");
        double y0 = initial ?? samples[0], yf = final ?? samples[n - 1];
        if (!double.IsFinite(y0))
            throw new ArgumentException("initial must be finite", nameof(initial));
        if (!double.IsFinite(yf))
            throw new ArgumentException("final must be finite", nameof(final));
        if (!double.IsFinite(settlingBand) || settlingBand <= 0)
            throw new ArgumentOutOfRangeException(nameof(settlingBand), "settlingBand must be finite and positive");
        if (!(riseLow > 0 && riseLow < riseHigh && riseHigh <= 1))
            throw new ArgumentOutOfRangeException(nameof(riseLow), "the rise levels must satisfy 0 < riseLow < riseHigh <= 1");
        if (yf == y0)
            throw new ArgumentException("final must differ from initial", nameof(final));
        double[] s = StepFractions(samples, y0, yf);

        double rise = FirstReach(s, riseHigh, sampleRate) - FirstReach(s, riseLow, sampleRate);
        int last = n - 1;
        while (last >= 0 && Math.Abs(s[last] - 1.0) <= settlingBand)
            last--;
        double settle;
        if (last < 0)
            settle = 0;
        else if (last == n - 1)
            settle = double.NaN;
        else
        {
            double edge = s[last] > 1.0 ? 1.0 + settlingBand : 1.0 - settlingBand;
            settle = (last + Crossing(s[last], s[last + 1], edge)) / sampleRate;
        }
        int peak = 0;
        double low = s[0];
        for (int k = 1; k < n; k++)
        {
            if (s[k] > s[peak])
                peak = k;
            low = Math.Min(low, s[k]);
        }
        return new StepResponse(rise, settle, Math.Max(0, s[peak] - 1.0), Math.Max(0, -low), samples[peak],
            peak / sampleRate);
    }

    /// <summary>Each sample's fraction of the step from <paramref name="y0"/> to <paramref name="yf"/> (conventions:
    /// Step response).</summary>
    private static double[] StepFractions(ReadOnlySpan<double> samples, double y0, double yf)
    {
        int n = samples.Length;
        double step = yf - y0;
        var s = new double[n];
        bool overflow = !double.IsFinite(step);
        for (int k = 0; k < n; k++)
        {
            s[k] = samples[k] - y0;
            overflow |= !double.IsFinite(s[k]);
        }
        if (overflow)
        {
            // a difference overflowed, so an operand is near the double range: halving costs only a subnormal's
            // lowest bit, far below the rounding of a difference that large
            step = yf / 2 - y0 / 2;
            for (int k = 0; k < n; k++)
                s[k] = samples[k] / 2 - y0 / 2;
        }
        for (int k = 0; k < n; k++)
        {
            s[k] /= step;
            if (!double.IsFinite(s[k]))
                throw new ArgumentException("the samples are too far from the step for its fraction to be a double",
                    nameof(samples));
        }
        return s;
    }

    /// <summary>How far along the segment from <paramref name="a"/> to <paramref name="b"/> it meets
    /// <paramref name="level"/>, from halves if <c>b - a</c> overflows.</summary>
    private static double Crossing(double a, double b, double level)
    {
        double span = b - a;
        return double.IsInfinity(span) ? (level / 2 - a / 2) / (b / 2 - a / 2) : (level - a) / span;
    }

    /// <summary>Seconds until <paramref name="s"/> first reaches <paramref name="level"/>, interpolated; 0 at
    /// <c>s[0]</c>, NaN if never.</summary>
    private static double FirstReach(double[] s, double level, double sampleRate)
    {
        if (s[0] >= level)
            return 0;
        for (int k = 1; k < s.Length; k++)
        {
            if (s[k] >= level)
                return (k - 1 + Crossing(s[k - 1], s[k], level)) / sampleRate;
        }
        return double.NaN;
    }
}
