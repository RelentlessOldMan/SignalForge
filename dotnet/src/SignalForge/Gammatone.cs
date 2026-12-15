namespace SignalForge;

public static partial class Dsp
{
    /// <summary>Sampled gammatone impulse response <c>t^(N−1)·exp(−2π b ERB t)·cos(2π f_c t)</c>,
    /// scaled to unit gain at <c>f_c</c> (conventions: FIR filters, Gammatone; ADR 0161).</summary>
    /// <param name="centerFrequency">The center frequency in Hz, above 0 and below half the sample rate.</param>
    /// <param name="sampleRate">Sample rate in Hz, finite and positive.</param>
    /// <param name="length">Number of taps, at least 1.</param>
    /// <param name="order">The filter order <c>N</c>, at least 1.</param>
    /// <param name="bandwidthFactor">The factor <c>b</c> on the ERB, finite and positive.</param>
    /// <returns>The taps.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the response is zero at the center frequency.</exception>
    public static double[] Gammatone(double centerFrequency, double sampleRate, int length, int order = 4, double bandwidthFactor = 1.019)
    {
        if (!(double.IsFinite(sampleRate) && sampleRate > 0))
            throw new ArgumentException("sampleRate must be finite and positive", nameof(sampleRate));
        if (!(double.IsFinite(centerFrequency) && centerFrequency > 0 && centerFrequency < sampleRate / 2))
            throw new ArgumentOutOfRangeException(nameof(centerFrequency), "need 0 < centerFrequency < sampleRate/2");
        if (length < 1)
            throw new ArgumentOutOfRangeException(nameof(length), "length must be at least 1");
        if (order < 1)
            throw new ArgumentOutOfRangeException(nameof(order), "order must be at least 1");
        if (!(double.IsFinite(bandwidthFactor) && bandwidthFactor > 0))
            throw new ArgumentOutOfRangeException(nameof(bandwidthFactor), "bandwidthFactor must be finite and positive");
        // in sample time, t = n/fs: the factor fs^(1−N) cancels in the gain, and the envelope
        // n^(N−1)·exp(−a n) is taken relative to its largest tap, m, in logs (ADR 0846)
        double a = 2 * Math.PI * bandwidthFactor * (Units.ErbBandwidth(centerFrequency) / sampleRate);
        double w = 2 * Math.PI * (centerFrequency / sampleRate);
        int first = order == 1 ? 0 : 1;
        double peak = order - 1 >= a * (length - 1) ? length - 1.0 : (order - 1) / a;
        int m = Math.Max(first, (int)Math.Floor(peak));
        if (m + 1 < length && order > 1 && (order - 1) * Math.Log((m + 1.0) / m) > a)
            m++;
        var taps = new double[length];
        double re = 0, im = 0;
        for (int n = 0; n < length; n++)
        {
            double env = 0;
            if (n == m)
                env = 1;
            else if (n >= first)
                env = Math.Exp((order == 1 ? 0 : (order - 1) * Math.Log((double)n / m)) - a * (n - m));
            double g = env * Math.Cos(w * n);
            taps[n] = g;
            re += g * Math.Cos(w * n);
            im += g * Math.Sin(w * n);
        }
        double gain = Math.Sqrt(re * re + im * im);
        if (!(gain > 0))
            throw new ArgumentException("the response is zero at centerFrequency; use a longer length", nameof(length));
        for (int n = 0; n < length; n++)
            taps[n] /= gain;
        return taps;
    }
}
