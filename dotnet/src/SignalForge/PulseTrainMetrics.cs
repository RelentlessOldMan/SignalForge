namespace SignalForge;

/// <summary>The edges of a train of pulses, its period, width and duty cycle, and each edge's transition time
/// (conventions: Pulse train metrics; ADRs 0718, 0722).</summary>
/// <param name="RisingEdges">Seconds from the first sample to each rising edge's mid-level crossing.</param>
/// <param name="FallingEdges">Seconds from the first sample to each falling edge's mid-level crossing.</param>
/// <param name="Period">The mean seconds between rising edges; NaN with fewer than 2.</param>
/// <param name="Width">The mean seconds from a rising edge to the next falling edge; NaN if there is no such
/// pair.</param>
/// <param name="DutyCycle"><paramref name="Width"/> over <paramref name="Period"/>.</param>
/// <param name="RiseTimes">Seconds each rising edge takes from the low to the high level, one per rising edge; NaN
/// for an edge already above the low level at the first sample.</param>
/// <param name="FallTimes">Seconds each falling edge takes from the high to the low level, one per falling edge; NaN
/// for an edge already below the high level at the first sample.</param>
public sealed record PulseTrainMetrics(double[] RisingEdges, double[] FallingEdges, double Period, double Width,
    double DutyCycle, double[] RiseTimes, double[] FallTimes);

public static partial class Measurements
{
    /// <summary>The mid-level edges of a train of pulses from <paramref name="baseLevel"/> to
    /// <paramref name="topLevel"/>, with hysteresis between <paramref name="low"/> and <paramref name="high"/>, and
    /// the train's period, mean width and duty cycle, and each edge's rise or fall time (conventions: Pulse train
    /// metrics; ADRs 0718, 0722).</summary>
    /// <param name="samples">Finite real samples, at least 2.</param>
    /// <param name="sampleRate">Samples per second, finite and positive.</param>
    /// <param name="baseLevel">The level between pulses; null for the low state level.</param>
    /// <param name="topLevel">The level of the pulses; null for the high state level. It must differ from the base
    /// level.</param>
    /// <param name="low">The level, as a fraction of the pulse, a falling edge must go below; above 0.</param>
    /// <param name="mid">The level whose crossings time the edges, above <paramref name="low"/>.</param>
    /// <param name="high">The level a rising edge must reach, above <paramref name="mid"/> and at most 1.</param>
    /// <returns>The edges and the train's metrics, in seconds.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, the samples are all equal when a level
    /// defaults, or a sample is so far from the pulse that its fraction of it is not a double.</exception>
    public static PulseTrainMetrics PulseTrainMetrics(ReadOnlySpan<double> samples, double sampleRate,
        double? baseLevel = null, double? topLevel = null, double low = 0.1, double mid = 0.5, double high = 0.9)
    {
        if (samples.Length < 2)
            throw new ArgumentException("there must be at least two samples", nameof(samples));
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        if (!double.IsFinite(sampleRate) || sampleRate <= 0)
            throw new ArgumentOutOfRangeException(nameof(sampleRate), "sampleRate must be finite and positive");
        if (baseLevel is double b0 && !double.IsFinite(b0))
            throw new ArgumentException("baseLevel must be finite", nameof(baseLevel));
        if (topLevel is double t0 && !double.IsFinite(t0))
            throw new ArgumentException("topLevel must be finite", nameof(topLevel));
        if (!(low > 0 && low < mid && mid < high && high <= 1))
            throw new ArgumentOutOfRangeException(nameof(low), "the levels must satisfy 0 < low < mid < high <= 1");
        double y0, y1;
        if (baseLevel is double givenBase && topLevel is double givenTop)
        {
            (y0, y1) = (givenBase, givenTop);
        }
        else
        {
            StateLevels states = StateLevels(samples);
            (y0, y1) = (baseLevel ?? states.Low, topLevel ?? states.High);
        }
        if (y1 == y0)
            throw new ArgumentException("topLevel must differ from baseLevel", nameof(topLevel));
        double[] s = StepFractions(samples, y0, y1);
        var rising = new List<double>();
        var falling = new List<double>();
        var rises = new List<double>();
        var falls = new List<double>();
        bool startHigh = s[0] >= mid, up = startHigh;
        double cross = double.NaN;
        // in samples, the edge's last crossing of the level it leaves: low for a rise, high for a fall
        double start = double.NaN;
        for (int k = 1; k < s.Length; k++)
        {
            double a = s[k - 1], b = s[k];
            if (!up)
            {
                if (a < low && low <= b)
                    start = k - 1 + Crossing(a, b, low);
                if (a < mid && mid <= b)
                    cross = (k - 1 + Crossing(a, b, mid)) / sampleRate;
                if (b >= high)
                {
                    rising.Add(cross);
                    rises.Add((k - 1 + Crossing(a, b, high) - start) / sampleRate);
                    up = true;
                }
            }
            else
            {
                if (a >= high && high > b)
                    start = k - 1 + Crossing(a, b, high);
                if (a >= mid && mid > b)
                    cross = (k - 1 + Crossing(a, b, mid)) / sampleRate;
                if (b < low)
                {
                    falling.Add(cross);
                    falls.Add((k - 1 + Crossing(a, b, low) - start) / sampleRate);
                    up = false;
                }
            }
        }
        double period = rising.Count > 1 ? (rising[^1] - rising[0]) / (rising.Count - 1) : double.NaN;
        // a record that starts high has its first falling edge before its first rising edge
        int skip = startHigh ? 1 : 0;
        int pairs = Math.Min(rising.Count, Math.Max(falling.Count - skip, 0));
        double total = 0;
        for (int i = 0; i < pairs; i++)
            total += falling[i + skip] - rising[i];
        double width = pairs > 0 ? total / pairs : double.NaN;
        return new PulseTrainMetrics([.. rising], [.. falling], period, width, width / period, [.. rises], [.. falls]);
    }
}
