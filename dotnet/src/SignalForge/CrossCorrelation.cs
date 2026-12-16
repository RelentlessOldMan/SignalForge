using System.Numerics;

namespace SignalForge;

public static partial class Dsp
{
    /// <summary><c>r[k] = Σ x[n+k]·y[n]</c> for lags <c>−(M−1) … N−1</c>, lag 0 at index
    /// <c>M − 1</c>, unscaled (conventions: Cross-correlation; ADR 0190).</summary>
    /// <param name="x">Real samples, finite, not empty.</param>
    /// <param name="y">Real samples, finite, not empty.</param>
    /// <returns><c>N + M − 1</c> values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] CrossCorrelation(ReadOnlySpan<double> x, ReadOnlySpan<double> y)
    {
        CheckCorrelationInputs(x.Length, y.Length);
        double bigX = 0, bigY = 0;
        foreach (double v in x)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("x must be finite", nameof(x));
            bigX = Math.Max(bigX, Math.Abs(v));
        }
        foreach (double v in y)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("y must be finite", nameof(y));
            bigY = Math.Max(bigY, Math.Abs(v));
        }
        // x over 2^sx and y over 2^sy, exactly, so no product or sum passes the doubles or loses
        // digits below them; each lag is scaled back by 2^(sx + sy) once (ADR 0832)
        int sx = CorrelationScale(bigX), sy = CorrelationScale(bigY);
        double[] a = [.. x], b = [.. y];
        for (int i = 0; i < a.Length; i++)
            a[i] = Math.ScaleB(a[i], -sx);
        for (int i = 0; i < b.Length; i++)
            b[i] = Math.ScaleB(b[i], -sy);
        int m = b.Length;
        var r = new double[a.Length + m - 1];
        for (int i = 0; i < r.Length; i++)
        {
            int k = i - (m - 1);
            double s = 0;
            for (int n = Math.Max(0, -k); n < m && n + k < a.Length; n++)
                s += a[n + k] * b[n];
            r[i] = Math.ScaleB(s, sx + sy);
        }
        return r;
    }

    /// <summary>The narrowband ambiguity function, one row per Doppler frequency f in cycles per
    /// sample and one column per lag <c>−(N−1) … N−1</c>, lag 0 at column <c>N − 1</c> (conventions:
    /// Ambiguity function; ADR 0916): <c>A[f, k] = Σ x[n+k]·exp(j2πf(n+k))·conj(x[n])</c>, the
    /// <see cref="CrossCorrelation(ReadOnlySpan{Complex}, ReadOnlySpan{Complex})"/> of the
    /// Doppler-shifted signal with the signal, unscaled.</summary>
    /// <param name="samples">The samples, finite, not empty.</param>
    /// <param name="frequencies">The Doppler frequencies in cycles per sample, finite, not
    /// empty.</param>
    /// <returns>One row of <c>2N − 1</c> values per frequency.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[][] AmbiguityFunction(ReadOnlySpan<Complex> samples, ReadOnlySpan<double> frequencies)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        foreach (Complex v in samples)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        if (frequencies.IsEmpty)
            throw new ArgumentException("frequencies must not be empty", nameof(frequencies));
        foreach (double f in frequencies)
        {
            if (!double.IsFinite(f))
                throw new ArgumentException("frequencies must be finite", nameof(frequencies));
        }
        var rows = new Complex[frequencies.Length][];
        var shifted = new Complex[samples.Length];
        for (int row = 0; row < rows.Length; row++)
        {
            for (int n = 0; n < samples.Length; n++)
            {
                // the phase in turns, reduced to [0, 1) before the angle is formed
                double turns = frequencies[row] * n;
                turns -= Math.Floor(turns);
                double angle = 2 * Math.PI * turns;
                shifted[n] = samples[n] * new Complex(Math.Cos(angle), Math.Sin(angle));
            }
            rows[row] = CrossCorrelation(shifted, samples);
        }
        return rows;
    }

    /// <summary>The ambiguity function of real samples; see
    /// <see cref="AmbiguityFunction(ReadOnlySpan{Complex}, ReadOnlySpan{double})"/>.</summary>
    /// <param name="samples">The samples, finite, not empty.</param>
    /// <param name="frequencies">The Doppler frequencies in cycles per sample, finite, not
    /// empty.</param>
    /// <returns>One row of <c>2N − 1</c> values per frequency.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[][] AmbiguityFunction(ReadOnlySpan<double> samples, ReadOnlySpan<double> frequencies)
    {
        var z = new Complex[samples.Length];
        for (int i = 0; i < z.Length; i++)
            z[i] = samples[i];
        return AmbiguityFunction(z, frequencies);
    }

    /// <summary><c>r[k] = Σ x[n+k]·conj(y[n])</c> for lags <c>−(M−1) … N−1</c>, lag 0 at index
    /// <c>M − 1</c>, unscaled (conventions: Cross-correlation; ADR 0190).</summary>
    /// <param name="x">Complex samples, finite, not empty.</param>
    /// <param name="y">Complex samples, finite, not empty.</param>
    /// <returns><c>N + M − 1</c> values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] CrossCorrelation(ReadOnlySpan<Complex> x, ReadOnlySpan<Complex> y)
    {
        CheckCorrelationInputs(x.Length, y.Length);
        double bigX = 0, bigY = 0;
        foreach (Complex v in x)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("x must be finite", nameof(x));
            bigX = Math.Max(bigX, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        }
        foreach (Complex v in y)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("y must be finite", nameof(y));
            bigY = Math.Max(bigY, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        }
        // x over 2^sx and y over 2^sy, exactly, so no product or sum passes the doubles or loses
        // digits below them; each lag is scaled back by 2^(sx + sy) once (ADR 0832)
        int sx = CorrelationScale(bigX), sy = CorrelationScale(bigY);
        var a = new Complex[x.Length];
        for (int i = 0; i < a.Length; i++)
            a[i] = new Complex(Math.ScaleB(x[i].Real, -sx), Math.ScaleB(x[i].Imaginary, -sx));
        var b = new Complex[y.Length];
        for (int i = 0; i < b.Length; i++)
            b[i] = new Complex(Math.ScaleB(y[i].Real, -sy), Math.ScaleB(y[i].Imaginary, -sy));
        int m = b.Length;
        var r = new Complex[a.Length + m - 1];
        for (int i = 0; i < r.Length; i++)
        {
            int k = i - (m - 1);
            Complex s = Complex.Zero;
            for (int n = Math.Max(0, -k); n < m && n + k < a.Length; n++)
                s += a[n + k] * Complex.Conjugate(b[n]);
            r[i] = new Complex(Math.ScaleB(s.Real, sx + sy), Math.ScaleB(s.Imaginary, sx + sy));
        }
        return r;
    }

    private static void CheckCorrelationInputs(int x, int y)
    {
        if (x == 0)
            throw new ArgumentException("x must not be empty", nameof(x));
        if (y == 0)
            throw new ArgumentException("y must not be empty", nameof(y));
    }
}
