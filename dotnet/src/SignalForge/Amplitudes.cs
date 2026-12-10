using System.Numerics;

namespace SignalForge;

public static partial class Spectral
{
    /// <summary>The complex amplitudes of exponentials at the given frequencies that fit real samples best in least
    /// squares, time 0 at the first sample (conventions: exponential amplitudes; ADR 0679).</summary>
    /// <param name="samples">Finite samples, at least as many as frequencies.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite, at least one, no two of them aliases of each other.</param>
    /// <returns>One amplitude per frequency, in their order; a real cosine needs both <c>+f</c> and <c>−f</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or two frequencies are aliases.</exception>
    public static Complex[] ExponentialAmplitudes(ReadOnlySpan<double> samples, double sampleRate, ReadOnlySpan<double> frequencies) =>
        ExponentialAmplitudes((ReadOnlySpan<Complex>)ToComplex(samples), sampleRate, frequencies);

    /// <summary>The complex amplitudes of exponentials at the given frequencies that fit complex samples best in
    /// least squares, time 0 at the first sample (conventions: exponential amplitudes; ADR 0679).</summary>
    /// <param name="samples">Finite samples, at least as many as frequencies.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite, at least one, no two of them aliases of each other.</param>
    /// <returns>One amplitude per frequency, in their order.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or two frequencies are aliases.</exception>
    public static Complex[] ExponentialAmplitudes(ReadOnlySpan<Complex> samples, double sampleRate, ReadOnlySpan<double> frequencies)
    {
        double top = 0;
        foreach (Complex s in samples)
        {
            if (!double.IsFinite(s.Real) || !double.IsFinite(s.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
            top = Math.Max(top, Math.Max(Math.Abs(s.Real), Math.Abs(s.Imaginary)));
        }
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        CheckFrequencies(frequencies);
        int n = samples.Length, k = frequencies.Length;
        if (k > n)
            throw new ArgumentException("there must be at least as many samples as frequencies", nameof(samples));
        for (int i = 0; i < k; i++)
        {
            for (int j = 0; j < i; j++)
            {
                double d = Math.Abs(frequencies[i] % sampleRate - frequencies[j] % sampleRate);
                if (d == 0 || d == sampleRate)
                    throw new ArgumentException("two frequencies are aliases of each other (ADR 0679)", nameof(frequencies));
            }
        }
        if (top == 0)
            return new Complex[k];
        int e = Math.ILogB(top);
        var a = new Complex[n, k];
        var steer = new Complex[n];
        for (int j = 0; j < k; j++)
        {
            ConjugateSteering(frequencies[j], sampleRate, steer);
            for (int i = 0; i < n; i++)
                a[i, j] = Complex.Conjugate(steer[i]);
        }
        var b = new Complex[n];
        for (int i = 0; i < n; i++)
            b[i] = new Complex(Math.ScaleB(samples[i].Real, -e), Math.ScaleB(samples[i].Imaginary, -e));
        Complex[] result = LeastSquares(a, b) ?? throw new ArgumentException("the fit is singular (ADR 0679)", nameof(frequencies));
        for (int j = 0; j < k; j++)
            result[j] = new Complex(Math.ScaleB(result[j].Real, e), Math.ScaleB(result[j].Imaginary, e));
        return result;
    }

    /// <summary>The least-squares solution of <c>a·x = b</c> (<c>a</c> n × k, n ≥ k) by Householder QR, or null if a
    /// diagonal entry of <c>R</c> is at most <paramref name="tiny"/> times the largest (exactly 0 by default);
    /// <paramref name="a"/> and <paramref name="b"/> are overwritten (ADRs 0679, 0680 and 0797).</summary>
    internal static Complex[]? LeastSquares(Complex[,] a, Complex[] b, double tiny = 0)
    {
        int n = a.GetLength(0), k = a.GetLength(1);
        var result = new Complex[k];
        // Qᴴ applied to a and b in place, leaving R above the diagonal of a.
        var v = new Complex[n];
        for (int j = 0; j < k; j++)
        {
            double norm = 0;
            for (int i = j; i < n; i++)
                norm += a[i, j].Real * a[i, j].Real + a[i, j].Imaginary * a[i, j].Imaginary;
            norm = Math.Sqrt(norm);
            if (norm == 0)
                continue;
            Complex x0 = a[j, j];
            Complex alpha = -(x0 == Complex.Zero ? 1 : x0 / Complex.Abs(x0)) * norm;
            double vv = 0;
            for (int i = j; i < n; i++)
            {
                v[i] = a[i, j] - (i == j ? alpha : Complex.Zero);
                vv += v[i].Real * v[i].Real + v[i].Imaginary * v[i].Imaginary;
            }
            if (vv == 0)
                continue;
            for (int c = j; c < k; c++)
            {
                Complex dot = Complex.Zero;
                for (int i = j; i < n; i++)
                    dot += Complex.Conjugate(v[i]) * a[i, c];
                dot *= 2 / vv;
                for (int i = j; i < n; i++)
                    a[i, c] -= dot * v[i];
            }
            Complex db = Complex.Zero;
            for (int i = j; i < n; i++)
                db += Complex.Conjugate(v[i]) * b[i];
            db *= 2 / vv;
            for (int i = j; i < n; i++)
                b[i] -= db * v[i];
        }
        double largest = 0;
        for (int j = 0; j < k; j++)
            largest = Math.Max(largest, Complex.Abs(a[j, j]));
        for (int j = k - 1; j >= 0; j--)
        {
            Complex s = b[j];
            for (int c = j + 1; c < k; c++)
                s -= a[j, c] * result[c];
            if (Complex.Abs(a[j, j]) <= tiny * largest)
                return null;
            result[j] = s / a[j, j];
        }
        return result;
    }
}
