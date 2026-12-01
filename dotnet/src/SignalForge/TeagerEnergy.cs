using System.Numerics;

namespace SignalForge;

public static partial class Measurements
{
    /// <summary>The Teager-Kaiser energy <c>|x[n]|² − Re(x[n−1]·conj x[n+1])</c>, <c>N − 2</c>
    /// values (conventions: Teager-Kaiser energy; ADR 0188).</summary>
    /// <param name="samples">Complex samples, finite, at least three.</param>
    /// <returns>The energy for <c>n = 1 … N−2</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] TeagerEnergy(ReadOnlySpan<Complex> samples)
    {
        if (samples.Length < 3)
            throw new ArgumentException("samples must hold at least three values", nameof(samples));
        foreach (Complex v in samples)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        // Times 2^-e first, psi times 2^(2e) at the end, so no square leaves the doubles before
        // the difference (ADR 0663).
        double top = 0;
        foreach (Complex v in samples)
            top = Math.Max(top, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        int shift = top > 0 ? Math.ILogB(top) : 0;
        var x = new Complex[samples.Length];
        for (int n = 0; n < x.Length; n++)
            x[n] = new Complex(Math.ScaleB(samples[n].Real, -shift), Math.ScaleB(samples[n].Imaginary, -shift));
        var psi = new double[samples.Length - 2];
        for (int n = 1; n < samples.Length - 1; n++)
        {
            Complex m = x[n];
            psi[n - 1] = Math.ScaleB(m.Real * m.Real + m.Imaginary * m.Imaginary - (x[n - 1] * Complex.Conjugate(x[n + 1])).Real, 2 * shift);
        }
        return psi;
    }

    /// <summary>The Teager-Kaiser energy <c>x[n]² − x[n−1]·x[n+1]</c>, <c>N − 2</c> values
    /// (conventions: Teager-Kaiser energy; ADR 0188).</summary>
    /// <param name="samples">Real samples, finite, at least three.</param>
    /// <returns>The energy for <c>n = 1 … N−2</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] TeagerEnergy(ReadOnlySpan<double> samples)
    {
        if (samples.Length < 3)
            throw new ArgumentException("samples must hold at least three values", nameof(samples));
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        double top = 0;
        foreach (double v in samples)
            top = Math.Max(top, Math.Abs(v));
        int shift = top > 0 ? Math.ILogB(top) : 0;
        samples = ScaledByPowerOf2(samples); // psi times 2^(2 shift) at the end (ADR 0663)
        var psi = new double[samples.Length - 2];
        for (int n = 1; n < samples.Length - 1; n++)
            psi[n - 1] = Math.ScaleB(samples[n] * samples[n] - samples[n - 1] * samples[n + 1], 2 * shift);
        return psi;
    }
}
