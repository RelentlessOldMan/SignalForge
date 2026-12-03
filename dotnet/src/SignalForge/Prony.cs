using System.Numerics;

namespace SignalForge;

/// <summary>A sum of complex exponentials <c>x[n] = Σ_k Amplitudes[k]·Poles[k]ⁿ</c> (conventions: Prony's method;
/// ADR 0711).</summary>
/// <param name="Poles">The poles, in ascending angle in (−π, π], ties by ascending magnitude.</param>
/// <param name="Amplitudes">The complex amplitude of each pole, in the same order.</param>
public sealed record PronyModel(Complex[] Poles, Complex[] Amplitudes);

public static partial class Spectral
{
    /// <summary>The <paramref name="order"/> poles and complex amplitudes of the sum of exponentials that fits real
    /// samples, by least-squares linear prediction (conventions: Prony's method; ADR 0711).</summary>
    /// <param name="samples">Finite samples, at least 2·<paramref name="order"/>.</param>
    /// <param name="order">The number of poles, at least 1.</param>
    /// <returns>The poles and amplitudes; a pole within 2⁻³⁰·|z| of the real axis is real.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the samples do not determine the model
    /// (all 0, for one).</exception>
    public static PronyModel Prony(ReadOnlySpan<double> samples, int order)
    {
        var x = new Complex[samples.Length];
        for (int i = 0; i < x.Length; i++)
            x[i] = samples[i];
        return Prony(x, order, true);
    }

    /// <summary>The <paramref name="order"/> poles and complex amplitudes of the sum of exponentials that fits
    /// complex samples, by least-squares linear prediction (conventions: Prony's method; ADR 0711).</summary>
    /// <param name="samples">Finite samples, at least 2·<paramref name="order"/>.</param>
    /// <param name="order">The number of poles, at least 1.</param>
    /// <returns>The poles and amplitudes.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the samples do not determine the model
    /// (all 0, for one).</exception>
    public static PronyModel Prony(ReadOnlySpan<Complex> samples, int order) => Prony(samples.ToArray(), order, false);

    private static PronyModel Prony(Complex[] samples, int order, bool real)
    {
        Complex[] x = samples;
        ArgumentOutOfRangeException.ThrowIfLessThan(order, 1);
        int n = x.Length, p = order;
        if (n < 2 * p)
            throw new ArgumentException("there must be at least 2·order samples", nameof(samples));
        double top = 0;
        foreach (Complex v in x)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
            top = Math.Max(top, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        }
        int e = top > 0 ? Math.ILogB(top) : 0;
        var z = new Complex[n];
        for (int i = 0; i < n; i++)
            z[i] = new Complex(Math.ScaleB(x[i].Real, -e), Math.ScaleB(x[i].Imaginary, -e));
        // row r holds x[r + p − 1], …, x[r]; the prediction is x[r + p] + Σ a_k x[r + p − k] = 0
        var lagged = new Complex[n - p, p];
        var rhs = new Complex[n - p];
        for (int r = 0; r < n - p; r++)
        {
            for (int k = 1; k <= p; k++)
                lagged[r, k - 1] = z[r + p - k];
            rhs[r] = -z[r + p];
        }
        Complex[] a = LeastSquares(lagged, rhs) ?? throw Undetermined(nameof(samples));
        var comp = new Complex[p, p];
        for (int j = 0; j < p; j++)
            comp[0, j] = -a[j];
        for (int i = 1; i < p; i++)
            comp[i, i - 1] = Complex.One;
        Complex[] poles = GeneralEigenvalues(comp);
        if (real)
        {
            // Real samples: within rounding of the real axis is real, as for ESPRIT (ADR 0670).
            for (int k = 0; k < p; k++)
            {
                if (Math.Abs(poles[k].Imaginary) <= Math.ScaleB(Complex.Abs(poles[k]), -30))
                    poles[k] = new Complex(poles[k].Real, 0);
            }
        }
        Array.Sort(poles, (u, v) =>
        {
            int c = PoleAngle(u).CompareTo(PoleAngle(v));
            return c != 0 ? c : Complex.Abs(u).CompareTo(Complex.Abs(v));
        });
        var powers = new Complex[n, p];
        for (int k = 0; k < p; k++)
            powers[0, k] = Complex.One;
        for (int i = 1; i < n; i++)
        {
            for (int k = 0; k < p; k++)
                powers[i, k] = powers[i - 1, k] * poles[k];
        }
        Complex[] h = LeastSquares(powers, z) ?? throw Undetermined(nameof(samples));
        for (int k = 0; k < p; k++)
            h[k] = new Complex(Math.ScaleB(h[k].Real, e), Math.ScaleB(h[k].Imaginary, e));
        return new PronyModel(poles, h);
    }

    /// <summary>The angle of a pole in (−π, π], −π reported as π.</summary>
    private static double PoleAngle(Complex z)
    {
        double a = Math.Atan2(z.Imaginary, z.Real);
        return a == -Math.PI ? Math.PI : a;
    }

    private static ArgumentException Undetermined(string paramName) =>
        new("the samples do not determine the model (ADR 0711)", paramName);
}
