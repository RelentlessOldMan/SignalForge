using System.Numerics;

namespace SignalForge;

/// <summary>Levinson-Durbin on a real autocorrelation (conventions: Pulse shaping, Linear prediction; ADR 0149).</summary>
/// <param name="Coefficients">The prediction-error filter, <c>a[0] = 1</c>, <c>order + 1</c> taps.</param>
/// <param name="Reflection">The reflection coefficients <c>k_1 … k_p</c>.</param>
/// <param name="Error">The final prediction error.</param>
public sealed record Levinson(double[] Coefficients, double[] Reflection, double Error);

/// <summary>Levinson-Durbin on a complex autocorrelation (conventions: Pulse shaping, Linear prediction; ADR 0149).</summary>
/// <param name="Coefficients">The prediction-error filter, <c>a[0] = 1</c>, <c>order + 1</c> taps.</param>
/// <param name="Reflection">The reflection coefficients <c>k_1 … k_p</c>.</param>
/// <param name="Error">The final prediction error, real.</param>
public sealed record ComplexLevinson(Complex[] Coefficients, Complex[] Reflection, double Error);

/// <summary>The Schur recursion on a real autocorrelation (conventions: Schur recursion; ADR 0221).</summary>
/// <param name="Reflection">The reflection coefficients <c>k_1 … k_p</c>.</param>
/// <param name="Error">The final prediction error.</param>
public sealed record Schur(double[] Reflection, double Error);

/// <summary>The Schur recursion on a complex autocorrelation (conventions: Schur recursion; ADR 0221).</summary>
/// <param name="Reflection">The reflection coefficients <c>k_1 … k_p</c>.</param>
/// <param name="Error">The final prediction error, real.</param>
public sealed record ComplexSchur(Complex[] Reflection, double Error);

/// <summary>Burg prediction errors and Akaike's criteria for orders <c>0 … max_order</c> (conventions: AR order selection; ADR 0206).</summary>
/// <param name="Errors">The prediction error <c>σ²_p</c> at each order, <c>σ²_0 = mean |x|²</c>.</param>
/// <param name="Fpe">The final prediction error <c>σ²_p·(N + p + 1)/(N − p − 1)</c>.</param>
/// <param name="Aic">The information criterion <c>N·ln σ²_p + 2p</c>.</param>
/// <param name="FpeOrder">The order minimizing the FPE, the lowest on a tie.</param>
/// <param name="AicOrder">The order minimizing the AIC, the lowest on a tie.</param>
public sealed record ArOrderSelection(double[] Errors, double[] Fpe, double[] Aic, int FpeOrder, int AicOrder);

/// <summary>How <see cref="Dsp.Autocorrelation(ReadOnlySpan{double}, int?, CorrelationScaling)"/> scales each lag (conventions: Pulse shaping, Autocorrelation; ADR 0148).</summary>
public enum CorrelationScaling
{
    /// <summary>Each lag over <c>N</c>.</summary>
    Biased,

    /// <summary>Lag <c>k</c> over <c>N − k</c>.</summary>
    Unbiased,

    /// <summary>The raw sums.</summary>
    None,
}

/// <summary>Convolution, upsampling, root-raised-cosine pulse shaping, FIR and IIR design and
/// response, resampling. Definitions in docs/conventions.md (Pulse shaping, FIR filters, IIR
/// filters, Resampling).</summary>
public static partial class Dsp
{
    /// <summary><c>r[k] = Σ x[n+k]·x[n]</c> for lags <c>0 … maxLag</c>, scaled (conventions: Pulse
    /// shaping, Autocorrelation; ADR 0148).</summary>
    /// <param name="samples">Real samples, at least one, finite.</param>
    /// <param name="maxLag">The last lag, 0 to <c>N − 1</c>; <c>N − 1</c> when null.</param>
    /// <param name="scaling">How each lag is scaled.</param>
    /// <returns>The lags 0 to <paramref name="maxLag"/>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Autocorrelation(ReadOnlySpan<double> samples, int? maxLag = null, CorrelationScaling scaling = CorrelationScaling.Biased)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("needs at least one sample", nameof(samples));
        double big = 0;
        foreach (double v in samples)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite", nameof(samples));
            big = Math.Max(big, Math.Abs(v));
        }
        // maxLag after the samples, as Python checks them (ADR 0834)
        int top = CorrelationLags(samples.Length, maxLag, scaling);
        // the samples over 2^s, exactly, so no product or sum passes the doubles or loses digits
        // below them; each lag is scaled back by 2^(2s) once (ADR 0827)
        int s = CorrelationScale(big);
        double[] x = [.. samples];
        for (int i = 0; i < x.Length; i++)
            x[i] = Math.ScaleB(x[i], -s);
        var r = new double[top + 1];
        for (int k = 0; k <= top; k++)
        {
            double sum = 0;
            for (int n = 0; n + k < x.Length; n++)
                sum += x[n + k] * x[n];
            r[k] = Math.ScaleB(sum / CorrelationDivisor(x.Length, k, scaling), 2 * s);
        }
        return r;
    }

    /// <summary><c>r[k] = Σ x[n+k]·conj(x[n])</c> for lags <c>0 … maxLag</c>, scaled (conventions:
    /// Pulse shaping, Autocorrelation; ADR 0148).</summary>
    /// <param name="samples">Complex samples, at least one, finite.</param>
    /// <param name="maxLag">The last lag, 0 to <c>N − 1</c>; <c>N − 1</c> when null.</param>
    /// <param name="scaling">How each lag is scaled.</param>
    /// <returns>The lags 0 to <paramref name="maxLag"/>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] Autocorrelation(ReadOnlySpan<Complex> samples, int? maxLag = null, CorrelationScaling scaling = CorrelationScaling.Biased)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("needs at least one sample", nameof(samples));
        double big = 0;
        foreach (Complex v in samples)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("samples must be finite", nameof(samples));
            big = Math.Max(big, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        }
        // maxLag after the samples, as Python checks them (ADR 0834)
        int top = CorrelationLags(samples.Length, maxLag, scaling);
        // the samples over 2^s, exactly, so no product or sum passes the doubles or loses digits
        // below them; each lag is scaled back by 2^(2s) once (ADR 0827)
        int s = CorrelationScale(big);
        var x = new Complex[samples.Length];
        for (int i = 0; i < x.Length; i++)
            x[i] = new Complex(Math.ScaleB(samples[i].Real, -s), Math.ScaleB(samples[i].Imaginary, -s));
        var r = new Complex[top + 1];
        for (int k = 0; k <= top; k++)
        {
            double re = 0, im = 0;
            for (int n = 0; n + k < x.Length; n++)
            {
                Complex a = x[n + k], b = x[n];
                re += a.Real * b.Real + a.Imaginary * b.Imaginary;
                im += a.Imaginary * b.Real - a.Real * b.Imaginary;
            }
            double d = CorrelationDivisor(x.Length, k, scaling);
            r[k] = new Complex(Math.ScaleB(re / d, 2 * s), Math.ScaleB(im / d, 2 * s));
        }
        return r;
    }

    // The power of 2 the samples are divided by: the largest part's exponent when it passes 250,
    // else 0, so the lags are bit for bit the unscaled ones wherever they could not overflow or
    // lose digits (ADR 0827).
    private static int CorrelationScale(double big)
    {
        int e = big > 0 ? Math.ILogB(big) : 0;
        return Math.Abs(e) > 250 ? e : 0;
    }

    /// <summary>Levinson-Durbin: the order-<paramref name="order"/> prediction-error filter
    /// <c>e[n] = Σ a[j]·x[n−j]</c>, <c>a[0] = 1</c>, from a real autocorrelation (conventions:
    /// Pulse shaping, Linear prediction; ADR 0149).</summary>
    /// <param name="r">Lags 0 and up, at least <c>order + 1</c>, finite, <c>r[0] &gt; 0</c>.</param>
    /// <param name="order">The filter order, at least 1.</param>
    /// <returns>The filter, the reflection coefficients and the final error.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or <paramref name="r"/> is not positive definite.</exception>
    public static Levinson Levinson(ReadOnlySpan<double> r, int order)
    {
        Complex[] lags = new Complex[r.Length];
        for (int i = 0; i < r.Length; i++)
            lags[i] = r[i];
        var c = Levinson((ReadOnlySpan<Complex>)lags, order);
        return new Levinson([.. c.Coefficients.Select(v => v.Real)], [.. c.Reflection.Select(v => v.Real)], c.Error);
    }

    /// <summary>Levinson-Durbin: the order-<paramref name="order"/> prediction-error filter
    /// <c>e[n] = Σ a[j]·x[n−j]</c>, <c>a[0] = 1</c>, from a complex autocorrelation with
    /// <c>r[−k] = conj r[k]</c> (conventions: Pulse shaping, Linear prediction; ADR 0149).</summary>
    /// <param name="r">Lags 0 and up, at least <c>order + 1</c>, finite, <c>r[0]</c> real and positive.</param>
    /// <param name="order">The filter order, at least 1.</param>
    /// <returns>The filter, the reflection coefficients and the final error.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or <paramref name="r"/> is not positive definite.</exception>
    public static ComplexLevinson Levinson(ReadOnlySpan<Complex> r, int order)
    {
        foreach (Complex v in r)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("r must be finite", nameof(r));
        }
        if (order < 1)
            throw new ArgumentOutOfRangeException(nameof(order), "order must be at least 1");
        if (r.Length < order + 1)
            throw new ArgumentException("r must have at least order + 1 lags", nameof(r));
        if (r[0].Imaginary != 0)
            throw new ArgumentException("r[0] must be real", nameof(r));
        if (!(r[0].Real > 0))
            throw new ArgumentException("r[0] must be positive", nameof(r));
        // the lags over 2^s of their largest part, exactly: the filter and reflections do not
        // change with scale, so no product a[j]·r[m−j] leaves the doubles, and the error is scaled
        // back once (ADR 0821)
        double top = 0;
        foreach (Complex v in r)
            top = Math.Max(top, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        int s = Math.ILogB(top);
        var lags = new Complex[r.Length];
        for (int i = 0; i < lags.Length; i++)
            lags[i] = new Complex(Math.ScaleB(r[i].Real, -s), Math.ScaleB(r[i].Imaginary, -s));
        double error = lags[0].Real;
        var a = new Complex[order + 1];
        var k = new Complex[order];
        a[0] = 1;
        var previous = new Complex[order + 1];
        for (int m = 1; m <= order; m++)
        {
            Complex acc = lags[m];
            for (int j = 1; j < m; j++)
                acc += a[j] * lags[m - j];
            Complex km = -acc / error;
            if (!(Complex.Abs(km) < 1))
                throw new ArgumentException("r is not positive definite: a reflection coefficient has |k| >= 1", nameof(r));
            Array.Copy(a, previous, m);
            for (int j = 1; j < m; j++)
                a[j] = previous[j] + km * Complex.Conjugate(previous[m - j]);
            a[m] = km;
            k[m - 1] = km;
            error *= 1 - (km.Real * km.Real + km.Imaginary * km.Imaginary);
        }
        return new ComplexLevinson(a, k, Math.ScaleB(error, s));
    }

    /// <summary>Burg's method: the order-<paramref name="order"/> prediction-error filter fitted to
    /// the forward and backward prediction errors of real samples (conventions: Burg AR fit;
    /// ADR 0205).</summary>
    /// <param name="samples">Finite samples, more than <paramref name="order"/>, not perfectly predictable.</param>
    /// <param name="order">The filter order, at least 1 and below the input length.</param>
    /// <returns>The filter, the reflection coefficients and the final error.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Levinson Burg(ReadOnlySpan<double> samples, int order)
    {
        Complex[] x = new Complex[samples.Length];
        for (int i = 0; i < samples.Length; i++)
            x[i] = samples[i];
        var c = Burg((ReadOnlySpan<Complex>)x, order);
        return new Levinson([.. c.Coefficients.Select(v => v.Real)], [.. c.Reflection.Select(v => v.Real)], c.Error);
    }

    /// <summary>Burg's method: the order-<paramref name="order"/> prediction-error filter fitted to
    /// the forward and backward prediction errors of complex samples (conventions: Burg AR fit;
    /// ADR 0205).</summary>
    /// <param name="samples">Finite samples, more than <paramref name="order"/>, not perfectly predictable.</param>
    /// <param name="order">The filter order, at least 1 and below the input length.</param>
    /// <returns>The filter, the reflection coefficients and the final error.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static ComplexLevinson Burg(ReadOnlySpan<Complex> samples, int order)
    {
        foreach (Complex v in samples)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        int n = samples.Length;
        if (order < 1)
            throw new ArgumentOutOfRangeException(nameof(order), "order must be at least 1");
        if (order >= n)
            throw new ArgumentException("order must be below the input length", nameof(order));
        // at a power-of-2 scale where no square leaves the doubles; the error is scaled back at the
        // end, +inf or 0 past them (ADR 0686)
        var f = Spectral.UnitScaled(samples.ToArray(), out int e);
        var b = (Complex[])f.Clone();
        var a = new Complex[order + 1];
        var k = new Complex[order];
        a[0] = 1;
        double error = 0;
        foreach (Complex v in f)
            error += (v.Real * v.Real) + (v.Imaginary * v.Imaginary);
        error /= n;
        var previous = new Complex[order + 1];
        for (int stage = 1; stage <= order; stage++)
        {
            int len = n - stage;
            Complex cross = Complex.Zero;
            double energy = 0;
            for (int i = 0; i < len; i++)
            {
                Complex fw = f[i + 1], bw = b[i];
                cross += fw * Complex.Conjugate(bw);
                energy += (fw.Real * fw.Real) + (fw.Imaginary * fw.Imaginary) + (bw.Real * bw.Real) + (bw.Imaginary * bw.Imaginary);
            }
            if (!(energy > 0))
                throw new ArgumentException("the prediction errors vanish: the record is perfectly predictable", nameof(samples));
            Complex km = -2.0 * cross / energy;
            if (!(Complex.Abs(km) < 1))
                throw new ArgumentException("a reflection coefficient has |k| >= 1: the record is predictable", nameof(samples));
            for (int i = 0; i < len; i++)
            {
                Complex fw = f[i + 1], bw = b[i];
                f[i] = fw + (km * bw);
                b[i] = bw + (Complex.Conjugate(km) * fw);
            }
            Array.Copy(a, previous, stage);
            for (int j = 1; j < stage; j++)
                a[j] = previous[j] + (km * Complex.Conjugate(previous[stage - j]));
            a[stage] = km;
            k[stage - 1] = km;
            error *= 1 - ((km.Real * km.Real) + (km.Imaginary * km.Imaginary));
        }
        return new ComplexLevinson(a, k, Math.ScaleB(error, 2 * e));
    }

    /// <summary>Akaike's FPE and AIC from the Burg errors of real samples, orders
    /// <c>0 … maxOrder</c> (conventions: AR order selection; ADR 0206).</summary>
    /// <param name="samples">Finite samples, at least <c>maxOrder + 2</c>, not perfectly predictable.</param>
    /// <param name="maxOrder">The highest order, at least 1 and at most the input length minus 2.</param>
    /// <returns>The errors, both criteria and the order minimizing each.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static ArOrderSelection ArOrderSelection(ReadOnlySpan<double> samples, int maxOrder)
    {
        Complex[] x = new Complex[samples.Length];
        for (int i = 0; i < samples.Length; i++)
            x[i] = samples[i];
        return ArOrderSelection((ReadOnlySpan<Complex>)x, maxOrder);
    }

    /// <summary>Akaike's FPE and AIC from the Burg errors of complex samples, orders
    /// <c>0 … maxOrder</c> (conventions: AR order selection; ADR 0206).</summary>
    /// <param name="samples">Finite samples, at least <c>maxOrder + 2</c>, not perfectly predictable.</param>
    /// <param name="maxOrder">The highest order, at least 1 and at most the input length minus 2.</param>
    /// <returns>The errors, both criteria and the order minimizing each.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static ArOrderSelection ArOrderSelection(ReadOnlySpan<Complex> samples, int maxOrder)
    {
        foreach (Complex v in samples)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        int n = samples.Length;
        if (maxOrder < 1)
            throw new ArgumentOutOfRangeException(nameof(maxOrder), "max_order must be at least 1");
        if (maxOrder > n - 2)
            throw new ArgumentException("max_order must be at most the input length minus 2", nameof(maxOrder));
        ComplexLevinson fit = Burg(samples, maxOrder);
        // everything at a power-of-2 scale where no square leaves the doubles, then scaled back; the
        // AIC is ln of the scaled error plus 2e ln 2 where the error itself is not normal (ADR 0686)
        Complex[] c = Spectral.UnitScaled(samples.ToArray(), out int e);
        var scaled = new double[maxOrder + 1];
        foreach (Complex v in c)
            scaled[0] += (v.Real * v.Real) + (v.Imaginary * v.Imaginary);
        scaled[0] /= n;
        for (int p = 1; p <= maxOrder; p++)
        {
            Complex k = fit.Reflection[p - 1];
            scaled[p] = scaled[p - 1] * (1 - ((k.Real * k.Real) + (k.Imaginary * k.Imaginary)));
        }
        var errors = new double[maxOrder + 1];
        var fpe = new double[maxOrder + 1];
        var aic = new double[maxOrder + 1];
        var scaledFpe = new double[maxOrder + 1];
        int fpeOrder = 0, aicOrder = 0;
        for (int p = 0; p <= maxOrder; p++)
        {
            errors[p] = Math.ScaleB(scaled[p], 2 * e);
            scaledFpe[p] = scaled[p] * (n + p + 1) / (n - p - 1);
            fpe[p] = Math.ScaleB(scaledFpe[p], 2 * e);
            double ln = double.IsNormal(errors[p]) ? Math.Log(errors[p]) : Math.Log(scaled[p]) + (2 * e * Math.Log(2));
            aic[p] = (n * ln) + (2 * p);
            if (scaledFpe[p] < scaledFpe[fpeOrder])
                fpeOrder = p;
            if (aic[p] < aic[aicOrder])
                aicOrder = p;
        }
        return new ArOrderSelection(errors, fpe, aic, fpeOrder, aicOrder);
    }

    /// <summary>The cepstrum <c>c_0 … c_{num−1}</c> of the all-pole model <c>σ/A(z)</c> with real
    /// coefficients: the series of <c>ln(σ/A)</c> (conventions: LPC cepstrum; ADR 0207).</summary>
    /// <param name="coefficients">The prediction-error filter, finite, <c>a[0] = 1</c>.</param>
    /// <param name="error">The prediction error <c>σ²</c>, positive and finite.</param>
    /// <param name="numCoefficients">How many cepstral coefficients, at least 1.</param>
    /// <returns><c>c_0 = ½ ln σ²</c> and the following coefficients.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] LpcCepstrum(ReadOnlySpan<double> coefficients, double error, int numCoefficients)
    {
        Complex[] a = new Complex[coefficients.Length];
        for (int i = 0; i < coefficients.Length; i++)
            a[i] = coefficients[i];
        return [.. LpcCepstrum((ReadOnlySpan<Complex>)a, error, numCoefficients).Select(v => v.Real)];
    }

    /// <summary>The cepstrum <c>c_0 … c_{num−1}</c> of the all-pole model <c>σ/A(z)</c> with complex
    /// coefficients: the series of <c>ln(σ/A)</c> (conventions: LPC cepstrum; ADR 0207).</summary>
    /// <param name="coefficients">The prediction-error filter, finite, <c>a[0] = 1</c>.</param>
    /// <param name="error">The prediction error <c>σ²</c>, positive and finite.</param>
    /// <param name="numCoefficients">How many cepstral coefficients, at least 1.</param>
    /// <returns><c>c_0 = ½ ln σ²</c> and the following coefficients.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] LpcCepstrum(ReadOnlySpan<Complex> coefficients, double error, int numCoefficients)
    {
        if (coefficients.IsEmpty)
            throw new ArgumentException("coefficients must not be empty", nameof(coefficients));
        foreach (Complex v in coefficients)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("coefficients must be finite", nameof(coefficients));
        }
        if (coefficients[0] != Complex.One)
            throw new ArgumentException("coefficients[0] must be 1", nameof(coefficients));
        Check.PositiveFinite(error, nameof(error));
        if (numCoefficients < 1)
            throw new ArgumentOutOfRangeException(nameof(numCoefficients), "num_coefficients must be at least 1");
        int p = coefficients.Length - 1;
        var c = new Complex[numCoefficients];
        c[0] = 0.5 * Math.Log(error);
        for (int n = 1; n < numCoefficients; n++)
        {
            Complex acc = n <= p ? -coefficients[n] : Complex.Zero;
            for (int k = Math.Max(1, n - p); k < n; k++)
                acc -= k * c[k] * coefficients[n - k] / n;
            c[n] = acc;
        }
        return c;
    }

    /// <summary>The <c>p</c> line spectral frequencies of a real minimum-phase prediction-error
    /// filter, in radians per sample, ascending (conventions: Line spectral frequencies;
    /// ADR 0208).</summary>
    /// <param name="coefficients">The filter, finite, <c>a[0] = 1</c>, order at least 1.</param>
    /// <returns>The angles in <c>(0, π)</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the filter is not minimum phase.</exception>
    public static double[] LineSpectralFrequencies(ReadOnlySpan<double> coefficients)
    {
        if (coefficients.IsEmpty)
            throw new ArgumentException("coefficients must not be empty", nameof(coefficients));
        foreach (double v in coefficients)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("coefficients must be finite", nameof(coefficients));
        }
        if (coefficients[0] != 1)
            throw new ArgumentException("coefficients[0] must be 1", nameof(coefficients));
        int p = coefficients.Length - 1;
        if (p < 1)
            throw new ArgumentException("the filter must have order at least 1", nameof(coefficients));
        var ext = new double[p + 2];
        coefficients.CopyTo(ext);
        var sym = new double[p + 2];
        var anti = new double[p + 2];
        var shifts = new double[p + 2];
        for (int j = 0; j < p + 2; j++)
        {
            sym[j] = ext[j] + ext[p + 1 - j];
            anti[j] = ext[j] - ext[p + 1 - j];
            shifts[j] = ((p + 1) / 2.0) - j;
        }
        int grid = 256 * (p + 1);
        var roots = new List<double>();
        foreach (bool cosine in new[] { true, false })
        {
            double[] poly = cosine ? sym : anti;
            bool Above(double w)
            {
                double acc = 0;
                for (int j = 0; j < poly.Length; j++)
                    acc += poly[j] * (cosine ? Math.Cos(w * shifts[j]) : Math.Sin(w * shifts[j]));
                return acc > 0;
            }
            double prevW = Math.PI / grid;
            bool prev = Above(prevW);
            for (int i = 2; i < grid; i++)
            {
                double w = Math.PI * i / grid;
                bool now = Above(w);
                if (now != prev)
                {
                    double lo = prevW, hi = w;
                    for (int it = 0; it < 200; it++)
                    {
                        double mid = 0.5 * (lo + hi);
                        if (mid == lo || mid == hi)
                            break;
                        if (Above(mid) == prev)
                            lo = mid;
                        else
                            hi = mid;
                    }
                    roots.Add(0.5 * (lo + hi));
                }
                prevW = w;
                prev = now;
            }
        }
        if (roots.Count != p)
            throw new ArgumentException("the filter is not minimum phase: found other than order roots", nameof(coefficients));
        roots.Sort();
        return [.. roots];
    }

    /// <summary>The prediction-error filter whose line spectral frequencies are
    /// <paramref name="frequencies"/>, the inverse of <see cref="LineSpectralFrequencies"/>
    /// (conventions: LSF to prediction filter; ADR 0209).</summary>
    /// <param name="frequencies">Finite angles in <c>(0, π)</c>, strictly ascending, at least one.</param>
    /// <returns>The filter, <c>a[0] = 1</c>, one tap more than there are frequencies.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] LsfToLpc(ReadOnlySpan<double> frequencies)
    {
        if (frequencies.IsEmpty)
            throw new ArgumentException("frequencies must not be empty", nameof(frequencies));
        foreach (double v in frequencies)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("frequencies must be finite", nameof(frequencies));
        }
        if (!(frequencies[0] > 0 && frequencies[^1] < Math.PI))
            throw new ArgumentException("frequencies must lie in (0, pi)", nameof(frequencies));
        for (int i = 1; i < frequencies.Length; i++)
        {
            if (!(frequencies[i] > frequencies[i - 1]))
                throw new ArgumentException("frequencies must be strictly ascending", nameof(frequencies));
        }
        int p = frequencies.Length;
        double[] polyP = p % 2 == 0 ? [1.0, 1.0] : [1.0];
        double[] polyQ = p % 2 == 0 ? [1.0, -1.0] : [1.0, 0.0, -1.0];
        for (int i = 0; i < p; i++)
        {
            double[] factor = [1.0, -2.0 * Math.Cos(frequencies[i]), 1.0];
            if (i % 2 == 0)
                polyP = PolyMultiply(polyP, factor);
            else
                polyQ = PolyMultiply(polyQ, factor);
        }
        var a = new double[p + 1];
        for (int j = 0; j <= p; j++)
            a[j] = 0.5 * (polyP[j] + polyQ[j]);
        return a;
    }

    private static double[] PolyMultiply(double[] x, double[] y)
    {
        var z = new double[x.Length + y.Length - 1];
        for (int i = 0; i < x.Length; i++)
        {
            for (int j = 0; j < y.Length; j++)
                z[i + j] += x[i] * y[j];
        }
        return z;
    }

    /// <summary>The prediction-error filter of real reflection coefficients, by the step-up
    /// recursion (conventions: Reflection coefficients and prediction filters; ADR 0210).</summary>
    /// <param name="reflection">The coefficients <c>k_1 … k_p</c>, finite, each <c>|k| &lt; 1</c>, at least one.</param>
    /// <returns>The filter, <c>a[0] = 1</c>, <c>p + 1</c> taps.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] ReflectionToLpc(ReadOnlySpan<double> reflection) =>
        [.. ReflectionToLpc((ReadOnlySpan<Complex>)ToComplexArray(reflection)).Select(v => v.Real)];

    /// <summary>The prediction-error filter of complex reflection coefficients, by the step-up
    /// recursion (conventions: Reflection coefficients and prediction filters; ADR 0210).</summary>
    /// <param name="reflection">The coefficients <c>k_1 … k_p</c>, finite, each <c>|k| &lt; 1</c>, at least one.</param>
    /// <returns>The filter, <c>a[0] = 1</c>, <c>p + 1</c> taps.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] ReflectionToLpc(ReadOnlySpan<Complex> reflection)
    {
        if (reflection.IsEmpty)
            throw new ArgumentException("reflection must not be empty", nameof(reflection));
        foreach (Complex v in reflection)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("reflection must be finite", nameof(reflection));
            if (!(Complex.Abs(v) < 1))
                throw new ArgumentException("every reflection coefficient must have |k| < 1", nameof(reflection));
        }
        int p = reflection.Length;
        var a = new Complex[p + 1];
        var previous = new Complex[p + 1];
        a[0] = 1;
        for (int m = 1; m <= p; m++)
        {
            Complex km = reflection[m - 1];
            Array.Copy(a, previous, m);
            for (int j = 1; j < m; j++)
                a[j] = previous[j] + (km * Complex.Conjugate(previous[m - j]));
            a[m] = km;
        }
        return a;
    }

    /// <summary>The reflection coefficients of a real prediction-error filter, by the step-down
    /// recursion (conventions: Reflection coefficients and prediction filters; ADR 0210).</summary>
    /// <param name="coefficients">The filter, finite, <c>a[0] = 1</c>, order at least 1, minimum phase.</param>
    /// <returns>The coefficients <c>k_1 … k_p</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a recovered <c>|k| ≥ 1</c>.</exception>
    public static double[] LpcToReflection(ReadOnlySpan<double> coefficients) =>
        [.. LpcToReflection((ReadOnlySpan<Complex>)ToComplexArray(coefficients)).Select(v => v.Real)];

    /// <summary>The reflection coefficients of a complex prediction-error filter, by the step-down
    /// recursion (conventions: Reflection coefficients and prediction filters; ADR 0210).</summary>
    /// <param name="coefficients">The filter, finite, <c>a[0] = 1</c>, order at least 1, minimum phase.</param>
    /// <returns>The coefficients <c>k_1 … k_p</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a recovered <c>|k| ≥ 1</c>.</exception>
    public static Complex[] LpcToReflection(ReadOnlySpan<Complex> coefficients) =>
        LpcToReflection(coefficients, nameof(coefficients));

    // name: the caller's parameter for the coefficients (ADR 0855)
    private static Complex[] LpcToReflection(ReadOnlySpan<Complex> coefficients, string name)
    {
        if (coefficients.IsEmpty)
            throw new ArgumentException($"{name} must not be empty", name);
        foreach (Complex v in coefficients)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException($"{name} must be finite", name);
        }
        if (coefficients[0] != Complex.One)
            throw new ArgumentException($"{name}[0] must be 1", name);
        int p = coefficients.Length - 1;
        if (p < 1)
            throw new ArgumentException("the filter must have order at least 1", name);
        var k = new Complex[p];
        var cur = coefficients.ToArray();
        var next = new Complex[p + 1];
        for (int m = p; m >= 1; m--)
        {
            Complex km = cur[m];
            if (!(Complex.Abs(km) < 1))
                throw new ArgumentException("a reflection coefficient has |k| >= 1: the filter is not minimum phase", name);
            k[m - 1] = km;
            double scale = 1 - ((km.Real * km.Real) + (km.Imaginary * km.Imaginary));
            for (int j = 0; j < m; j++)
                next[j] = (cur[j] - (km * Complex.Conjugate(cur[m - j]))) / scale;
            Array.Copy(next, cur, m);
        }
        return k;
    }

    /// <summary>The forward prediction error of the real FIR lattice with reflection coefficients
    /// <paramref name="reflection"/>, from zero state (conventions: Lattice analysis filter;
    /// ADR 0211).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="reflection">Finite reflection coefficients <c>k_1 … k_p</c>, at least one.</param>
    /// <returns>The forward error <c>f_p</c>, as many samples as the input.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] LatticeFilter(ReadOnlySpan<double> samples, ReadOnlySpan<double> reflection) =>
        [.. LatticeFilter((ReadOnlySpan<Complex>)ToComplexArray(samples), (ReadOnlySpan<Complex>)ToComplexArray(reflection))
            .Select(v => v.Real)];

    /// <summary>The forward prediction error of the complex FIR lattice with reflection coefficients
    /// <paramref name="reflection"/>, from zero state (conventions: Lattice analysis filter;
    /// ADR 0211).</summary>
    /// <param name="samples">Finite samples, at least one.</param>
    /// <param name="reflection">Finite reflection coefficients <c>k_1 … k_p</c>, at least one.</param>
    /// <returns>The forward error <c>f_p</c>, as many samples as the input.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] LatticeFilter(ReadOnlySpan<Complex> samples, ReadOnlySpan<Complex> reflection)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        if (reflection.IsEmpty)
            throw new ArgumentException("reflection must not be empty", nameof(reflection));
        foreach (Complex v in samples)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("samples must be finite", nameof(samples));
        }
        foreach (Complex v in reflection)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("reflection must be finite", nameof(reflection));
        }
        int n = samples.Length;
        var f = samples.ToArray();
        var b = samples.ToArray();
        foreach (Complex km in reflection)
        {
            Complex kc = Complex.Conjugate(km);
            for (int i = n - 1; i >= 0; i--)
            {
                Complex delayed = i > 0 ? b[i - 1] : Complex.Zero;
                Complex fi = f[i];
                f[i] = fi + (km * delayed);
                b[i] = delayed + (kc * fi);
            }
        }
        return f;
    }

    /// <summary>The real all-pole lattice <c>1/A(z)</c> with reflection coefficients
    /// <paramref name="reflection"/>, driven by <paramref name="excitation"/> from zero state
    /// (conventions: Lattice synthesis filter; ADR 0212).</summary>
    /// <param name="excitation">Finite samples, at least one.</param>
    /// <param name="reflection">Finite reflection coefficients <c>k_1 … k_p</c>, at least one.</param>
    /// <returns>The output <c>y</c>, as many samples as the excitation.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] LatticeSynthesis(ReadOnlySpan<double> excitation, ReadOnlySpan<double> reflection) =>
        [.. LatticeSynthesis((ReadOnlySpan<Complex>)ToComplexArray(excitation), (ReadOnlySpan<Complex>)ToComplexArray(reflection))
            .Select(v => v.Real)];

    /// <summary>The complex all-pole lattice <c>1/A(z)</c> with reflection coefficients
    /// <paramref name="reflection"/>, driven by <paramref name="excitation"/> from zero state
    /// (conventions: Lattice synthesis filter; ADR 0212).</summary>
    /// <param name="excitation">Finite samples, at least one.</param>
    /// <param name="reflection">Finite reflection coefficients <c>k_1 … k_p</c>, at least one.</param>
    /// <returns>The output <c>y</c>, as many samples as the excitation.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] LatticeSynthesis(ReadOnlySpan<Complex> excitation, ReadOnlySpan<Complex> reflection)
    {
        if (excitation.IsEmpty)
            throw new ArgumentException("excitation must not be empty", nameof(excitation));
        if (reflection.IsEmpty)
            throw new ArgumentException("reflection must not be empty", nameof(reflection));
        foreach (Complex v in excitation)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("excitation must be finite", nameof(excitation));
        }
        foreach (Complex v in reflection)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("reflection must be finite", nameof(reflection));
        }
        int p = reflection.Length;
        var state = new Complex[p];
        var y = new Complex[excitation.Length];
        for (int n = 0; n < excitation.Length; n++)
        {
            Complex f = excitation[n];
            for (int m = p; m >= 1; m--)
            {
                f -= reflection[m - 1] * state[m - 1];
                if (m < p)
                    state[m] = state[m - 1] + (Complex.Conjugate(reflection[m - 1]) * f);
            }
            state[0] = f;
            y[n] = f;
        }
        return y;
    }

    /// <summary>The spectral flatness of the AR model with real reflection coefficients,
    /// <c>Π (1 − k²)</c> (conventions: Spectral flatness of an AR model; ADR 0213).</summary>
    /// <param name="reflection">The coefficients <c>k_1 … k_p</c>, finite, each <c>|k| &lt; 1</c>, at least one.</param>
    /// <returns>The flatness, in <c>(0, 1]</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double ArSpectralFlatness(ReadOnlySpan<double> reflection) =>
        ArSpectralFlatness((ReadOnlySpan<Complex>)ToComplexArray(reflection));

    /// <summary>The spectral flatness of the AR model with complex reflection coefficients,
    /// <c>Π (1 − |k|²)</c> (conventions: Spectral flatness of an AR model; ADR 0213).</summary>
    /// <param name="reflection">The coefficients <c>k_1 … k_p</c>, finite, each <c>|k| &lt; 1</c>, at least one.</param>
    /// <returns>The flatness, in <c>(0, 1]</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double ArSpectralFlatness(ReadOnlySpan<Complex> reflection)
    {
        if (reflection.IsEmpty)
            throw new ArgumentException("reflection must not be empty", nameof(reflection));
        double product = 1;
        foreach (Complex v in reflection)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("reflection must be finite", nameof(reflection));
            if (!(Complex.Abs(v) < 1))
                throw new ArgumentException("every reflection coefficient must have |k| < 1", nameof(reflection));
            product *= 1 - ((v.Real * v.Real) + (v.Imaginary * v.Imaginary));
        }
        return product;
    }

    /// <summary>The autocorrelation <c>r[0 … lags]</c> of the AR model with real reflection
    /// coefficients and zero-lag power <paramref name="power"/>: Levinson solved for <c>r</c>
    /// (conventions: Autocorrelation of an AR model; ADR 0214).</summary>
    /// <param name="reflection">The coefficients <c>k_1 … k_p</c>, finite, each <c>|k| &lt; 1</c>, at least one.</param>
    /// <param name="power">The zero-lag power <c>r[0]</c>, positive and finite.</param>
    /// <param name="lags">The last lag, at least 0.</param>
    /// <returns><c>lags + 1</c> values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] ReflectionToAutocorrelation(ReadOnlySpan<double> reflection, double power, int lags) =>
        [.. ReflectionToAutocorrelation((ReadOnlySpan<Complex>)ToComplexArray(reflection), power, lags).Select(v => v.Real)];

    /// <summary>The autocorrelation <c>r[0 … lags]</c> of the AR model with complex reflection
    /// coefficients and zero-lag power <paramref name="power"/>: Levinson solved for <c>r</c>
    /// (conventions: Autocorrelation of an AR model; ADR 0214).</summary>
    /// <param name="reflection">The coefficients <c>k_1 … k_p</c>, finite, each <c>|k| &lt; 1</c>, at least one.</param>
    /// <param name="power">The zero-lag power <c>r[0]</c>, positive and finite.</param>
    /// <param name="lags">The last lag, at least 0.</param>
    /// <returns><c>lags + 1</c> values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] ReflectionToAutocorrelation(ReadOnlySpan<Complex> reflection, double power, int lags)
    {
        if (reflection.IsEmpty)
            throw new ArgumentException("reflection must not be empty", nameof(reflection));
        foreach (Complex v in reflection)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("reflection must be finite", nameof(reflection));
            if (!(Complex.Abs(v) < 1))
                throw new ArgumentException("every reflection coefficient must have |k| < 1", nameof(reflection));
        }
        Check.PositiveFinite(power, nameof(power));
        if (lags < 0)
            throw new ArgumentOutOfRangeException(nameof(lags), "lags must be at least 0");
        int p = reflection.Length;
        var r = new Complex[lags + 1];
        r[0] = power;
        var a = new Complex[p + 1];
        var previous = new Complex[p + 1];
        a[0] = 1;
        int order = 0;
        double error = power;
        for (int m = 1; m <= lags; m++)
        {
            Complex s = Complex.Zero;
            for (int j = 1; j <= order; j++)
                s += a[j] * r[m - j];
            if (m <= p)
            {
                Complex km = reflection[m - 1];
                r[m] = (-km * error) - s;
                Array.Copy(a, previous, m);
                for (int j = 1; j < m; j++)
                    a[j] = previous[j] + (km * Complex.Conjugate(previous[m - j]));
                a[m] = km;
                order = m;
                error *= 1 - ((km.Real * km.Real) + (km.Imaginary * km.Imaginary));
            }
            else
            {
                r[m] = -s;
            }
        }
        return r;
    }

    /// <summary>The log-area ratios <c>ln((1 + k)/(1 − k))</c> of real reflection coefficients
    /// (conventions: Log-area ratios; ADR 0215).</summary>
    /// <param name="reflection">The coefficients, finite, each <c>|k| &lt; 1</c>, at least one.</param>
    /// <returns>One ratio per coefficient.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] ReflectionToLar(ReadOnlySpan<double> reflection)
    {
        if (reflection.IsEmpty)
            throw new ArgumentException("reflection must not be empty", nameof(reflection));
        var g = new double[reflection.Length];
        for (int i = 0; i < g.Length; i++)
        {
            double k = reflection[i];
            if (!double.IsFinite(k))
                throw new ArgumentException("reflection must be finite", nameof(reflection));
            if (!(Math.Abs(k) < 1))
                throw new ArgumentException("every reflection coefficient must have |k| < 1", nameof(reflection));
            g[i] = 2 * Math.Atanh(k);
        }
        return g;
    }

    /// <summary>The reflection coefficients <c>tanh(g/2)</c> of log-area ratios (conventions:
    /// Log-area ratios; ADR 0215).</summary>
    /// <param name="lar">The ratios, finite, at least one.</param>
    /// <returns>One reflection coefficient per ratio.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] LarToReflection(ReadOnlySpan<double> lar)
    {
        if (lar.IsEmpty)
            throw new ArgumentException("lar must not be empty", nameof(lar));
        var k = new double[lar.Length];
        for (int i = 0; i < k.Length; i++)
        {
            if (!double.IsFinite(lar[i]))
                throw new ArgumentException("lar must be finite", nameof(lar));
            k[i] = Math.Tanh(lar[i] / 2);
        }
        return k;
    }

    /// <summary>The inverse sine coefficients <c>arcsin k</c> of real reflection coefficients, in
    /// radians (conventions: Inverse sine coefficients; ADR 0216).</summary>
    /// <param name="reflection">The coefficients, finite, each <c>|k| &lt; 1</c>, at least one.</param>
    /// <returns>One angle per coefficient.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] ReflectionToArcsine(ReadOnlySpan<double> reflection)
    {
        if (reflection.IsEmpty)
            throw new ArgumentException("reflection must not be empty", nameof(reflection));
        var t = new double[reflection.Length];
        for (int i = 0; i < t.Length; i++)
        {
            double k = reflection[i];
            if (!double.IsFinite(k))
                throw new ArgumentException("reflection must be finite", nameof(reflection));
            if (!(Math.Abs(k) < 1))
                throw new ArgumentException("every reflection coefficient must have |k| < 1", nameof(reflection));
            t[i] = Math.Asin(k);
        }
        return t;
    }

    /// <summary>The reflection coefficients <c>sin θ</c> of inverse sine coefficients
    /// (conventions: Inverse sine coefficients; ADR 0216).</summary>
    /// <param name="arcsine">The angles in radians, finite, each <c>|θ| &lt; π/2</c>, at least one.</param>
    /// <returns>One reflection coefficient per angle.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] ArcsineToReflection(ReadOnlySpan<double> arcsine)
    {
        if (arcsine.IsEmpty)
            throw new ArgumentException("arcsine must not be empty", nameof(arcsine));
        var k = new double[arcsine.Length];
        for (int i = 0; i < k.Length; i++)
        {
            double t = arcsine[i];
            if (!double.IsFinite(t))
                throw new ArgumentException("arcsine must be finite", nameof(arcsine));
            if (!(Math.Abs(t) < Math.PI / 2))
                throw new ArgumentException("every arcsine coefficient must have |theta| < pi/2", nameof(arcsine));
            k[i] = Math.Sin(t);
        }
        return k;
    }

    /// <summary>The Itakura-Saito distance from one real AR model to another, in closed form
    /// (conventions: Itakura-Saito distance between AR models; ADR 0217).</summary>
    /// <param name="reference">The reference prediction-error filter, finite, <c>a[0] = 1</c>, minimum phase.</param>
    /// <param name="referenceError">The reference prediction error <c>σ_r²</c>, positive and finite.</param>
    /// <param name="test">The test prediction-error filter, finite, <c>a[0] = 1</c>, minimum phase.</param>
    /// <param name="testError">The test prediction error <c>σ_t²</c>, positive and finite.</param>
    /// <returns>The distance, at least 0.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double ItakuraSaito(ReadOnlySpan<double> reference, double referenceError, ReadOnlySpan<double> test, double testError) =>
        ItakuraSaito((ReadOnlySpan<Complex>)ToComplexArray(reference), referenceError, (ReadOnlySpan<Complex>)ToComplexArray(test), testError);

    /// <summary>The Itakura-Saito distance from one complex AR model to another, in closed form
    /// (conventions: Itakura-Saito distance between AR models; ADR 0217).</summary>
    /// <param name="reference">The reference prediction-error filter, finite, <c>a[0] = 1</c>, minimum phase.</param>
    /// <param name="referenceError">The reference prediction error <c>σ_r²</c>, positive and finite.</param>
    /// <param name="test">The test prediction-error filter, finite, <c>a[0] = 1</c>, minimum phase.</param>
    /// <param name="testError">The test prediction error <c>σ_t²</c>, positive and finite.</param>
    /// <returns>The distance, at least 0.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double ItakuraSaito(ReadOnlySpan<Complex> reference, double referenceError, ReadOnlySpan<Complex> test, double testError)
    {
        CheckModelFilter(reference, nameof(reference));
        CheckModelFilter(test, nameof(test));
        Check.PositiveFinite(referenceError, nameof(referenceError));
        Check.PositiveFinite(testError, nameof(testError));
        if (test.Length > 1)
            _ = LpcToReflection(test, nameof(test));
        Complex[] r = LpcToAutocorrelation(reference, referenceError, test.Length - 1, nameof(reference), nameof(referenceError));
        double q = 0;
        for (int i = 0; i < test.Length; i++)
        {
            for (int j = 0; j < test.Length; j++)
            {
                Complex rij = j >= i ? r[j - i] : Complex.Conjugate(r[i - j]);
                q += (test[i] * Complex.Conjugate(test[j]) * rij).Real;
            }
        }
        double ratio = referenceError / testError;
        // past the doubles: a difference of logs (ADR 0892)
        double lr = ratio >= Math.ScaleB(1.0, -1022) && ratio < double.PositiveInfinity
            ? Math.Log(ratio)
            : Math.Log(referenceError) - Math.Log(testError);
        return (q / testError) - lr - 1;
    }

    /// <summary>The truncated cepstral distance between the real AR models <c>1/reference</c> and
    /// <c>1/test</c>, leaving out <c>c_0</c> (conventions: Cepstral distance between AR models;
    /// ADR 0218).</summary>
    /// <param name="reference">The reference prediction-error filter, finite, <c>a[0] = 1</c>, minimum phase.</param>
    /// <param name="test">The test prediction-error filter, finite, <c>a[0] = 1</c>, minimum phase.</param>
    /// <param name="numCoefficients">How many cepstral coefficients after <c>c_0</c>, at least 1.</param>
    /// <returns>The distance, at least 0.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double CepstralDistance(ReadOnlySpan<double> reference, ReadOnlySpan<double> test, int numCoefficients) =>
        CepstralDistance((ReadOnlySpan<Complex>)ToComplexArray(reference), (ReadOnlySpan<Complex>)ToComplexArray(test), numCoefficients);

    /// <summary>The truncated cepstral distance between the complex AR models <c>1/reference</c> and
    /// <c>1/test</c>, leaving out <c>c_0</c> (conventions: Cepstral distance between AR models;
    /// ADR 0218).</summary>
    /// <param name="reference">The reference prediction-error filter, finite, <c>a[0] = 1</c>, minimum phase.</param>
    /// <param name="test">The test prediction-error filter, finite, <c>a[0] = 1</c>, minimum phase.</param>
    /// <param name="numCoefficients">How many cepstral coefficients after <c>c_0</c>, at least 1.</param>
    /// <returns>The distance, at least 0.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double CepstralDistance(ReadOnlySpan<Complex> reference, ReadOnlySpan<Complex> test, int numCoefficients)
    {
        CheckModelFilter(reference, nameof(reference));
        CheckModelFilter(test, nameof(test));
        if (numCoefficients < 1)
            throw new ArgumentOutOfRangeException(nameof(numCoefficients), "num_coefficients must be at least 1");
        if (reference.Length > 1)
            _ = LpcToReflection(reference, nameof(reference));
        if (test.Length > 1)
            _ = LpcToReflection(test, nameof(test));
        Complex[] cr = LpcCepstrum(reference, 1, numCoefficients + 1);
        Complex[] ct = LpcCepstrum(test, 1, numCoefficients + 1);
        double sum = 0;
        for (int i = 1; i <= numCoefficients; i++)
        {
            Complex d = cr[i] - ct[i];
            sum += (d.Real * d.Real) + (d.Imaginary * d.Imaginary);
        }
        return Math.Sqrt(sum);
    }

    /// <summary>The real filter <c>a_j γʲ</c>, <c>A(z/γ)</c>: every root moves from <c>p</c> to
    /// <c>γp</c> (conventions: Bandwidth expansion; ADR 0219).</summary>
    /// <param name="coefficients">The filter, finite, at least one coefficient.</param>
    /// <param name="factor">The factor <c>γ</c>, in <c>(0, 1]</c>.</param>
    /// <returns>The expanded filter, as long as the input.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] BandwidthExpansion(ReadOnlySpan<double> coefficients, double factor) =>
        [.. BandwidthExpansion((ReadOnlySpan<Complex>)ToComplexArray(coefficients), factor).Select(v => v.Real)];

    /// <summary>The complex filter <c>a_j γʲ</c>, <c>A(z/γ)</c>: every root moves from <c>p</c> to
    /// <c>γp</c> (conventions: Bandwidth expansion; ADR 0219).</summary>
    /// <param name="coefficients">The filter, finite, at least one coefficient.</param>
    /// <param name="factor">The factor <c>γ</c>, in <c>(0, 1]</c>.</param>
    /// <returns>The expanded filter, as long as the input.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] BandwidthExpansion(ReadOnlySpan<Complex> coefficients, double factor)
    {
        if (coefficients.IsEmpty)
            throw new ArgumentException("coefficients must not be empty", nameof(coefficients));
        foreach (Complex v in coefficients)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException("coefficients must be finite", nameof(coefficients));
        }
        if (!(factor > 0 && factor <= 1))
            throw new ArgumentOutOfRangeException(nameof(factor), "factor must be in (0, 1]");
        var a = new Complex[coefficients.Length];
        for (int j = 0; j < a.Length; j++)
            a[j] = coefficients[j] * Math.Pow(factor, j);
        return a;
    }

    /// <summary>The autocorrelation <c>r[0 … lags]</c> of the real AR model <c>σ²/|A|²</c>
    /// (conventions: Autocorrelation of a prediction-error filter; ADR 0220).</summary>
    /// <param name="coefficients">The prediction-error filter, finite, <c>a[0] = 1</c>, minimum phase.</param>
    /// <param name="error">The prediction error <c>σ²</c>, positive and finite.</param>
    /// <param name="lags">The last lag, at least 0.</param>
    /// <returns><c>lags + 1</c> values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] LpcToAutocorrelation(ReadOnlySpan<double> coefficients, double error, int lags) =>
        [.. LpcToAutocorrelation((ReadOnlySpan<Complex>)ToComplexArray(coefficients), error, lags).Select(v => v.Real)];

    /// <summary>The autocorrelation <c>r[0 … lags]</c> of the complex AR model <c>σ²/|A|²</c>
    /// (conventions: Autocorrelation of a prediction-error filter; ADR 0220).</summary>
    /// <param name="coefficients">The prediction-error filter, finite, <c>a[0] = 1</c>, minimum phase.</param>
    /// <param name="error">The prediction error <c>σ²</c>, positive and finite.</param>
    /// <param name="lags">The last lag, at least 0.</param>
    /// <returns><c>lags + 1</c> values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] LpcToAutocorrelation(ReadOnlySpan<Complex> coefficients, double error, int lags) =>
        LpcToAutocorrelation(coefficients, error, lags, nameof(coefficients), nameof(error));

    // name, errorName: the caller's parameters for the coefficients and the error (ADR 0855)
    private static Complex[] LpcToAutocorrelation(ReadOnlySpan<Complex> coefficients, double error, int lags, string name, string errorName)
    {
        CheckModelFilter(coefficients, name);
        Check.PositiveFinite(error, errorName);
        if (lags < 0)
            throw new ArgumentOutOfRangeException(nameof(lags), "lags must be at least 0");
        if (coefficients.Length == 1)
        {
            var r = new Complex[lags + 1];
            r[0] = error;
            return r;
        }
        Complex[] k = LpcToReflection(coefficients, name);
        double product = 1;
        foreach (Complex v in k)
            product *= 1 - ((v.Real * v.Real) + (v.Imaginary * v.Imaginary));
        double power = error / product;
        if (!double.IsFinite(power))
            throw new ArgumentOutOfRangeException(errorName, $"the zero-lag autocorrelation {errorName} / prod(1 - |k|^2) is past the doubles");
        return ReflectionToAutocorrelation(k, power, lags);
    }

    /// <summary>The reflection coefficients and prediction error of a real autocorrelation by the
    /// Schur recursion, without forming the filter (conventions: Schur recursion; ADR 0221).</summary>
    /// <param name="r">Lags 0 and up, at least <c>order + 1</c>, finite, <c>r[0] &gt; 0</c>.</param>
    /// <param name="order">The order, at least 1.</param>
    /// <returns>The reflection coefficients and the final error.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or <paramref name="r"/> is not positive definite.</exception>
    public static Schur Schur(ReadOnlySpan<double> r, int order)
    {
        var c = Schur((ReadOnlySpan<Complex>)ToComplexArray(r), order);
        return new Schur([.. c.Reflection.Select(v => v.Real)], c.Error);
    }

    /// <summary>The reflection coefficients and prediction error of a complex autocorrelation,
    /// <c>r[−k] = conj r[k]</c>, by the Schur recursion, without forming the filter (conventions:
    /// Schur recursion; ADR 0221).</summary>
    /// <param name="r">Lags 0 and up, at least <c>order + 1</c>, finite, <c>r[0]</c> real and positive.</param>
    /// <param name="order">The order, at least 1.</param>
    /// <returns>The reflection coefficients and the final error.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or <paramref name="r"/> is not positive definite.</exception>
    public static ComplexSchur Schur(ReadOnlySpan<Complex> r, int order)
    {
        foreach (Complex x in r)
        {
            if (!(double.IsFinite(x.Real) && double.IsFinite(x.Imaginary)))
                throw new ArgumentException("r must be finite", nameof(r));
        }
        if (order < 1)
            throw new ArgumentOutOfRangeException(nameof(order), "order must be at least 1");
        if (r.Length < order + 1)
            throw new ArgumentException("r must have at least order + 1 lags", nameof(r));
        if (r[0].Imaginary != 0)
            throw new ArgumentException("r[0] must be real", nameof(r));
        double error = r[0].Real;
        if (!(error > 0))
            throw new ArgumentException("r[0] must be positive", nameof(r));
        Complex[] u = r[..(order + 1)].ToArray();
        Complex[] v = r[..(order + 1)].ToArray();
        var k = new Complex[order];
        for (int m = 1; m <= order; m++)
        {
            Complex km = -u[m] / error;
            if (!(Complex.Abs(km) < 1))
                throw new ArgumentException("r is not positive definite: a reflection coefficient has |k| >= 1", nameof(r));
            for (int i = order; i >= 1; i--)
            {
                Complex ui = u[i];
                u[i] = ui + km * v[i - 1];
                v[i] = v[i - 1] + Complex.Conjugate(km) * ui;
            }
            k[m - 1] = km;
            error *= 1 - (km.Real * km.Real + km.Imaginary * km.Imaginary);
        }
        return new ComplexSchur(k, error);
    }

    /// <summary>The order-<paramref name="order"/> prediction-error filter of a real cepstrum
    /// <c>c_0, c_1, …</c>, the inverse of <c>LpcCepstrum</c> (conventions: Cepstrum to prediction
    /// filter; ADR 0222).</summary>
    /// <param name="cepstrum">The cepstrum, finite, at least <c>order + 1</c> values; <c>c_0</c> is not used.</param>
    /// <param name="order">The filter order, at least 1.</param>
    /// <returns>The filter, <c>a[0] = 1</c>, <c>order + 1</c> taps.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] CepstrumToLpc(ReadOnlySpan<double> cepstrum, int order) =>
        [.. CepstrumToLpc((ReadOnlySpan<Complex>)ToComplexArray(cepstrum), order).Select(v => v.Real)];

    /// <summary>The order-<paramref name="order"/> prediction-error filter of a complex cepstrum
    /// <c>c_0, c_1, …</c>, the inverse of <c>LpcCepstrum</c> (conventions: Cepstrum to prediction
    /// filter; ADR 0222).</summary>
    /// <param name="cepstrum">The cepstrum, finite, at least <c>order + 1</c> values; <c>c_0</c> is not used.</param>
    /// <param name="order">The filter order, at least 1.</param>
    /// <returns>The filter, <c>a[0] = 1</c>, <c>order + 1</c> taps.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static Complex[] CepstrumToLpc(ReadOnlySpan<Complex> cepstrum, int order)
    {
        foreach (Complex x in cepstrum)
        {
            if (!(double.IsFinite(x.Real) && double.IsFinite(x.Imaginary)))
                throw new ArgumentException("cepstrum must be finite", nameof(cepstrum));
        }
        if (order < 1)
            throw new ArgumentOutOfRangeException(nameof(order), "order must be at least 1");
        if (cepstrum.Length < order + 1)
            throw new ArgumentException("cepstrum must have at least order + 1 values", nameof(cepstrum));
        var a = new Complex[order + 1];
        a[0] = 1;
        for (int n = 1; n <= order; n++)
        {
            Complex acc = -cepstrum[n];
            for (int k = 1; k < n; k++)
                acc -= k * cepstrum[k] * a[n - k] / n;
            a[n] = acc;
        }
        return a;
    }

    /// <summary>The <c>order + 1</c> taps of the Lagrange interpolator that delays by
    /// <paramref name="delay"/> samples from tap 0: <c>h[k] = Π_{m≠k} (D − m)/(k − m)</c>
    /// (conventions: Lagrange fractional-delay FIR; ADR 0225).</summary>
    /// <param name="delay">The delay <c>D</c> in samples, finite; most accurate near <c>order/2</c>.</param>
    /// <param name="order">The interpolation order, at least 1.</param>
    /// <returns>The taps, exact for polynomials of degree up to the order.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] LagrangeFir(double delay, int order)
    {
        if (!double.IsFinite(delay))
            throw new ArgumentException("delay must be finite", nameof(delay));
        if (order < 1)
            throw new ArgumentOutOfRangeException(nameof(order), "order must be at least 1");
        var h = new double[order + 1];
        for (int k = 0; k <= order; k++)
        {
            double v = 1.0;
            for (int m = 0; m <= order; m++)
            {
                if (m != k)
                    v *= (delay - m) / (k - m);
            }
            // they came back infinite (ADR 0874)
            if (!double.IsFinite(v))
                throw new ArgumentException("delay is too far from 0 for this order: the taps are past the doubles", nameof(delay));
            h[k] = v;
        }
        return h;
    }

    private static void CheckModelFilter(ReadOnlySpan<Complex> a, string name)
    {
        if (a.IsEmpty)
            throw new ArgumentException($"{name} must not be empty", name);
        foreach (Complex v in a)
        {
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                throw new ArgumentException($"{name} must be finite", name);
        }
        if (a[0] != Complex.One)
            throw new ArgumentException($"{name}[0] must be 1", name);
    }

    private static Complex[] ToComplexArray(ReadOnlySpan<double> x)
    {
        var c = new Complex[x.Length];
        for (int i = 0; i < x.Length; i++)
            c[i] = x[i];
        return c;
    }

    private static int CorrelationLags(int length, int? maxLag, CorrelationScaling scaling)
    {
        int top = maxLag ?? length - 1;
        if (top < 0 || top > length - 1)
            throw new ArgumentOutOfRangeException(nameof(maxLag), "maxLag must be from 0 to N - 1");
        if (scaling is not (CorrelationScaling.Biased or CorrelationScaling.Unbiased or CorrelationScaling.None))
            throw new ArgumentOutOfRangeException(nameof(scaling), "unknown scaling");
        return top;
    }

    private static double CorrelationDivisor(int length, int k, CorrelationScaling scaling) => scaling switch
    {
        CorrelationScaling.Biased => length,
        CorrelationScaling.Unbiased => length - k,
        _ => 1,
    };

    /// <summary>Full linear convolution y[n] = Σ h[k]·x[n−k], length len(x) + len(h) − 1.</summary>
    public static double[] Convolve(ReadOnlySpan<double> x, ReadOnlySpan<double> h)
    {
        CheckNonEmpty(x.Length, h.Length, nameof(x), nameof(h));
        var y = new double[x.Length + h.Length - 1];
        for (int i = 0; i < x.Length; i++)
            for (int k = 0; k < h.Length; k++)
                y[i + k] += x[i] * h[k];
        return y;
    }

    /// <summary>Full linear convolution of complex samples with real taps.</summary>
    public static Complex[] Convolve(ReadOnlySpan<Complex> x, ReadOnlySpan<double> h)
    {
        CheckNonEmpty(x.Length, h.Length, nameof(x), nameof(h));
        var y = new Complex[x.Length + h.Length - 1];
        for (int i = 0; i < x.Length; i++)
            for (int k = 0; k < h.Length; k++)
                y[i + k] += x[i] * h[k];
        return y;
    }

    /// <summary>Full linear convolution of complex samples with complex taps.</summary>
    public static Complex[] Convolve(ReadOnlySpan<Complex> x, ReadOnlySpan<Complex> h)
    {
        CheckNonEmpty(x.Length, h.Length, nameof(x), nameof(h));
        var y = new Complex[x.Length + h.Length - 1];
        for (int i = 0; i < x.Length; i++)
            for (int k = 0; k < h.Length; k++)
                y[i + k] += x[i] * h[k];
        return y;
    }

    /// <summary>Each sample followed by <paramref name="factor"/> − 1 zeros.</summary>
    public static double[] Upsample(ReadOnlySpan<double> x, int factor)
    {
        CheckUpsample(x.Length, factor, nameof(x), nameof(factor));
        var y = new double[x.Length * factor];
        for (int i = 0; i < x.Length; i++)
            y[i * factor] = x[i];
        return y;
    }

    /// <summary>Each complex sample followed by <paramref name="factor"/> − 1 zeros.</summary>
    public static Complex[] Upsample(ReadOnlySpan<Complex> x, int factor)
    {
        CheckUpsample(x.Length, factor, nameof(x), nameof(factor));
        var y = new Complex[x.Length * factor];
        for (int i = 0; i < x.Length; i++)
            y[i * factor] = x[i];
        return y;
    }

    /// <summary>Root-raised-cosine taps, span·sps + 1 of them, scaled to unit energy (Σh² = 1).</summary>
    /// <param name="beta">Roll-off, 0 to 1.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 1.</param>
    /// <param name="spanSymbols">Filter length in symbols, even and at least 2.</param>
    public static double[] RrcTaps(double beta, int samplesPerSymbol, int spanSymbols)
    {
        if (!(beta >= 0 && beta <= 1))
            throw new ArgumentOutOfRangeException(nameof(beta), beta, "must be in [0, 1]");
        ArgumentOutOfRangeException.ThrowIfLessThan(samplesPerSymbol, 1);
        if (spanSymbols < 2 || spanSymbols % 2 != 0)
            throw new ArgumentOutOfRangeException(nameof(spanSymbols), spanSymbols, "must be even and at least 2");
        int n = checked(spanSymbols * samplesPerSymbol + 1);
        var h = new double[n];
        double energy = 0;
        for (int i = 0; i < n; i++)
        {
            double t = (i - (n - 1) / 2.0) / samplesPerSymbol;
            if (t == 0)
            {
                h[i] = 1 - beta + 4 * beta / Math.PI;
            }
            else if (Math.Abs(4 * beta * Math.Abs(t) - 1) < 1e-9)
            {
                double a = Math.PI / (4 * beta);
                h[i] = beta / Math.Sqrt(2) * ((1 + 2 / Math.PI) * Math.Sin(a) + (1 - 2 / Math.PI) * Math.Cos(a));
            }
            else
            {
                double num = Math.Sin(Math.PI * t * (1 - beta)) + 4 * beta * t * Math.Cos(Math.PI * t * (1 + beta));
                double q = 4 * beta * t;
                h[i] = num / (Math.PI * t * (1 - q * q));
            }
            energy += h[i] * h[i];
        }
        double scale = 1 / Math.Sqrt(energy);
        for (int i = 0; i < n; i++)
            h[i] *= scale;
        return h;
    }

    /// <summary>Gaussian taps of 3 dB bandwidth bt symbol rates, span·sps + 1 of them, exp(−(c·t)²/2) at
    /// t = (n − (N−1)/2)/sps symbol periods with c = 2π·bt/√(ln 2), scaled to unit sum (conventions: Pulse
    /// shaping, Gaussian taps; ADR 0863).</summary>
    /// <param name="bt">3 dB bandwidth in symbol rates, positive, below about 1.3e307.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 1.</param>
    /// <param name="spanSymbols">Span in symbols, even and at least 2.</param>
    /// <returns>The taps, summing to 1.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] GaussianTaps(double bt, int samplesPerSymbol, int spanSymbols)
    {
        Check.PositiveFinite(bt, nameof(bt));
        ArgumentOutOfRangeException.ThrowIfLessThan(samplesPerSymbol, 1);
        if (spanSymbols < 2 || spanSymbols % 2 != 0)
            throw new ArgumentOutOfRangeException(nameof(spanSymbols), spanSymbols, "must be even and at least 2");
        double c = 2 * Math.PI * bt / Math.Sqrt(Math.Log(2));
        if (double.IsInfinity(c))
            throw new ArgumentOutOfRangeException(nameof(bt), bt, "is too large");
        int n = checked(spanSymbols * samplesPerSymbol + 1);
        var h = new double[n];
        double sum = 0;
        for (int i = 0; i < n; i++)
        {
            double u = c * ((i - (n - 1) / 2.0) / samplesPerSymbol);
            h[i] = Math.Exp(-(u * u) / 2);
            sum += h[i];
        }
        for (int i = 0; i < n; i++)
            h[i] /= sum;
        return h;
    }

    /// <summary>Convolve(Upsample(symbols, sps), taps); symbol k peaks at k·sps + (N−1)/2.</summary>
    /// <param name="symbols">Symbols, at least one.</param>
    /// <param name="taps">Shaping filter taps, at least one.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 1.</param>
    public static Complex[] PulseShape(ReadOnlySpan<Complex> symbols, ReadOnlySpan<double> taps, int samplesPerSymbol)
    {
        CheckUpsample(symbols.Length, samplesPerSymbol, nameof(symbols), nameof(samplesPerSymbol));
        CheckNonEmpty(symbols.Length, taps.Length, nameof(symbols), nameof(taps));
        return Convolve(Upsample(symbols, samplesPerSymbol), taps);
    }

    /// <summary>Real-symbol form of <see cref="PulseShape(ReadOnlySpan{Complex}, ReadOnlySpan{double}, int)"/>.</summary>
    /// <param name="symbols">Symbols, at least one.</param>
    /// <param name="taps">Shaping filter taps, at least one.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 1.</param>
    public static double[] PulseShape(ReadOnlySpan<double> symbols, ReadOnlySpan<double> taps, int samplesPerSymbol)
    {
        CheckUpsample(symbols.Length, samplesPerSymbol, nameof(symbols), nameof(samplesPerSymbol));
        CheckNonEmpty(symbols.Length, taps.Length, nameof(symbols), nameof(taps));
        return Convolve(Upsample(symbols, samplesPerSymbol), taps);
    }

    /// <summary>Windowed-sinc low-pass taps with unit gain at DC (conventions: FIR filters).</summary>
    /// <param name="numTaps">Number of taps, at least 1.</param>
    /// <param name="cutoff">Cutoff in Hz, between 0 and sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    /// <param name="window">Window, in its symmetric form.</param>
    /// <param name="beta">Kaiser β; only with <see cref="WindowType.Kaiser"/>.</param>
    public static double[] FirLowpass(int numTaps, double cutoff, double sampleRate,
        WindowType window = WindowType.Hamming, double? beta = null)
    {
        double nu = BandEdge(cutoff, Check.PositiveFinite(sampleRate, nameof(sampleRate)), nameof(cutoff));
        return FirDesign(numTaps, [(1.0, nu)], 0, window, beta);
    }

    /// <summary>Windowed-sinc high-pass taps with unit gain at sampleRate/2 (conventions: FIR filters).</summary>
    /// <param name="numTaps">Number of taps, odd.</param>
    /// <param name="cutoff">Cutoff in Hz, between 0 and sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    /// <param name="window">Window, in its symmetric form.</param>
    /// <param name="beta">Kaiser β; only with <see cref="WindowType.Kaiser"/>.</param>
    public static double[] FirHighpass(int numTaps, double cutoff, double sampleRate,
        WindowType window = WindowType.Hamming, double? beta = null)
    {
        double nu = BandEdge(cutoff, Check.PositiveFinite(sampleRate, nameof(sampleRate)), nameof(cutoff));
        ArgumentOutOfRangeException.ThrowIfNegative(numTaps);
        if (numTaps % 2 == 0)
            throw new ArgumentOutOfRangeException(nameof(numTaps), numTaps, "a high-pass needs an odd number of taps");
        return FirDesign(numTaps, [(1.0, 0.5), (-1.0, nu)], 0.5, window, beta);
    }

    /// <summary>Windowed-sinc band-pass taps with unit gain at the band center (low + high)/2
    /// (conventions: FIR filters).</summary>
    /// <param name="numTaps">Number of taps, at least 1.</param>
    /// <param name="low">Lower band edge in Hz, above 0.</param>
    /// <param name="high">Upper band edge in Hz, above <paramref name="low"/> and below sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    /// <param name="window">Window, in its symmetric form.</param>
    /// <param name="beta">Kaiser β; only with <see cref="WindowType.Kaiser"/>.</param>
    public static double[] FirBandpass(int numTaps, double low, double high, double sampleRate,
        WindowType window = WindowType.Hamming, double? beta = null)
    {
        double fs = Check.PositiveFinite(sampleRate, nameof(sampleRate));
        double lo = BandEdge(low, fs, nameof(low)), hi = BandEdge(high, fs, nameof(high));
        if (lo >= hi)
            throw new ArgumentException("low must be below high", nameof(low));
        return FirDesign(numTaps, [(1.0, hi), (-1.0, lo)], (lo + hi) / 2, window, beta);
    }

    /// <summary>Number of taps and Kaiser β for a Kaiser-window design, from Kaiser's formulas
    /// (conventions: FIR filters).</summary>
    /// <param name="attenuationDb">Stop-band attenuation in dB, positive.</param>
    /// <param name="transitionWidth">Transition width in Hz, between 0 and sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static (int NumTaps, double Beta) KaiserParameters(double attenuationDb, double transitionWidth, double sampleRate)
    {
        double fs = Check.PositiveFinite(sampleRate, nameof(sampleRate));
        double a = Check.PositiveFinite(attenuationDb, nameof(attenuationDb));
        double dw = 2 * Math.PI * BandEdge(transitionWidth, fs, nameof(transitionWidth));
        double beta = a > 50 ? 0.1102 * (a - 8.7)
            : a >= 21 ? 0.5842 * Math.Pow(a - 21, 0.4) + 0.07886 * (a - 21)
            : 0.0;
        // A <= 8 gives M = 0 for any width; above it, a width whose dw rounds to 0 needs M = inf
        double order = a <= 8 ? 0 : Math.Ceiling((a - 8) / (2.285 * dw));
        if (order >= int.MaxValue)
            throw new ArgumentOutOfRangeException(nameof(transitionWidth), transitionWidth, "too narrow for any filter length");
        return ((int)order + 1, beta);
    }

    /// <summary>Complex response H(f) = Σ h[n]·e^(−j2π·f·n/fs) at each frequency.</summary>
    /// <param name="taps">Real taps, non-empty and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static Complex[] FirResponse(ReadOnlySpan<double> taps, ReadOnlySpan<double> frequencies, double sampleRate)
    {
        CheckTaps(taps);
        double fs = Check.PositiveFinite(sampleRate, nameof(sampleRate));
        var h = new Complex[frequencies.Length];
        for (int i = 0; i < frequencies.Length; i++)
        {
            if (!double.IsFinite(frequencies[i]))
                throw new ArgumentException("frequencies must be finite", nameof(frequencies));
            Complex s = Complex.Zero;
            for (int n = 0; n < taps.Length; n++)
            {
                double ph = -2 * Math.PI * (frequencies[i] % fs / fs) * n; // the exact remainder first (ADR 0666)
                s += taps[n] * new Complex(Math.Cos(ph), Math.Sin(ph));
            }
            h[i] = s;
        }
        return h;
    }

    /// <summary>Group delay −dφ/dω in samples at each frequency, in closed form; NaN where the
    /// response is within rounding of 0 (conventions: FIR filters, Group delay; ADR 0028).</summary>
    /// <param name="taps">Real taps, non-empty and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[] FirGroupDelay(ReadOnlySpan<double> taps, ReadOnlySpan<double> frequencies, double sampleRate)
    {
        CheckTaps(taps);
        double fs = Check.PositiveFinite(sampleRate, nameof(sampleRate));
        var tau = new double[frequencies.Length];
        for (int i = 0; i < frequencies.Length; i++)
        {
            if (!double.IsFinite(frequencies[i]))
                throw new ArgumentException("frequencies must be finite", nameof(frequencies));
            tau[i] = PolyDelay(taps, frequencies[i] % fs / fs); // the exact remainder first (ADR 0666)
        }
        return tau;
    }

    /// <summary>Re(R/P) for P = Σ c_n·e^(−j2πνn), R = Σ n·c_n·e^(−j2πνn); NaN where
    /// |P| ≤ 1e-10·Σ|c_n|.</summary>
    private static double PolyDelay(ReadOnlySpan<double> c, double nu, int shift = 0)
    {
        Complex p = Complex.Zero, r = Complex.Zero;
        double size = 0, top = 0;
        for (int n = 0; n < c.Length; n++)
        {
            double ph = -2 * Math.PI * nu * n;
            var e = new Complex(Math.Cos(ph), Math.Sin(ph));
            double cn = Math.ScaleB(c[n], -shift);
            p += cn * e;
            r += n * cn * e;
            size += Math.Abs(cn);
            top = Math.Max(top, Math.Abs(c[n]));
        }
        // past the doubles, or so small that the products round in the subnormals: the same sums of
        // c times 2^-m, 2^m above every |c_n|, exact (ADRs 0883, 0888)
        if (shift == 0 && !(Finite(p) && Finite(r) && double.IsFinite(size) && size >= Math.ScaleB(1.0, -968)) && top > 0)
            return PolyDelay(c, nu, Math.ILogB(top) + 1);
        return Complex.Abs(p) <= 1e-10 * size ? double.NaN : (r / p).Real;
    }

    private static bool Finite(Complex z) => double.IsFinite(z.Real) && double.IsFinite(z.Imaginary);

    /// <summary>Default anti-aliasing taps for <see cref="Resample(ReadOnlySpan{double}, int, int, double[])"/>:
    /// FirLowpass(20R + 1, 1/(2R), 1) with R = max(up, down) after reducing by their gcd
    /// (conventions: Resampling).</summary>
    /// <param name="up">Interpolation factor, at least 1.</param>
    /// <param name="down">Decimation factor, at least 1.</param>
    public static double[] ResampleTaps(int up, int down)
    {
        var (l, m) = Factors(up, down);
        int r = Math.Max(l, m);
        if (r == 1)
            throw new ArgumentException("up and down reduce to 1/1, which needs no filter", nameof(up));
        return FirLowpass(checked(20 * r + 1), 1.0 / (2 * r), 1);
    }

    /// <summary>Resamples by up/down with the filter delay removed: output m is at input time
    /// m·down/up (conventions: Resampling).</summary>
    /// <param name="x">Samples, non-empty.</param>
    /// <param name="up">Interpolation factor, at least 1.</param>
    /// <param name="down">Decimation factor, at least 1.</param>
    /// <param name="taps">Real taps of odd length with unit DC gain; null for <see cref="ResampleTaps"/>.</param>
    public static double[] Resample(ReadOnlySpan<double> x, int up, int down, double[]? taps = null) =>
        Resample(x, up, down, taps, nameof(up), nameof(down));

    // upName, downName: the caller's parameters for the factors (ADR 0856)
    private static double[] Resample(ReadOnlySpan<double> x, int up, int down, double[]? taps, string upName, string downName) =>
        ResampleCore(x, up, down, taps, upName, downName, static (s, v, h) => s + v * h);

    /// <summary>Complex form of <see cref="Resample(ReadOnlySpan{double}, int, int, double[])"/>.</summary>
    /// <param name="x">Samples, non-empty.</param>
    /// <param name="up">Interpolation factor, at least 1.</param>
    /// <param name="down">Decimation factor, at least 1.</param>
    /// <param name="taps">Real taps of odd length with unit DC gain; null for <see cref="ResampleTaps"/>.</param>
    public static Complex[] Resample(ReadOnlySpan<Complex> x, int up, int down, double[]? taps = null) =>
        Resample(x, up, down, taps, nameof(up), nameof(down));

    // upName, downName: the caller's parameters for the factors (ADR 0856)
    private static Complex[] Resample(ReadOnlySpan<Complex> x, int up, int down, double[]? taps, string upName, string downName) =>
        ResampleCore(x, up, down, taps, upName, downName, static (s, v, h) => s + v * h);

    /// <summary>Resample(x, factor, 1, taps).</summary>
    /// <param name="x">Samples, non-empty.</param>
    /// <param name="factor">Interpolation factor, at least 1.</param>
    /// <param name="taps">Real taps of odd length; null for the default.</param>
    public static double[] Interpolate(ReadOnlySpan<double> x, int factor, double[]? taps = null) => Resample(x, factor, 1, taps, nameof(factor), nameof(factor));

    /// <summary>Resample(x, factor, 1, taps).</summary>
    /// <param name="x">Samples, non-empty.</param>
    /// <param name="factor">Interpolation factor, at least 1.</param>
    /// <param name="taps">Real taps of odd length; null for the default.</param>
    public static Complex[] Interpolate(ReadOnlySpan<Complex> x, int factor, double[]? taps = null) => Resample(x, factor, 1, taps, nameof(factor), nameof(factor));

    /// <summary>Resample(x, 1, factor, taps).</summary>
    /// <param name="x">Samples, non-empty.</param>
    /// <param name="factor">Decimation factor, at least 1.</param>
    /// <param name="taps">Real taps of odd length; null for the default.</param>
    public static double[] Decimate(ReadOnlySpan<double> x, int factor, double[]? taps = null) => Resample(x, 1, factor, taps, nameof(factor), nameof(factor));

    /// <summary>Resample(x, 1, factor, taps).</summary>
    /// <param name="x">Samples, non-empty.</param>
    /// <param name="factor">Decimation factor, at least 1.</param>
    /// <param name="taps">Real taps of odd length; null for the default.</param>
    public static Complex[] Decimate(ReadOnlySpan<Complex> x, int factor, double[]? taps = null) => Resample(x, 1, factor, taps, nameof(factor), nameof(factor));

    private static T[] ResampleCore<T>(ReadOnlySpan<T> x, int up, int down, double[]? taps, string upName, string downName, Func<T, T, double, T> mac)
        where T : struct
    {
        if (x.IsEmpty)
            throw new ArgumentException("x must be non-empty", nameof(x));
        var (l, m) = Factors(up, down, upName, downName);
        double[] h;
        if (taps is null)
        {
            if (l == 1 && m == 1)
                return x.ToArray();
            h = ResampleTaps(l, m);
        }
        else
        {
            CheckTaps(taps);
            if (taps.Length % 2 == 0)
                throw new ArgumentException("resample needs an odd number of taps", nameof(taps));
            h = taps;
        }
        int d = (h.Length - 1) / 2;
        long nOut = (checked((long)x.Length * l) + m - 1) / m;
        var y = new T[checked((int)nOut)];
        for (int i = 0; i < y.Length; i++)
        {
            long n0 = (long)i * m + d; // index into the zero-stuffed signal
            T s = default;
            // only taps k with n0 − k a multiple of l meet a real sample x[(n0 − k)/l]
            for (long k = n0 % l; k < h.Length && k <= n0; k += l)
            {
                long j = (n0 - k) / l;
                if (j < x.Length)
                    s = mac(s, x[(int)j], h[k]);
            }
            y[i] = mac(default, s, l);
        }
        return y;
    }

    internal static (int L, int M) Factors(int up, int down) => Factors(up, down, nameof(up), nameof(down));

    private static (int L, int M) Factors(int up, int down, string upName, string downName)
    {
        if (up < 1)
            throw new ArgumentOutOfRangeException(upName, up, "must be at least 1");
        if (down < 1)
            throw new ArgumentOutOfRangeException(downName, down, "must be at least 1");
        int a = up, b = down;
        while (b != 0)
            (a, b) = (b, a % b);
        return (up / a, down / a);
    }

    /// <summary>Butterworth low-pass by the bilinear transform, as second-order sections
    /// <c>[b0, b1, b2, a0, a1, a2]</c> (conventions: IIR filters).</summary>
    /// <param name="order">Filter order, at least 1.</param>
    /// <param name="cutoff">−3 dB frequency in Hz, between 0 and sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] ButterworthLowpass(int order, double cutoff, double sampleRate) =>
        Butterworth(order, cutoff, sampleRate, false);

    /// <summary>Butterworth high-pass by the bilinear transform, as second-order sections
    /// <c>[b0, b1, b2, a0, a1, a2]</c> (conventions: IIR filters).</summary>
    /// <param name="order">Filter order, at least 1.</param>
    /// <param name="cutoff">−3 dB frequency in Hz, between 0 and sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] ButterworthHighpass(int order, double cutoff, double sampleRate) =>
        Butterworth(order, cutoff, sampleRate, true);

    /// <summary>Butterworth band-pass from the low-pass prototype of that order, by the bilinear
    /// transform, as <paramref name="order"/> second-order sections <c>[b0, b1, b2, a0, a1, a2]</c>
    /// (conventions: IIR filters).</summary>
    /// <param name="order">Order of the low-pass prototype, at least 1; the filter's order is twice it.</param>
    /// <param name="low">Lower −3 dB frequency in Hz, between 0 and sampleRate/2.</param>
    /// <param name="high">Upper −3 dB frequency in Hz, above <paramref name="low"/> and below sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] ButterworthBandpass(int order, double low, double high, double sampleRate) =>
        ButterworthBand(order, low, high, sampleRate, false);

    /// <summary>Butterworth band-stop from the low-pass prototype of that order, by the bilinear
    /// transform, as <paramref name="order"/> second-order sections <c>[b0, b1, b2, a0, a1, a2]</c>
    /// (conventions: IIR filters).</summary>
    /// <param name="order">Order of the low-pass prototype, at least 1; the filter's order is twice it.</param>
    /// <param name="low">Lower −3 dB frequency in Hz, between 0 and sampleRate/2.</param>
    /// <param name="high">Upper −3 dB frequency in Hz, above <paramref name="low"/> and below sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] ButterworthBandstop(int order, double low, double high, double sampleRate) =>
        ButterworthBand(order, low, high, sampleRate, true);

    /// <summary>Complex response of a cascade of second-order sections at each frequency
    /// (conventions: IIR filters).</summary>
    /// <param name="sos">Sections <c>[b0, b1, b2, a0, a1, a2]</c>, at least one, finite, a0 ≠ 0.</param>
    /// <param name="frequencies">Frequencies in Hz, finite.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static Complex[] SosResponse(double[][] sos, ReadOnlySpan<double> frequencies, double sampleRate)
    {
        double[][] s = CheckSos(sos);
        double fs = Check.PositiveFinite(sampleRate, nameof(sampleRate));
        var h = new Complex[frequencies.Length];
        for (int i = 0; i < frequencies.Length; i++)
        {
            if (!double.IsFinite(frequencies[i]))
                throw new ArgumentException("frequencies must be finite", nameof(frequencies));
            // z^-1; the angle from f/fs, so 2πf can neither overflow nor round to a subnormal.
            Complex zi = Complex.FromPolarCoordinates(1, -2 * Math.PI * (frequencies[i] % fs / fs)); // the exact remainder first (ADR 0666)
            Complex r = Complex.One;
            foreach (double[] c in s)
                r *= (c[0] + zi * (c[1] + zi * c[2])) / (c[3] + zi * (c[4] + zi * c[5]));
            h[i] = r;
        }
        return h;
    }

    /// <summary>Group delay in samples of a cascade of second-order sections: the sum of each
    /// section's numerator delay minus its denominator's (conventions: IIR filters, Group delay;
    /// ADR 0028).</summary>
    /// <param name="sos">Sections <c>[b0, b1, b2, a0, a1, a2]</c>, at least one, finite, a0 ≠ 0.</param>
    /// <param name="frequencies">Frequencies in Hz, finite.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[] SosGroupDelay(double[][] sos, ReadOnlySpan<double> frequencies, double sampleRate)
    {
        double[][] s = CheckSos(sos);
        double fs = Check.PositiveFinite(sampleRate, nameof(sampleRate));
        var tau = new double[frequencies.Length];
        for (int i = 0; i < frequencies.Length; i++)
        {
            if (!double.IsFinite(frequencies[i]))
                throw new ArgumentException("frequencies must be finite", nameof(frequencies));
            double nu = frequencies[i] % fs / fs, t = 0; // the exact remainder first (ADR 0666)
            foreach (double[] c in s)
                t += PolyDelay(c.AsSpan(0, 3), nu) - PolyDelay(c.AsSpan(3, 3), nu);
            tau[i] = t;
        }
        return tau;
    }

    /// <summary>A copy of the sections, each row divided by its a0; throws unless valid.</summary>
    internal static double[][] CheckSos(double[][] sos)
    {
        ArgumentNullException.ThrowIfNull(sos);
        if (sos.Length == 0)
            throw new ArgumentException("sos needs at least one section", nameof(sos));
        var s = new double[sos.Length][];
        for (int i = 0; i < sos.Length; i++)
        {
            double[] row = sos[i];
            if (row is null || row.Length != 6)
                throw new ArgumentException("every section needs 6 values [b0, b1, b2, a0, a1, a2]", nameof(sos));
            if (!Array.TrueForAll(row, double.IsFinite))
                throw new ArgumentException("sos must be finite", nameof(sos));
            if (row[3] == 0)
                throw new ArgumentException("every section needs a0 != 0", nameof(sos));
            s[i] = [.. row.Select(v => v / row[3])];
        }
        return s;
    }

    /// <summary>Chebyshev type I low-pass by the bilinear transform, as second-order sections
    /// <c>[b0, b1, b2, a0, a1, a2]</c> (conventions: IIR filters).</summary>
    /// <param name="order">Filter order, at least 1.</param>
    /// <param name="rippleDb">Pass-band ripple in dB, in (0, 200].</param>
    /// <param name="cutoff">Pass-band edge in Hz (where the response is −rippleDb), between 0 and sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] Chebyshev1Lowpass(int order, double rippleDb, double cutoff, double sampleRate) =>
        Chebyshev1(order, rippleDb, cutoff, sampleRate, false);

    /// <summary>Chebyshev type I high-pass by the bilinear transform, as second-order sections
    /// <c>[b0, b1, b2, a0, a1, a2]</c> (conventions: IIR filters).</summary>
    /// <param name="order">Filter order, at least 1.</param>
    /// <param name="rippleDb">Pass-band ripple in dB, in (0, 200].</param>
    /// <param name="cutoff">Pass-band edge in Hz (where the response is −rippleDb), between 0 and sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] Chebyshev1Highpass(int order, double rippleDb, double cutoff, double sampleRate) =>
        Chebyshev1(order, rippleDb, cutoff, sampleRate, true);

    /// <summary>Chebyshev type II low-pass by the bilinear transform, as second-order sections
    /// <c>[b0, b1, b2, a0, a1, a2]</c> (conventions: IIR filters).</summary>
    /// <param name="order">Filter order, at least 1.</param>
    /// <param name="attenuationDb">Stop-band attenuation in dB, in (0, 200].</param>
    /// <param name="cutoff">Stop-band edge in Hz (where the response first reaches −attenuationDb), between 0 and sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] Chebyshev2Lowpass(int order, double attenuationDb, double cutoff, double sampleRate) =>
        Chebyshev2(order, attenuationDb, cutoff, sampleRate, false);

    /// <summary>Chebyshev type II high-pass by the bilinear transform, as second-order sections
    /// <c>[b0, b1, b2, a0, a1, a2]</c> (conventions: IIR filters).</summary>
    /// <param name="order">Filter order, at least 1.</param>
    /// <param name="attenuationDb">Stop-band attenuation in dB, in (0, 200].</param>
    /// <param name="cutoff">Stop-band edge in Hz (where the response first reaches −attenuationDb), between 0 and sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] Chebyshev2Highpass(int order, double attenuationDb, double cutoff, double sampleRate) =>
        Chebyshev2(order, attenuationDb, cutoff, sampleRate, true);

    /// <summary>Elliptic (Cauer) low-pass by the bilinear transform, as second-order sections
    /// <c>[b0, b1, b2, a0, a1, a2]</c>: equiripple in both bands (conventions: IIR filters).</summary>
    /// <param name="order">Filter order, 1 to 1000.</param>
    /// <param name="rippleDb">Pass-band ripple in dB, in (0, <paramref name="attenuationDb"/>).</param>
    /// <param name="attenuationDb">Stop-band attenuation in dB (the stop-band peaks are at −attenuationDb), at most 200.</param>
    /// <param name="cutoff">Pass-band edge in Hz (where the ripple band ends), between 0 and sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] EllipticLowpass(int order, double rippleDb, double attenuationDb, double cutoff, double sampleRate) =>
        Elliptic(order, rippleDb, attenuationDb, cutoff, sampleRate, false);

    /// <summary>Elliptic (Cauer) high-pass by the bilinear transform, as second-order sections
    /// <c>[b0, b1, b2, a0, a1, a2]</c>: equiripple in both bands (conventions: IIR filters).</summary>
    /// <param name="order">Filter order, 1 to 1000.</param>
    /// <param name="rippleDb">Pass-band ripple in dB, in (0, <paramref name="attenuationDb"/>).</param>
    /// <param name="attenuationDb">Stop-band attenuation in dB (the stop-band peaks are at −attenuationDb), at most 200.</param>
    /// <param name="cutoff">Pass-band edge in Hz (where the ripple band starts), between 0 and sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] EllipticHighpass(int order, double rippleDb, double attenuationDb, double cutoff, double sampleRate) =>
        Elliptic(order, rippleDb, attenuationDb, cutoff, sampleRate, true);

    /// <summary>Chebyshev type I band-pass from the low-pass prototype of that order, by the bilinear
    /// transform, as <paramref name="order"/> second-order sections <c>[b0, b1, b2, a0, a1, a2]</c>:
    /// pass band [low, high] rippling by rippleDb (conventions: IIR filters).</summary>
    /// <param name="order">Order of the low-pass prototype, 1 to 1000; the filter's order is twice it.</param>
    /// <param name="rippleDb">Pass-band ripple in dB, in (0, 200].</param>
    /// <param name="low">Lower pass-band edge in Hz, between 0 and sampleRate/2.</param>
    /// <param name="high">Upper pass-band edge in Hz, above <paramref name="low"/> and below sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] Chebyshev1Bandpass(int order, double rippleDb, double low, double high, double sampleRate) =>
        Chebyshev1Band(order, rippleDb, low, high, sampleRate, false);

    /// <summary>Chebyshev type I band-stop from the low-pass prototype of that order, by the bilinear
    /// transform, as <paramref name="order"/> second-order sections <c>[b0, b1, b2, a0, a1, a2]</c>:
    /// pass bands up to low and from high, rippling by rippleDb (conventions: IIR filters).</summary>
    /// <param name="order">Order of the low-pass prototype, 1 to 1000; the filter's order is twice it.</param>
    /// <param name="rippleDb">Pass-band ripple in dB, in (0, 200].</param>
    /// <param name="low">Lower pass-band edge in Hz, between 0 and sampleRate/2.</param>
    /// <param name="high">Upper pass-band edge in Hz, above <paramref name="low"/> and below sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] Chebyshev1Bandstop(int order, double rippleDb, double low, double high, double sampleRate) =>
        Chebyshev1Band(order, rippleDb, low, high, sampleRate, true);

    /// <summary>Chebyshev type II band-pass from the low-pass prototype of that order, by the bilinear
    /// transform, as <paramref name="order"/> second-order sections <c>[b0, b1, b2, a0, a1, a2]</c>:
    /// stop bands up to low and from high, peaks at −attenuationDb (conventions: IIR filters).</summary>
    /// <param name="order">Order of the low-pass prototype, 1 to 1000; the filter's order is twice it.</param>
    /// <param name="attenuationDb">Stop-band attenuation in dB, in (0, 200].</param>
    /// <param name="low">Lower stop-band edge in Hz, between 0 and sampleRate/2.</param>
    /// <param name="high">Upper stop-band edge in Hz, above <paramref name="low"/> and below sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] Chebyshev2Bandpass(int order, double attenuationDb, double low, double high, double sampleRate) =>
        Chebyshev2Band(order, attenuationDb, low, high, sampleRate, false);

    /// <summary>Chebyshev type II band-stop from the low-pass prototype of that order, by the bilinear
    /// transform, as <paramref name="order"/> second-order sections <c>[b0, b1, b2, a0, a1, a2]</c>:
    /// stop band [low, high], peaks at −attenuationDb (conventions: IIR filters).</summary>
    /// <param name="order">Order of the low-pass prototype, 1 to 1000; the filter's order is twice it.</param>
    /// <param name="attenuationDb">Stop-band attenuation in dB, in (0, 200].</param>
    /// <param name="low">Lower stop-band edge in Hz, between 0 and sampleRate/2.</param>
    /// <param name="high">Upper stop-band edge in Hz, above <paramref name="low"/> and below sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] Chebyshev2Bandstop(int order, double attenuationDb, double low, double high, double sampleRate) =>
        Chebyshev2Band(order, attenuationDb, low, high, sampleRate, true);

    /// <summary>Elliptic (Cauer) band-pass from the low-pass prototype of that order, by the bilinear
    /// transform, as <paramref name="order"/> second-order sections <c>[b0, b1, b2, a0, a1, a2]</c>:
    /// pass band [low, high] rippling by rippleDb, stop-band peaks at −attenuationDb (conventions: IIR filters).</summary>
    /// <param name="order">Order of the low-pass prototype, 1 to 1000; the filter's order is twice it.</param>
    /// <param name="rippleDb">Pass-band ripple in dB, in (0, <paramref name="attenuationDb"/>).</param>
    /// <param name="attenuationDb">Stop-band attenuation in dB, at most 200.</param>
    /// <param name="low">Lower pass-band edge in Hz, between 0 and sampleRate/2.</param>
    /// <param name="high">Upper pass-band edge in Hz, above <paramref name="low"/> and below sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] EllipticBandpass(int order, double rippleDb, double attenuationDb, double low, double high, double sampleRate) =>
        EllipticBand(order, rippleDb, attenuationDb, low, high, sampleRate, false);

    /// <summary>Elliptic (Cauer) band-stop from the low-pass prototype of that order, by the bilinear
    /// transform, as <paramref name="order"/> second-order sections <c>[b0, b1, b2, a0, a1, a2]</c>:
    /// pass bands up to low and from high rippling by rippleDb, stop-band peaks between them at
    /// −attenuationDb (conventions: IIR filters).</summary>
    /// <param name="order">Order of the low-pass prototype, 1 to 1000; the filter's order is twice it.</param>
    /// <param name="rippleDb">Pass-band ripple in dB, in (0, <paramref name="attenuationDb"/>).</param>
    /// <param name="attenuationDb">Stop-band attenuation in dB, at most 200.</param>
    /// <param name="low">Lower pass-band edge in Hz, between 0 and sampleRate/2.</param>
    /// <param name="high">Upper pass-band edge in Hz, above <paramref name="low"/> and below sampleRate/2.</param>
    /// <param name="sampleRate">Sample rate in Hz.</param>
    public static double[][] EllipticBandstop(int order, double rippleDb, double attenuationDb, double low, double high, double sampleRate) =>
        EllipticBand(order, rippleDb, attenuationDb, low, high, sampleRate, true);

    private static double Theta(int i, int n) => Math.PI / 2 + Math.PI * (2 * i + 1) / (2.0 * n);

    private static double[][] Butterworth(int order, double cutoff, double sampleRate, bool high)
    {
        Order(order);
        return Cascade(order, cutoff, sampleRate, high, i => Complex.FromPolarCoordinates(1, Theta(i, order)));
    }

    private static double[][] Chebyshev1(int order, double rippleDb, double cutoff, double sampleRate, bool high)
    {
        Order(order);
        double mu = Math.Asinh(1 / Math.Sqrt(DbPowerRatio(rippleDb, nameof(rippleDb)))) / order;
        double sh = Math.Sinh(mu), ch = Math.Cosh(mu);
        double[][] rows = Cascade(order, cutoff, sampleRate, high, i => new Complex(sh * Math.Cos(Theta(i, order)), ch * Math.Sin(Theta(i, order))));
        if (order % 2 == 0)
        {
            double g = Math.Pow(10, -rippleDb / 20); // the ripple's low point at DC (or fs/2)
            for (int j = 0; j < 3; j++)
                rows[0][j] *= g;
        }
        return rows;
    }

    private static double[][] Chebyshev2(int order, double attenuationDb, double cutoff, double sampleRate, bool high)
    {
        Order(order);
        double mu = Math.Asinh(Math.Sqrt(DbPowerRatio(attenuationDb, nameof(attenuationDb)))) / order;
        double sh = Math.Sinh(mu), ch = Math.Cosh(mu);
        return Cascade(order, cutoff, sampleRate, high,
            i => 1 / new Complex(sh * Math.Cos(Theta(i, order)), ch * Math.Sin(Theta(i, order))),
            i => 1 / Math.Sin(Theta(i, order)));
    }

    // Descending Landen moduli m_1, m_2, ... of m (complement mp given separately).
    private static List<double> Landen(double m, double mp)
    {
        var ladder = new List<double>();
        while (m > 1e-12)
        {
            (m, mp) = (Math.Pow(m / (1 + mp), 2), 2 * Math.Sqrt(mp) / (1 + mp));
            ladder.Add(m);
        }
        return ladder;
    }

    // Complete elliptic integral of the first kind K(m).
    private static double EllipK(double m, double mp)
    {
        double k = Math.PI / 2;
        foreach (double v in Landen(m, mp))
            k *= 1 + v;
        return k;
    }

    // Jacobi cd(u·K, m) from m's Landen ladder.
    private static Complex Cd(Complex u, List<double> ladder)
    {
        Complex w = Complex.Cos(u * Math.PI / 2);
        for (int j = ladder.Count - 1; j >= 0; j--)
            w = (1 + ladder[j]) * w / (1 + ladder[j] * w * w);
        return w;
    }

    // k and k' from the degree equation K'(k)/K(k) = K'(k1)/(n·K(k1)).
    private static (double K, double Kp) Selectivity(int n, double k1, double k1p)
    {
        double tau = EllipK(k1p, k1) / (n * EllipK(k1, k1p));
        static double Product(double q)
        {
            double p = 4 * Math.Sqrt(q);
            for (int m = 1; Math.Pow(q, 2 * m - 1) > 1e-18; m++)
                p *= Math.Pow((1 + Math.Pow(q, 2 * m)) / (1 + Math.Pow(q, 2 * m - 1)), 4);
            return p;
        }
        if (tau >= 1)
        {
            double k = Product(Math.Exp(-Math.PI * tau));
            return (k, Math.Sqrt((1 - k) * (1 + k)));
        }
        double kp = Product(Math.Exp(-Math.PI / tau));
        return (Math.Sqrt((1 - kp) * (1 + kp)), kp);
    }

    // The elliptic prototype's pole i and pair i's zero frequency (edge 1).
    private static (Func<int, Complex> Poles, Func<int, double> Zeros) EllipticPrototype(int order, double rippleDb, double attenuationDb)
    {
        double ep = Math.Sqrt(DbPowerRatio(rippleDb, nameof(rippleDb)));
        double es = Math.Sqrt(DbPowerRatio(attenuationDb, nameof(attenuationDb)));
        if (!(rippleDb < attenuationDb))
            throw new ArgumentException("rippleDb must be less than attenuationDb.", nameof(attenuationDb));
        double k1 = ep / es, k1p = Math.Sqrt((1 - k1) * (1 + k1));
        if (k1p == 0) // K(k1) is infinite, so tau and k' are 0 (and the Landen ladder never ends)
            throw new ArgumentException("The transition band is too narrow for double precision (k' < 1e-6): rippleDb and attenuationDb round to the same epsilon.", nameof(attenuationDb));
        var (k, kp) = Selectivity(order, k1, k1p);
        if (!(kp >= 1e-6)) // the stop band would start within k'²/2 (5e-13) of the cutoff
            throw new ArgumentException("The transition band is too narrow for double precision (k' < 1e-6): the order is too high for rippleDb and attenuationDb.", nameof(order));
        double y = 1 / ep, prev = k1;
        foreach (double v in Landen(k1, k1p))
        {
            y = 2 * y / ((1 + v) * (1 + Math.Sqrt(1 + prev * prev * y * y)));
            prev = v;
        }
        double v0 = 2 / Math.PI * Math.Asinh(y) / order;
        List<double> ladder = Landen(k, kp);
        return (i => Complex.ImaginaryOne * Cd(new Complex((2.0 * i + 1) / order, -v0), ladder),
            i => 1 / (k * Cd((2.0 * i + 1) / order, ladder).Real));
    }

    private static double[][] Elliptic(int order, double rippleDb, double attenuationDb, double cutoff, double sampleRate, bool high)
    {
        Order(order);
        var (poles, zeros) = EllipticPrototype(order, rippleDb, attenuationDb);
        double[][] rows = Cascade(order, cutoff, sampleRate, high, poles, zeros);
        if (order % 2 == 0)
        {
            double g = Math.Pow(10, -rippleDb / 20); // the ripple's low point at DC (or fs/2)
            for (int j = 0; j < 3; j++)
                rows[0][j] *= g;
        }
        return rows;
    }

    // 10^(x/10) − 1 for 0 < x ≤ 200 dB, without losing digits for small x.
    private static double DbPowerRatio(double x, string name)
    {
        if (!(Check.Finite(x, name) > 0 && x <= 200))
            throw new ArgumentOutOfRangeException(name, x, "must be in (0, 200] dB");
        double y = x * Math.Log(10) / 10; // expm1(y), which .NET lacks: Exp(y) − 1 loses digits for small y
        double eps2 = y < 1e-5 ? y + y * y / 2 + y * y * y / 6 : Math.Exp(y) - 1;
        if (eps2 == 0)
            throw new ArgumentException("too small for double precision: 10^(x/10) − 1 rounds to 0.", name);
        return eps2;
    }

    private static void Order(int order)
    {
        if (order is < 1 or > 1000)
            throw new ArgumentOutOfRangeException(nameof(order), order, "must be between 1 and 1000");
    }

    // The design's sections, if each is finite and strictly stable; a cutoff (or band edge) too near
    // 0 or fs/2 rounds to a pole on the unit circle and is rejected.
    private static double[][] Usable(List<double[]> rows)
    {
        foreach (double[] r in rows)
            if (!(Array.TrueForAll(r, double.IsFinite) && Math.Abs(r[5]) < 1 && Math.Abs(r[4]) < 1 + r[5]))
                throw new ArgumentException("the design rounds to a pole on or outside the unit circle: the cutoff is too "
                    + "close to 0 or sampleRate/2 (or the dB value too small) for double precision");
        return [.. rows];
    }

    // Sections from the analog prototype poles (cutoff 1) and, for pair i, zeros at s = ±j·zeros(i)
    // (default: Butterworth's, at infinity): low-pass or high-pass, prewarped bilinear transform,
    // Butterworth section order and unit gain at DC or fs/2.
    private static double[][] Cascade(int order, double cutoff, double sampleRate, bool high, Func<int, Complex> prototype,
        Func<int, double>? zeros = null)
    {
        double k = Math.Tan(Math.PI * BandEdge(cutoff, Check.PositiveFinite(sampleRate, nameof(sampleRate)), nameof(cutoff)));
        double zero = high ? 1 : -1; // zeros at z = 1 (high-pass) or z = -1 (low-pass)

        // Prototype pole i scaled to the prewarped cutoff, through the bilinear transform.
        Complex Pole(int i)
        {
            Complex s = high ? k / prototype(i) : k * prototype(i);
            return (1 + s) / (1 - s);
        }

        var rows = new List<double[]>();
        if (order % 2 == 1)
        {
            double p = Pole((order - 1) / 2).Real;
            double g = high ? (1 + p) / 2 : (1 - p) / 2; // unit gain at fs/2 or DC
            rows.Add([g, -zero * g, 0, 1, -p, 0]);
        }
        for (int i = order / 2 - 1; i >= 0; i--)
        {
            Complex z = Pole(i);
            double a1 = -2 * z.Real, a2 = z.Magnitude * z.Magnitude;
            // Numerator 1 − 2c z⁻¹ + z⁻²: a double zero at z = zero, or a pair on the circle; reference =
            // 2 + 2·zero·c, its value at z = −zero, exactly.
            double c = zero, reference = 4;
            if (zeros is not null)
            {
                double w = high ? k / zeros(i) : k * zeros(i);
                c = (1 - w * w) / (1 + w * w);
                reference = high ? 4 / (1 + w * w) : 4 * w * w / (1 + w * w);
            }
            double g = (1 - zero * a1 + a2) / reference; // unit gain at the reference z = -zero
            rows.Add([g, -2 * c * g, g, 1, a1, a2]);
        }
        return Usable(rows);
    }

    private static double[][] ButterworthBand(int order, double low, double high, double sampleRate, bool stop)
    {
        Order(order);
        return Band(order, low, high, sampleRate, stop, i => Complex.FromPolarCoordinates(1, Theta(i, order)), unit: true);
    }

    // Type I prototype poles for ripple db (inverse: type II, their reciprocals, for attenuation db).
    private static Func<int, Complex> ChebyshevPoles(int n, double db, string name, bool inverse)
    {
        double eps2 = DbPowerRatio(db, name);
        double mu = Math.Asinh(inverse ? Math.Sqrt(eps2) : 1 / Math.Sqrt(eps2)) / n;
        double sh = Math.Sinh(mu), ch = Math.Cosh(mu);
        return i =>
        {
            var p = new Complex(sh * Math.Cos(Theta(i, n)), ch * Math.Sin(Theta(i, n)));
            return inverse ? 1 / p : p;
        };
    }

    private static double[][] Chebyshev1Band(int order, double rippleDb, double low, double high, double sampleRate, bool stop)
    {
        Order(order);
        double[][] rows = Band(order, low, high, sampleRate, stop, ChebyshevPoles(order, rippleDb, nameof(rippleDb), false));
        if (order % 2 == 0)
        {
            double g = Math.Pow(10, -rippleDb / 20); // the ripple's low point at the reference
            for (int j = 0; j < 3; j++)
                rows[0][j] *= g;
        }
        return rows;
    }

    private static double[][] EllipticBand(int order, double rippleDb, double attenuationDb, double low, double high, double sampleRate, bool stop)
    {
        Order(order);
        var (poles, zeros) = EllipticPrototype(order, rippleDb, attenuationDb);
        double[][] rows = Band(order, low, high, sampleRate, stop, poles, zeros);
        if (order % 2 == 0)
        {
            double g = Math.Pow(10, -rippleDb / 20); // the ripple's low point at the reference
            for (int j = 0; j < 3; j++)
                rows[0][j] *= g;
        }
        return rows;
    }

    private static double[][] Chebyshev2Band(int order, double attenuationDb, double low, double high, double sampleRate, bool stop)
    {
        Order(order);
        return Band(order, low, high, sampleRate, stop, ChebyshevPoles(order, attenuationDb, nameof(attenuationDb), true),
            i => 1 / Math.Sin(Theta(i, order)));
    }

    // Band-pass or band-stop sections from the low-pass prototype's poles (edge 1) and, for pair i,
    // zeros at s = ±j·zeros(i) (default: at infinity), with the prototype's gain (unit: the poles are
    // on the unit circle, so the pair gains are exactly 1).
    private static double[][] Band(int order, double low, double high, double sampleRate, bool stop,
        Func<int, Complex> prototype, Func<int, double>? zeros = null, bool unit = false)
    {
        double fs = Check.PositiveFinite(sampleRate, nameof(sampleRate));
        double lo = Math.Tan(Math.PI * BandEdge(low, fs, nameof(low)));
        double hi = Math.Tan(Math.PI * BandEdge(high, fs, nameof(high)));
        if (lo >= hi)
            throw new ArgumentException("low must be below high", nameof(low));
        double w2 = lo * hi, bw = hi - lo; // center squared and width, prewarped
        var rows = new List<double[]>();

        // Analog section with poles at s and its conjugate (sigma = Re s, m = |s|²) times gain, through
        // the bilinear transform s = (1 − z⁻¹)/(1 + z⁻¹), divided by a0; numerator s² + zero2 if
        // given, else as for Butterworth.
        void Section(double sigma, double m, double gain, double? zero2)
        {
            double a0 = 1 - 2 * sigma + m;
            double[] b = zero2 is { } z2 ? [1 + z2, 2 * (z2 - 1), 1 + z2] // (s² + zero2) / ...
                : stop ? [1 + w2, 2 * (w2 - 1), 1 + w2] // (s² + w2) / ...
                : [bw, 0, -bw]; // bw·s / ...
            rows.Add([gain * b[0] / a0, gain * b[1] / a0, gain * b[2] / a0, 1, 2 * (m - 1) / a0, (1 + 2 * sigma + m) / a0]);
        }

        if (order % 2 == 1) // the real pole p maps to s² − c·s + w2, one section whatever its roots
        {
            double p = prototype((order - 1) / 2).Real;
            double c = stop ? bw / p : bw * p;
            Section(c / 2, w2, stop ? 1 : -p, null);
        }
        for (int i = order / 2 - 1; i >= 0; i--)
        {
            Complex p = prototype(i);
            Complex c = stop ? bw / p : bw * p; // the pole's two images: roots of s² − c·s + w2
            Complex r = Complex.Sqrt(c * c - 4 * w2);
            Complex s1 = (c + r) / 2, s2 = (c - r) / 2;
            if (s2.Magnitude < s1.Magnitude)
                (s1, s2) = (s2, s1);
            double gain = stop || unit ? 1 : p.Magnitude;
            double? z1 = null, z2 = null;
            if (zeros is not null) // j·omega maps to j·wHi and j·wLo, wHi·wLo = w2
            {
                double d = stop ? bw / zeros(i) : bw * zeros(i);
                double wHi = (d + Math.Sqrt(d * d + 4 * w2)) / 2, wLo = w2 / wHi;
                gain = stop ? 1 : p.Magnitude / zeros(i);
                (z1, z2) = (wLo * wLo, wHi * wHi);
            }
            Section(s1.Real, s1.Magnitude * s1.Magnitude, gain, z1);
            Section(s2.Real, s2.Magnitude * s2.Magnitude, gain, z2);
        }
        return Usable(rows);
    }

    /// <summary>The sections run forward, then backward, over the samples extended by
    /// <paramref name="pad"/> samples of odd reflection at each end, each pass starting in its
    /// steady state; zero phase, magnitude |H|² (conventions: IIR filters).</summary>
    /// <param name="sos">Sections <c>[b0, b1, b2, a0, a1, a2]</c>, none with a pole at z = 1.</param>
    /// <param name="samples">Real samples, more than <paramref name="pad"/>.</param>
    /// <param name="pad">Samples of extension at each end; default 3·(2·sections + 1).</param>
    public static double[] ZeroPhaseFilter(double[][] sos, ReadOnlySpan<double> samples, int? pad = null)
    {
        var (s, p) = ZeroPhaseCheck(sos, samples.Length, pad);
        foreach (double v in samples)
            if (!double.IsFinite(v))
                throw new ArgumentException("samples must be finite: one non-finite sample spoils every output", nameof(samples));
        double[] y = new double[samples.Length + 2 * p];
        for (int i = 0; i < p; i++)
        {
            y[i] = 2 * samples[0] - samples[p - i];
            y[p + samples.Length + i] = 2 * samples[^1] - samples[samples.Length - 2 - i];
        }
        samples.CopyTo(y.AsSpan(p));
        SteadyPass(s, y);
        Array.Reverse(y);
        SteadyPass(s, y);
        Array.Reverse(y);
        return y[p..(p + samples.Length)];
    }

    /// <summary>The sections run forward, then backward, over complex samples; otherwise as for
    /// real samples.</summary>
    /// <param name="sos">Sections <c>[b0, b1, b2, a0, a1, a2]</c>, none with a pole at z = 1.</param>
    /// <param name="samples">Complex samples, more than <paramref name="pad"/>.</param>
    /// <param name="pad">Samples of extension at each end; default 3·(2·sections + 1).</param>
    public static Complex[] ZeroPhaseFilter(double[][] sos, ReadOnlySpan<Complex> samples, int? pad = null)
    {
        var (s, p) = ZeroPhaseCheck(sos, samples.Length, pad);
        foreach (Complex v in samples)
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite: one non-finite sample spoils every output", nameof(samples));
        Complex[] y = new Complex[samples.Length + 2 * p];
        for (int i = 0; i < p; i++)
        {
            y[i] = 2 * samples[0] - samples[p - i];
            y[p + samples.Length + i] = 2 * samples[^1] - samples[samples.Length - 2 - i];
        }
        samples.CopyTo(y.AsSpan(p));
        SteadyPass(s, y);
        Array.Reverse(y);
        SteadyPass(s, y);
        Array.Reverse(y);
        return y[p..(p + samples.Length)];
    }

    private static (double[][] Sos, int Pad) ZeroPhaseCheck(double[][] sos, int length, int? pad)
    {
        double[][] s = CheckSos(sos);
        if (Array.Exists(s, r => 1 + r[4] + r[5] == 0))
            throw new ArgumentException("every section needs 1 + a1 + a2 != 0 (no pole at z = 1)", nameof(sos));
        int p = pad ?? 3 * (2 * s.Length + 1);
        ArgumentOutOfRangeException.ThrowIfNegative(p, nameof(pad));
        if (length <= p)
            throw new ArgumentException("samples must be longer than pad", nameof(pad));
        if (length + 2L * p > Array.MaxLength)
            throw new ArgumentException("samples plus twice pad must fit in one array", nameof(pad));
        return (s, p);
    }

    // Each section starts in its steady state for a constant input equal to the first sample it sees.
    private static void SteadyPass(double[][] sos, double[] y)
    {
        double u = y[0];
        foreach (double[] c in sos)
        {
            double g = (c[0] + c[1] + c[2]) / (1 + c[4] + c[5]);
            double s2 = (c[2] - c[5] * g) * u; // transposed direct form II, as if u had always been the input
            double s1 = (c[1] - c[4] * g) * u + s2;
            for (int i = 0; i < y.Length; i++)
            {
                double v = y[i], o = c[0] * v + s1;
                s1 = c[1] * v - c[4] * o + s2;
                s2 = c[2] * v - c[5] * o;
                y[i] = o;
            }
            u = g * u;
        }
    }

    private static void SteadyPass(double[][] sos, Complex[] y)
    {
        Complex u = y[0];
        foreach (double[] c in sos)
        {
            double g = (c[0] + c[1] + c[2]) / (1 + c[4] + c[5]);
            Complex s2 = (c[2] - c[5] * g) * u;
            Complex s1 = (c[1] - c[4] * g) * u + s2;
            for (int i = 0; i < y.Length; i++)
            {
                Complex v = y[i], o = c[0] * v + s1;
                s1 = c[1] * v - c[4] * o + s2;
                s2 = c[2] * v - c[5] * o;
                y[i] = o;
            }
            u = g * u;
        }
    }

    /// <summary>Throws unless the taps are non-empty and finite.</summary>
    internal static void CheckTaps(ReadOnlySpan<double> taps)
    {
        if (taps.IsEmpty)
            throw new ArgumentException("taps must be non-empty", nameof(taps));
        foreach (double t in taps)
            if (!double.IsFinite(t))
                throw new ArgumentException("taps must be finite", nameof(taps));
    }

    private static double[] FirDesign(int numTaps, (double Sign, double Nu)[] ideal, double reference, WindowType window, double? beta)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(numTaps, 1);
        double[] w = Spectral.Window(window, numTaps, true, beta, nameof(window));
        var h = new double[numTaps];
        double gain = 0;
        for (int n = 0; n < numTaps; n++)
        {
            double t = n - (numTaps - 1) / 2.0, d = 0;
            foreach (var (sign, nu) in ideal)
                d += sign * 2 * nu * Sinc(2 * nu * t);
            h[n] = d * w[n];
            gain += h[n] * Math.Cos(2 * Math.PI * reference * t);
        }
        if (!(Math.Abs(gain) > 1e-6 * h.Sum(Math.Abs)))
            throw new ArgumentException("too few taps: the design has almost no gain at its reference frequency", nameof(numTaps));
        for (int n = 0; n < numTaps; n++)
            h[n] /= gain;
        return h;
    }

    private static double Sinc(double x) => x == 0 ? 1 : Math.Sin(Math.PI * x) / (Math.PI * x);

    /// <summary>f/fs for a frequency strictly between 0 and fs/2.</summary>
    private static double BandEdge(double f, double fs, string name) =>
        f > 0 && f < fs / 2 ? f / fs : throw new ArgumentOutOfRangeException(name, f, "must be between 0 and sampleRate/2");

    // xName, hName, factorName: the caller's parameters (ADR 0856)
    private static void CheckNonEmpty(int nx, int nh, string xName, string hName)
    {
        if (nx == 0)
            throw new ArgumentException($"{xName} must not be empty", xName);
        if (nh == 0)
            throw new ArgumentException($"{hName} must not be empty", hName);
    }

    private static void CheckUpsample(int n, int factor, string xName, string factorName)
    {
        if (n == 0)
            throw new ArgumentException($"{xName} must not be empty", xName);
        if (factor < 1)
            throw new ArgumentOutOfRangeException(factorName, factor, "must be at least 1");
        _ = checked(n * factor);
    }
}
