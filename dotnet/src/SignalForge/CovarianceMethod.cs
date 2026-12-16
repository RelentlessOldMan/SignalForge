using System.Numerics;

namespace SignalForge;

public static partial class Spectral
{
    /// <summary>The covariance-method AR PSD <c>σ²/(fs·|A|²)</c> of real samples, the coefficients fitted in least
    /// squares to the forward prediction errors (and the backward ones when <paramref name="modified"/>): one-sided
    /// unless <paramref name="oneSided"/> is false (conventions: covariance-method AR PSD; ADR 0680).</summary>
    /// <param name="samples">Finite samples, not all 0, giving more prediction errors than <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="order">The AR order <c>p</c>, at least 1.</param>
    /// <param name="modified">Fit the backward prediction errors too (Marple's modified covariance method).</param>
    /// <param name="nfft">Number of frequency bins, at least <c>order + 1</c>; null for the input length.</param>
    /// <param name="oneSided">Fold to bins 0 … ⌊nfft/2⌋, as Welch.</param>
    /// <returns>The density, with <c>NumSegments = 1</c> and <c>EnbwHz = fs/N</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the fit is degenerate.</exception>
    public static SpectralDensity CovarianceMethodPsd(ReadOnlySpan<double> samples, double sampleRate, int order,
        bool modified = false, int? nfft = null, bool oneSided = true) =>
        CovarianceMethod(ToComplex(samples), sampleRate, order, modified, nfft, oneSided);

    /// <summary>The two-sided, shifted covariance-method AR PSD <c>σ²/(fs·|A|²)</c> of complex samples
    /// (conventions: covariance-method AR PSD; ADR 0680).</summary>
    /// <param name="samples">Finite samples, not all 0, giving more prediction errors than <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="order">The AR order <c>p</c>, at least 1.</param>
    /// <param name="modified">Fit the backward prediction errors too (Marple's modified covariance method).</param>
    /// <param name="nfft">Number of frequency bins, at least <c>order + 1</c>; null for the input length.</param>
    /// <returns>The density, with <c>NumSegments = 1</c> and <c>EnbwHz = fs/N</c>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the fit is degenerate.</exception>
    public static SpectralDensity CovarianceMethodPsd(ReadOnlySpan<Complex> samples, double sampleRate, int order,
        bool modified = false, int? nfft = null) =>
        CovarianceMethod(samples.ToArray(), sampleRate, order, modified, nfft, oneSided: false);

    private static SpectralDensity CovarianceMethod(Complex[] x, double sampleRate, int order, bool modified, int? nfft,
        bool oneSided)
    {
        double top = 0;
        foreach (Complex v in x)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(x));
            top = Math.Max(top, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        }
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        int n = x.Length, p = order;
        if (p < 1)
            throw new ArgumentOutOfRangeException(nameof(order), "order must be at least 1");
        long rows = (long)(n - p) * (modified ? 2 : 1);
        if (rows <= p)
            throw new ArgumentException("there must be more prediction errors than order", nameof(order));
        int m = nfft ?? n;
        if (m < p + 1)
            throw new ArgumentException("nfft must be at least order + 1", nameof(nfft));
        if (top == 0)
            throw new ArgumentException("the error energy is 0", nameof(x));
        int e = Math.ILogB(top);
        var z = new Complex[n];
        for (int i = 0; i < n; i++)
            z[i] = new Complex(Math.ScaleB(x[i].Real, -e), Math.ScaleB(x[i].Imaginary, -e));
        int r = (int)rows, f = n - p;
        var y = new Complex[r, p];
        var t = new Complex[r];
        for (int i = 0; i < f; i++)
        {
            // forward: Σ a_j x[n−j] = −x[n]; backward: Σ a_j x*[n−p+j] = −x*[n−p], n = p + i
            for (int j = 1; j <= p; j++)
                y[i, j - 1] = z[p + i - j];
            t[i] = -z[p + i];
            if (modified)
            {
                for (int j = 1; j <= p; j++)
                    y[f + i, j - 1] = Complex.Conjugate(z[i + j]);
                t[f + i] = -Complex.Conjugate(z[i]);
            }
        }
        Complex[] c = LeastSquares((Complex[,])y.Clone(), (Complex[])t.Clone())
            ?? throw new ArgumentException("the prediction equations have rank below order", nameof(x));
        foreach (Complex v in c)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("the prediction equations have rank below order", nameof(x));
        }
        double energy = 0;
        for (int i = 0; i < r; i++)
        {
            Complex s = -t[i];
            for (int j = 0; j < p; j++)
                s += y[i, j] * c[j];
            energy += (s.Real * s.Real) + (s.Imaginary * s.Imaginary);
        }
        if (energy == 0)
            throw new ArgumentException("the error energy is 0", nameof(x));
        var buf = new Complex[m];
        buf[0] = Complex.One;
        Array.Copy(c, 0, buf, 1, p);
        Transform(buf);
        var two = new double[m];
        double fm = RateSplit(sampleRate, out int rateExp);
        for (int i = 0; i < m; i++)
        {
            double den = (buf[i].Real * buf[i].Real) + (buf[i].Imaginary * buf[i].Imaginary);
            if (den == 0)
                throw new ArgumentException("the filter must not vanish on a frequency bin", nameof(x));
            two[i] = Math.ScaleB(energy / r / (fm * den), (2 * e) - rateExp);
        }
        var g = new Segments(n, n, 1, [], sampleRate, 1.0, Detrend.None, m);
        return new SpectralDensity(g.Frequencies(oneSided), g.Fold(two, 1.0, oneSided), sampleRate,
            n, 1, oneSided, sampleRate / m, sampleRate / n, m);
    }
}
