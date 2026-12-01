using System.Numerics;

namespace SignalForge;

/// <summary>Wax and Kailath's AIC and MDL for each signal count and the count minimizing each (conventions: signal count selection; ADR 0673).</summary>
/// <param name="Aic">The AIC for counts <c>0 … m − 1</c>.</param>
/// <param name="Mdl">The MDL for counts <c>0 … m − 1</c>.</param>
/// <param name="AicCount">The count minimizing the AIC, the lowest on a tie.</param>
/// <param name="MdlCount">The count minimizing the MDL, the lowest on a tie.</param>
public sealed record SignalCountSelection(double[] Aic, double[] Mdl, int AicCount, int MdlCount);

public static partial class Spectral
{
    /// <summary>The MUSIC pseudospectrum <c>1 / Σ |e(f)ᴴ v_k|²</c> over the noise eigenvectors of the
    /// <paramref name="order"/>-sample snapshot correlation matrix of real samples, at each frequency
    /// (conventions: MUSIC pseudospectrum; ADR 0664).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite, at least one.</param>
    /// <param name="numSignals">Complex exponentials in the signal (a real tone is two), from 1 to
    /// <paramref name="order"/> − 1.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns>One dimensionless value per frequency, at least <c>1/order</c>; +∞ where the sum is 0.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] MusicPseudospectrum(ReadOnlySpan<double> samples, double sampleRate, ReadOnlySpan<double> frequencies,
        int numSignals, int order, bool forwardBackward = false) =>
        MusicPseudospectrum((ReadOnlySpan<Complex>)ToComplex(samples), sampleRate, frequencies, numSignals, order, forwardBackward);

    /// <summary>The MUSIC pseudospectrum <c>1 / Σ |e(f)ᴴ v_k|²</c> over the noise eigenvectors of the
    /// <paramref name="order"/>-sample snapshot correlation matrix of complex samples, at each frequency
    /// (conventions: MUSIC pseudospectrum; ADR 0664).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite, at least one.</param>
    /// <param name="numSignals">Complex exponentials in the signal, from 1 to <paramref name="order"/> − 1.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns>One dimensionless value per frequency, at least <c>1/order</c>; +∞ where the sum is 0.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] MusicPseudospectrum(ReadOnlySpan<Complex> samples, double sampleRate, ReadOnlySpan<double> frequencies,
        int numSignals, int order, bool forwardBackward = false)
    {
        double top = CheckSubspace(samples, sampleRate, numSignals, order);
        CheckFrequencies(frequencies);
        int m = order;
        var (values, vectors) = CorrelationEigen(samples, top, order, forwardBackward);
        int[] idx = [.. Enumerable.Range(0, m).OrderBy(k => values[k])];
        var result = new double[frequencies.Length];
        var steer = new Complex[m];
        for (int fi = 0; fi < frequencies.Length; fi++)
        {
            ConjugateSteering(frequencies[fi], sampleRate, steer);
            double sum = 0;
            for (int k = 0; k < m - numSignals; k++)
            {
                Complex proj = Complex.Zero;
                for (int i = 0; i < m; i++)
                    proj += steer[i] * vectors[i, idx[k]];
                sum += proj.Real * proj.Real + proj.Imaginary * proj.Imaginary;
            }
            result[fi] = 1.0 / sum;
        }
        return result;
    }

    private static void CheckFrequencies(ReadOnlySpan<double> frequencies)
    {
        if (frequencies.IsEmpty)
            throw new ArgumentException("frequencies must not be empty", nameof(frequencies));
        foreach (double f in frequencies)
        {
            if (!double.IsFinite(f))
                throw new ArgumentException("frequencies must be finite", nameof(frequencies));
        }
    }

    // conj(e(f)) into steer, the exact remainder first (ADR 0665): f/fs can overflow, and (f/fs)·i can.
    private static void ConjugateSteering(double f, double sampleRate, Complex[] steer)
    {
        double c0 = f % sampleRate / sampleRate;
        for (int i = 0; i < steer.Length; i++)
        {
            double c = c0 * i, turn = 2.0 * Math.PI * (c - Math.Round(c, MidpointRounding.ToEven));
            steer[i] = new Complex(Math.Cos(turn), -Math.Sin(turn));
        }
    }

    /// <summary>The minimum-norm pseudospectrum <c>1 / |e(f)ᴴ d|²</c> of real samples, <c>d</c> the vector of
    /// the noise subspace with first element 1 and the least norm, at each frequency (conventions: minimum-norm
    /// pseudospectrum; ADR 0676).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite, at least one.</param>
    /// <param name="numSignals">Complex exponentials in the signal (a real tone is two), from 1 to
    /// <paramref name="order"/> − 1.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns>One dimensionless value per frequency; +∞ where <c>e(f)ᴴ d</c> is 0.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the first unit vector lies in the
    /// signal subspace.</exception>
    public static double[] MinNormPseudospectrum(ReadOnlySpan<double> samples, double sampleRate, ReadOnlySpan<double> frequencies,
        int numSignals, int order, bool forwardBackward = false) =>
        MinNormPseudospectrum((ReadOnlySpan<Complex>)ToComplex(samples), sampleRate, frequencies, numSignals, order, forwardBackward);

    /// <summary>The minimum-norm pseudospectrum <c>1 / |e(f)ᴴ d|²</c> of complex samples, <c>d</c> the vector of
    /// the noise subspace with first element 1 and the least norm, at each frequency (conventions: minimum-norm
    /// pseudospectrum; ADR 0676).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite, at least one.</param>
    /// <param name="numSignals">Complex exponentials in the signal, from 1 to <paramref name="order"/> − 1.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns>One dimensionless value per frequency; +∞ where <c>e(f)ᴴ d</c> is 0.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the first unit vector lies in the
    /// signal subspace.</exception>
    public static double[] MinNormPseudospectrum(ReadOnlySpan<Complex> samples, double sampleRate, ReadOnlySpan<double> frequencies,
        int numSignals, int order, bool forwardBackward = false)
    {
        double top = CheckSubspace(samples, sampleRate, numSignals, order);
        CheckFrequencies(frequencies);
        int m = order;
        var (values, vectors) = CorrelationEigen(samples, top, order, forwardBackward);
        int[] idx = [.. Enumerable.Range(0, m).OrderBy(k => values[k])];
        // The noise projector's first column, P u1 = Σ v_k conj(v_k[0]); its first element is Σ |v_k[0]|²,
        // real and 0 only when u1 lies in the signal subspace.
        double first = 0;
        var w = new Complex[m];
        for (int k = 0; k < m - numSignals; k++)
        {
            Complex v0 = vectors[0, idx[k]];
            first += v0.Real * v0.Real + v0.Imaginary * v0.Imaginary;
            for (int i = 0; i < m; i++)
                w[i] += vectors[i, idx[k]] * Complex.Conjugate(v0);
        }
        if (first == 0)
            throw new ArgumentException("the first unit vector lies in the signal subspace (ADR 0676)", nameof(samples));
        // 1/|e(f)ᴴ d|² with d = w/first, as (first/|e(f)ᴴ w|)²: d itself can overflow when first is tiny, and
        // the value is at least first/m.
        var result = new double[frequencies.Length];
        var steer = new Complex[m];
        for (int fi = 0; fi < frequencies.Length; fi++)
        {
            ConjugateSteering(frequencies[fi], sampleRate, steer);
            Complex proj = Complex.Zero;
            for (int i = 0; i < m; i++)
                proj += steer[i] * w[i];
            double r = first / Complex.Abs(proj);
            result[fi] = r * r;
        }
        return result;
    }

    /// <summary>Johnson's eigenvector-method pseudospectrum <c>1 / Σ |e(f)ᴴ v_k|²/λ_k</c> over the noise eigenpairs
    /// of the <paramref name="order"/>-sample snapshot correlation matrix of real samples, at each frequency
    /// (conventions: eigenvector pseudospectrum; ADR 0677).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite, at least one.</param>
    /// <param name="numSignals">Complex exponentials in the signal (a real tone is two), from 1 to
    /// <paramref name="order"/> − 1.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns>One value per frequency in sample units squared; +∞ where the sum is 0 or the value overflows.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the smallest noise eigenvalue is not
    /// positive.</exception>
    public static double[] EigenvectorPseudospectrum(ReadOnlySpan<double> samples, double sampleRate, ReadOnlySpan<double> frequencies,
        int numSignals, int order, bool forwardBackward = false) =>
        EigenvectorPseudospectrum((ReadOnlySpan<Complex>)ToComplex(samples), sampleRate, frequencies, numSignals, order, forwardBackward);

    /// <summary>Johnson's eigenvector-method pseudospectrum <c>1 / Σ |e(f)ᴴ v_k|²/λ_k</c> over the noise eigenpairs
    /// of the <paramref name="order"/>-sample snapshot correlation matrix of complex samples, at each frequency
    /// (conventions: eigenvector pseudospectrum; ADR 0677).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite, at least one.</param>
    /// <param name="numSignals">Complex exponentials in the signal, from 1 to
    /// <paramref name="order"/> − 1.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns>One value per frequency in sample units squared; +∞ where the sum is 0 or the value overflows.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the smallest noise eigenvalue is not
    /// positive.</exception>
    public static double[] EigenvectorPseudospectrum(ReadOnlySpan<Complex> samples, double sampleRate, ReadOnlySpan<double> frequencies,
        int numSignals, int order, bool forwardBackward = false)
    {
        double top = CheckSubspace(samples, sampleRate, numSignals, order);
        CheckFrequencies(frequencies);
        int m = order, e = Math.ILogB(top); // CorrelationEigen divided the samples by 2^e
        var (values, vectors) = CorrelationEigen(samples, top, order, forwardBackward);
        int[] idx = [.. Enumerable.Range(0, m).OrderBy(k => values[k])];
        double low = values[idx[0]];
        if (!(low > 0))
            throw new ArgumentException("a noise eigenvalue is not positive (ADR 0677)", nameof(samples));
        var result = new double[frequencies.Length];
        var steer = new Complex[m];
        for (int fi = 0; fi < frequencies.Length; fi++)
        {
            ConjugateSteering(frequencies[fi], sampleRate, steer);
            double sum = 0;
            for (int k = 0; k < m - numSignals; k++)
            {
                Complex proj = Complex.Zero;
                for (int i = 0; i < m; i++)
                    proj += steer[i] * vectors[i, idx[k]];
                // Weighted by λ_min/λ_k, in (0, 1]: 1/λ_k overflows for a subnormal λ_k.
                sum += (proj.Real * proj.Real + proj.Imaginary * proj.Imaginary) * (low / values[idx[k]]);
            }
            result[fi] = Math.ScaleB(low / sum, 2 * e);
        }
        return result;
    }

    /// <summary>Capon's minimum-variance spectrum <c>1 / (e(f)ᴴ R̂⁻¹ e(f))</c>, <c>R̂</c> the mean
    /// <paramref name="order"/>-sample snapshot correlation matrix of real samples, at each frequency
    /// (conventions: Capon spectrum; ADR 0678).</summary>
    /// <param name="samples">Finite samples, not all 0, giving at least <paramref name="order"/> snapshots
    /// (N − order + 1, twice that with forward-backward).</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite, at least one.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns>One value per frequency in sample units squared.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, there are fewer snapshots than
    /// <paramref name="order"/>, or the correlation matrix is singular.</exception>
    public static double[] CaponSpectrum(ReadOnlySpan<double> samples, double sampleRate, ReadOnlySpan<double> frequencies,
        int order, bool forwardBackward = false) =>
        CaponSpectrum((ReadOnlySpan<Complex>)ToComplex(samples), sampleRate, frequencies, order, forwardBackward);

    /// <summary>Capon's minimum-variance spectrum <c>1 / (e(f)ᴴ R̂⁻¹ e(f))</c>, <c>R̂</c> the mean
    /// <paramref name="order"/>-sample snapshot correlation matrix of complex samples, at each frequency
    /// (conventions: Capon spectrum; ADR 0678).</summary>
    /// <param name="samples">Finite samples, not all 0, giving at least <paramref name="order"/> snapshots
    /// (N − order + 1, twice that with forward-backward).</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="frequencies">Frequencies in Hz, finite, at least one.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns>One value per frequency in sample units squared.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, there are fewer snapshots than
    /// <paramref name="order"/>, or the correlation matrix is singular.</exception>
    public static double[] CaponSpectrum(ReadOnlySpan<Complex> samples, double sampleRate, ReadOnlySpan<double> frequencies,
        int order, bool forwardBackward = false)
    {
        double top = CheckSubspace(samples, sampleRate, 1, order);
        int m = order, snapshots = (samples.Length - m + 1) * (forwardBackward ? 2 : 1);
        if (snapshots < m)
            throw new ArgumentException("there must be at least order snapshots", nameof(samples));
        CheckFrequencies(frequencies);
        int e = Math.ILogB(top); // CorrelationEigen divided the samples by 2^e
        var (values, vectors) = CorrelationEigen(samples, top, order, forwardBackward);
        double low = values.Min();
        if (!(low > 0))
            throw new ArgumentException("the correlation matrix is singular (ADR 0678)", nameof(samples));
        var result = new double[frequencies.Length];
        var steer = new Complex[m];
        for (int fi = 0; fi < frequencies.Length; fi++)
        {
            ConjugateSteering(frequencies[fi], sampleRate, steer);
            double sum = 0;
            for (int k = 0; k < m; k++)
            {
                Complex proj = Complex.Zero;
                for (int i = 0; i < m; i++)
                    proj += steer[i] * vectors[i, k];
                // R⁻¹ = Σ v_k v_kᴴ/λ_k, weighted by λ_min/λ_k as in ADR 0677.
                sum += (proj.Real * proj.Real + proj.Imaginary * proj.Imaginary) * (low / values[k]);
            }
            result[fi] = Math.ScaleB(low / sum / snapshots, 2 * e);
        }
        return result;
    }

    /// <summary>The <paramref name="order"/> eigenvalues of the snapshot correlation matrix of the MUSIC
    /// pseudospectrum of real samples, largest first, in sample units squared: their spread separates signal
    /// from noise when choosing the signal count (conventions: correlation eigenvalues; ADR 0672).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns><paramref name="order"/> eigenvalues, descending.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or an eigenvalue overflows.</exception>
    public static double[] CorrelationEigenvalues(ReadOnlySpan<double> samples, int order, bool forwardBackward = false) =>
        CorrelationEigenvalues((ReadOnlySpan<Complex>)ToComplex(samples), order, forwardBackward);

    /// <summary>The <paramref name="order"/> eigenvalues of the snapshot correlation matrix of the MUSIC
    /// pseudospectrum of complex samples, largest first, in sample units squared: their spread separates signal
    /// from noise when choosing the signal count (conventions: correlation eigenvalues; ADR 0672).</summary>
    /// <param name="samples">Finite samples, not all 0, at least <paramref name="order"/>.</param>
    /// <param name="order">Snapshot length, at least 2 and at most the number of samples.</param>
    /// <param name="forwardBackward">Add <c>J R̄ J</c> to the correlation matrix.</param>
    /// <returns><paramref name="order"/> eigenvalues, descending.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or an eigenvalue overflows.</exception>
    public static double[] CorrelationEigenvalues(ReadOnlySpan<Complex> samples, int order, bool forwardBackward = false)
    {
        double top = CheckSubspace(samples, 1.0, 1, order); // no rate or signal count to check
        var (values, _) = CorrelationEigen(samples, top, order, forwardBackward);
        int e = Math.ILogB(top); // CorrelationEigen divided the samples by 2^e
        double[] lam = [.. values.OrderDescending().Select(v => Math.ScaleB(v, 2 * e))];
        if (lam.Any(v => !double.IsFinite(v)))
            throw new ArgumentException("the eigenvalues overflow", nameof(samples));
        return lam;
    }

    /// <summary>Checks the samples, rate, signal count and order as for MUSIC and ESPRIT, and
    /// returns the largest real or imaginary part.</summary>
    /// <summary>
    /// Wax and Kailath's AIC <c>−2·N·n·L_k + 2k(2m − k)</c> and MDL <c>−N·n·L_k + k(2m − k)·ln(N)/2</c> for signal
    /// counts <c>k = 0 … m − 1</c>, <c>L_k</c> the log of the geometric over the arithmetic mean of the <c>n = m − k</c>
    /// smallest eigenvalues, and the count minimizing each, the lowest on a tie (conventions: signal count selection;
    /// ADR 0673).
    /// </summary>
    /// <param name="eigenvalues">The correlation eigenvalues, such as <see cref="CorrelationEigenvalues(ReadOnlySpan{Complex}, int, bool)"/> returns; any order, finite and positive.</param>
    /// <param name="numSnapshots">The number of snapshots <c>N</c> behind them, at least 1.</param>
    /// <returns>The criteria and the counts.</returns>
    /// <exception cref="ArgumentException">No eigenvalues, one not finite or not positive, or <paramref name="numSnapshots"/> below 1.</exception>
    public static SignalCountSelection SignalCountSelection(ReadOnlySpan<double> eigenvalues, int numSnapshots)
    {
        if (eigenvalues.IsEmpty)
        {
            throw new ArgumentException("at least one eigenvalue is needed", nameof(eigenvalues));
        }

        foreach (double v in eigenvalues)
        {
            if (!double.IsFinite(v))
            {
                throw new ArgumentException("eigenvalues must be finite", nameof(eigenvalues));
            }

            if (!(v > 0))
            {
                throw new ArgumentException("eigenvalues must be positive", nameof(eigenvalues));
            }
        }

        ArgumentOutOfRangeException.ThrowIfLessThan(numSnapshots, 1);
        double[] lam = [.. eigenvalues.ToArray().OrderDescending()];
        int m = lam.Length;
        double[] aic = new double[m];
        double[] mdl = new double[m];
        for (int k = 0; k < m; k++)
        {
            int n = m - k;

            // Both means relative to the largest noise value: the sum cannot overflow, and equal values give 0 exactly.
            double top = lam[k];
            double logTop = Math.Log(top);
            double meanLog = 0;
            double sum = 0;
            for (int i = k; i < m; i++)
            {
                meanLog += Math.Log(lam[i]) - logTop;
                sum += lam[i] / top;
            }

            double ell = (meanLog / n) - Math.Log(sum / n);
            aic[k] = (-2.0 * numSnapshots * n * ell) + (2.0 * k * ((2 * m) - k));
            mdl[k] = (-(double)numSnapshots * n * ell) + (k * ((2 * m) - k) * Math.Log(numSnapshots) / 2);
        }

        return new SignalCountSelection(aic, mdl, Array.IndexOf(aic, aic.Min()), Array.IndexOf(mdl, mdl.Min()));
    }

    private static double CheckSubspace(ReadOnlySpan<Complex> samples, double sampleRate, int numSignals, int order)
    {
        double top = 0;
        foreach (Complex v in samples)
        {
            if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
            top = Math.Max(top, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        }
        if (order < 2)
            throw new ArgumentOutOfRangeException(nameof(order), "order must be at least 2");
        if (order > samples.Length)
            throw new ArgumentOutOfRangeException(nameof(order), "order must be at most the number of samples");
        if (numSignals < 1 || numSignals >= order)
            throw new ArgumentOutOfRangeException(nameof(numSignals), "numSignals must be at least 1 and below order");
        Check.PositiveFinite(sampleRate, nameof(sampleRate));
        return top;
    }

    /// <summary>Eigenvalues and unit eigenvectors of the snapshot correlation matrix of the samples
    /// divided by a power of 2 (conventions: MUSIC pseudospectrum).</summary>
    private static (double[] Values, Complex[,] Vectors) CorrelationEigen(ReadOnlySpan<Complex> samples, double top,
        int order, bool forwardBackward)
    {
        if (top == 0)
            throw new ArgumentException("samples must not all be 0", nameof(samples));

        // The subspaces do not depend on the scale: divided by 2^e first, so R cannot overflow (ADR 0664).
        int e = Math.ILogB(top), m = order, n = samples.Length;
        var x = new Complex[n];
        for (int k = 0; k < n; k++)
            x[k] = new Complex(Math.ScaleB(samples[k].Real, -e), Math.ScaleB(samples[k].Imaginary, -e));
        var r = new Complex[m, m];
        for (int i = 0; i < m; i++)
        {
            for (int j = 0; j <= i; j++)
            {
                Complex s = Complex.Zero;
                for (int k = 0; k <= n - m; k++)
                    s += x[k + i] * Complex.Conjugate(x[k + j]);
                r[i, j] = s;
            }
        }
        if (forwardBackward)
        {
            // R[i, j] + conj(R[m−1−i, m−1−j]), and conj(R[m−1−i, m−1−j]) = R[m−1−j, m−1−i], in the lower triangle.
            var b = (Complex[,])r.Clone();
            for (int i = 0; i < m; i++)
            {
                for (int j = 0; j <= i; j++)
                    r[i, j] = b[i, j] + b[m - 1 - j, m - 1 - i];
            }
        }
        for (int i = 0; i < m; i++)
        {
            r[i, i] = new Complex(r[i, i].Real, 0);
            for (int j = 0; j < i; j++)
                r[j, i] = Complex.Conjugate(r[i, j]);
        }
        return HermitianEigen(r);
    }

    /// <summary>Eigenvalues and unit eigenvectors (columns) of a Hermitian matrix by cyclic complex Jacobi:
    /// each off-diagonal element is made real by a phase on its column, then removed by a real rotation,
    /// until a sweep rotates nothing.</summary>
    private static (double[] Values, Complex[,] Vectors) HermitianEigen(Complex[,] a)
    {
        int m = a.GetLength(0);
        var v = new Complex[m, m];
        for (int i = 0; i < m; i++)
            v[i, i] = Complex.One;
        for (int sweep = 0; sweep < 100; sweep++)
        {
            bool rotated = false;
            for (int p = 0; p < m - 1; p++)
            {
                for (int q = p + 1; q < m; q++)
                {
                    double mag = Complex.Abs(a[p, q]), app = a[p, p].Real, aqq = a[q, q].Real;
                    // Below a rounding of the diagonal it cannot move an eigenvalue.
                    if (mag == 0 || mag <= 1e-17 * Math.Sqrt(Math.Abs(app) * Math.Abs(aqq)))
                        continue;
                    rotated = true;
                    // Column q times e^(−iφ) and row q times e^(iφ), φ = arg a[p, q]: a[p, q] becomes |a[p, q]|.
                    Complex ph = Complex.Conjugate(a[p, q]) / mag;
                    for (int k = 0; k < m; k++)
                    {
                        a[k, q] *= ph;
                        v[k, q] *= ph;
                    }
                    for (int k = 0; k < m; k++)
                        a[q, k] *= Complex.Conjugate(ph);
                    // The real rotation that removes it.
                    double theta = (aqq - app) / (2 * mag);
                    double t = Math.Abs(theta) > 1e150 ? 0.5 / theta
                        : (theta < 0 ? -1.0 : 1.0) / (Math.Abs(theta) + Math.Sqrt(theta * theta + 1));
                    double c = 1 / Math.Sqrt(1 + t * t), s = t * c;
                    for (int k = 0; k < m; k++)
                    {
                        Complex kp = a[k, p], kq = a[k, q];
                        a[k, p] = c * kp - s * kq;
                        a[k, q] = s * kp + c * kq;
                        Complex vp = v[k, p], vq = v[k, q];
                        v[k, p] = c * vp - s * vq;
                        v[k, q] = s * vp + c * vq;
                    }
                    for (int k = 0; k < m; k++)
                    {
                        Complex pk = a[p, k], qk = a[q, k];
                        a[p, k] = c * pk - s * qk;
                        a[q, k] = s * pk + c * qk;
                    }
                    a[p, q] = a[q, p] = Complex.Zero;
                    a[p, p] = new Complex(a[p, p].Real, 0);
                    a[q, q] = new Complex(a[q, q].Real, 0);
                }
            }
            if (!rotated)
                break;
        }
        var values = new double[m];
        for (int i = 0; i < m; i++)
            values[i] = a[i, i].Real;
        return (values, v);
    }
}
