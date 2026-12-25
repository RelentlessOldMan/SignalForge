namespace SignalForge;

/// <summary>Channel coding: error-detecting codes and convolutional codes. Definitions in
/// docs/conventions.md.</summary>
public static class Coding
{
    /// <summary>The CRC of a bit string in the Rocksoft model, as <paramref name="width"/> bits, MSB
    /// first (conventions: CRCs; ADR 0906).</summary>
    /// <param name="bits">The message, bits 0 or 1; whole bytes when <paramref name="reflectIn"/>.</param>
    /// <param name="width">The CRC's width W, in 1 … 64.</param>
    /// <param name="poly">The generator polynomial without its x^W term, below 2^W.</param>
    /// <param name="init">The register's starting value, below 2^W.</param>
    /// <param name="reflectIn">Reverse each byte's bits before they enter the register.</param>
    /// <param name="reflectOut">Reverse the register's W bits at the end.</param>
    /// <param name="xorOut">XORed onto the register last, below 2^W.</param>
    /// <returns>W bits, the register's most significant first.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] Crc(ReadOnlySpan<byte> bits, int width, ulong poly, ulong init = 0, bool reflectIn = false,
        bool reflectOut = false, ulong xorOut = 0)
    {
        foreach (byte b in bits)
        {
            if (b > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
        }
        if (width is < 1 or > 64)
            throw new ArgumentOutOfRangeException(nameof(width), width, "must be in 1 .. 64");
        ulong mask = width == 64 ? ulong.MaxValue : (1UL << width) - 1;
        if ((poly & ~mask) != 0)
            throw new ArgumentOutOfRangeException(nameof(poly), poly, "must be below 2^width");
        if ((init & ~mask) != 0)
            throw new ArgumentOutOfRangeException(nameof(init), init, "must be below 2^width");
        if ((xorOut & ~mask) != 0)
            throw new ArgumentOutOfRangeException(nameof(xorOut), xorOut, "must be below 2^width");
        if (reflectIn && bits.Length % 8 != 0)
            throw new ArgumentException("needs whole bytes: a multiple of 8 bits", nameof(reflectIn));
        int top = width - 1;
        ulong reg = init;
        for (int i = 0; i < bits.Length; i++)
        {
            // reflected input takes each byte's bits last to first
            ulong bit = bits[reflectIn ? (i & ~7) | (7 - (i & 7)) : i];
            ulong shifted = (reg << 1) & mask;
            reg = (((reg >> top) ^ bit) != 0) ? shifted ^ poly : shifted;
        }
        if (reflectOut)
        {
            ulong r = 0;
            for (int i = 0; i < width; i++)
                r |= ((reg >> i) & 1) << (top - i);
            reg = r;
        }
        reg ^= xorOut;
        var output = new byte[width];
        for (int i = 0; i < width; i++)
            output[i] = (byte)((reg >> (top - i)) & 1);
        return output;
    }

    private static void CheckCode(ReadOnlySpan<byte> bits, int constraintLength, ReadOnlySpan<int> generators)
    {
        foreach (byte b in bits)
        {
            if (b > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
        }
        if (constraintLength is < 2 or > 16)
            throw new ArgumentOutOfRangeException(nameof(constraintLength), constraintLength, "must be in 2 .. 16");
        if (generators.IsEmpty)
            throw new ArgumentException("generators must not be empty", nameof(generators));
        foreach (int g in generators)
        {
            if (g <= 0 || g >= 1 << constraintLength)
                throw new ArgumentOutOfRangeException(nameof(generators), g, "must each be in 1 .. 2^constraintLength - 1");
        }
    }

    // the n code bits of every register value r = (input << (K - 1)) | state
    private static byte[,] Outputs(int k, ReadOnlySpan<int> generators)
    {
        var table = new byte[1 << k, generators.Length];
        for (int r = 0; r < 1 << k; r++)
            for (int j = 0; j < generators.Length; j++)
                table[r, j] = (byte)(System.Numerics.BitOperations.PopCount((uint)(r & generators[j])) & 1);
        return table;
    }

    /// <summary>A rate 1/n feedforward convolutional code (conventions: Convolutional codes; ADR 0907).</summary>
    /// <param name="bits">The message, bits 0 or 1.</param>
    /// <param name="constraintLength">The constraint length K, in 2 … 16.</param>
    /// <param name="generators">The n generators, each in 1 … 2^K − 1; bit K − 1 − d taps the input d
    /// steps back.</param>
    /// <param name="terminate">Follow the message with K − 1 zeros, returning the encoder to state 0.</param>
    /// <returns>The code bits, n per input bit in the order of <paramref name="generators"/>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] ConvolutionalEncode(ReadOnlySpan<byte> bits, int constraintLength, ReadOnlySpan<int> generators,
        bool terminate = true)
    {
        CheckCode(bits, constraintLength, generators);
        int k = constraintLength, n = generators.Length, steps = bits.Length + (terminate ? k - 1 : 0);
        byte[,] table = Outputs(k, generators);
        var output = new byte[steps * n];
        int state = 0;
        for (int t = 0; t < steps; t++)
        {
            int r = ((t < bits.Length ? bits[t] : 0) << (k - 1)) | state;
            for (int j = 0; j < n; j++)
                output[(t * n) + j] = table[r, j];
            state = r >> 1;
        }
        return output;
    }

    private static int Steps(int length, int k, int n, bool terminate, string paramName)
    {
        if (length % n != 0)
            throw new ArgumentException($"{paramName} must be a whole number of groups of generators.Length", paramName);
        int steps = length / n;
        if (terminate && steps < k - 1)
            throw new ArgumentException($"{paramName} must hold at least the K - 1 tail groups when terminated", paramName);
        return steps;
    }

    // the Viterbi search: branch(t, dist) fills the cost of every register value at step t
    private static byte[] Trellis(int k, int steps, Action<int, double[]> branch, bool terminate)
    {
        int ns = 1 << (k - 1);
        var metric = new double[ns];
        var next = new double[ns];
        Array.Fill(metric, double.PositiveInfinity);
        metric[0] = 0;
        var dist = new double[1 << k];
        var choice = new bool[steps, ns];
        for (int t = 0; t < steps; t++)
        {
            branch(t, dist);
            for (int s = 0; s < ns; s++)
            {
                // predecessors s0 (low bit 0) and s0 | 1, through registers r0 and r0 | 1
                int s0 = (s << 1) & (ns - 1);
                int r0 = ((s >> (k - 2)) << (k - 1)) | s0;
                double m0 = metric[s0] + dist[r0], m1 = metric[s0 | 1] + dist[r0 | 1];
                choice[t, s] = m1 < m0;
                next[s] = m1 < m0 ? m1 : m0;
            }
            (metric, next) = (next, metric);
        }
        int state = 0;
        if (!terminate)
        {
            for (int s = 1; s < ns; s++)
            {
                if (metric[s] < metric[state])
                    state = s;
            }
        }
        var output = new byte[steps];
        for (int t = steps - 1; t >= 0; t--)
        {
            output[t] = (byte)(state >> (k - 2));
            state = ((state << 1) & (ns - 1)) | (choice[t, state] ? 1 : 0);
        }
        return terminate ? output[..(steps - (k - 1))] : output;
    }

    /// <summary>Hard-decision Viterbi decoding of <see cref="ConvolutionalEncode"/>'s code: the message
    /// whose code word is at the least Hamming distance from <paramref name="bits"/> (conventions:
    /// Convolutional codes; ADR 0907). Ties keep the predecessor state with the 0 low bit, and an
    /// unterminated end the lowest state.</summary>
    /// <param name="bits">The received bits 0 or 1, a whole number of n-bit groups.</param>
    /// <param name="constraintLength">The constraint length K, in 2 … 16.</param>
    /// <param name="generators">The n generators, as for <see cref="ConvolutionalEncode"/>.</param>
    /// <param name="terminate">The path ends in state 0 and the K − 1 tail bits are dropped.</param>
    /// <returns>The decoded message.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] ViterbiDecode(ReadOnlySpan<byte> bits, int constraintLength, ReadOnlySpan<int> generators,
        bool terminate = true)
    {
        CheckCode(bits, constraintLength, generators);
        int k = constraintLength, n = generators.Length;
        int steps = Steps(bits.Length, k, n, terminate, nameof(bits));
        byte[,] table = Outputs(k, generators);
        byte[] y = bits.ToArray();
        return Trellis(k, steps, (t, dist) =>
        {
            for (int r = 0; r < dist.Length; r++)
            {
                int d = 0;
                for (int j = 0; j < n; j++)
                    d += table[r, j] ^ y[(t * n) + j];
                dist[r] = d;
            }
        }, terminate);
    }

    /// <summary>Soft-decision Viterbi decoding of <see cref="ConvolutionalEncode"/>'s code from LLRs,
    /// positive for bit 0 as the demappers give them (conventions: Convolutional codes; ADR 0908). The
    /// branch cost is the sum of |L| over the code bits that disagree with the sign of L, added in the
    /// order of the generators; the least-cost path maximizes the correlation of the code word, mapped
    /// 1 − 2c, with the LLRs. Paths and ties as <see cref="ViterbiDecode"/>.</summary>
    /// <param name="llrs">The received LLRs, finite, a whole number of n-value groups.</param>
    /// <param name="constraintLength">The constraint length K, in 2 … 16.</param>
    /// <param name="generators">The n generators, as for <see cref="ConvolutionalEncode"/>.</param>
    /// <param name="terminate">The path ends in state 0 and the K − 1 tail bits are dropped.</param>
    /// <returns>The decoded message.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] ViterbiDecodeSoft(ReadOnlySpan<double> llrs, int constraintLength, ReadOnlySpan<int> generators,
        bool terminate = true)
    {
        foreach (double v in llrs)
        {
            if (!double.IsFinite(v))
                throw new ArgumentException("llrs must be finite", nameof(llrs));
        }
        CheckCode([], constraintLength, generators);
        int k = constraintLength, n = generators.Length;
        int steps = Steps(llrs.Length, k, n, terminate, nameof(llrs));
        byte[,] table = Outputs(k, generators);
        double[] y = llrs.ToArray();
        double top = 0;
        foreach (double v in y)
            top = Math.Max(top, Math.Abs(v));
        // every path cost is below len · 2^e, 2^e above the largest |L|: scaled to stay below 2^1023, so no
        // cost passes the doubles; exact but in the subnormals (ADR 0973)
        int shift = top > 0 ? Math.ILogB(top) + 1 + (32 - System.Numerics.BitOperations.LeadingZeroCount((uint)y.Length)) - 1023 : 0;
        double[] mag = new double[y.Length];
        for (int i = 0; i < y.Length; i++)
            mag[i] = shift > 0 ? Math.ScaleB(Math.Abs(y[i]), -shift) : Math.Abs(y[i]);
        return Trellis(k, steps, (t, dist) =>
        {
            for (int r = 0; r < dist.Length; r++)
            {
                double d = 0;
                for (int j = 0; j < n; j++)
                {
                    double v = y[(t * n) + j];
                    d += table[r, j] != (v < 0 ? 1 : 0) ? mag[(t * n) + j] : 0.0;
                }
                dist[r] = d;
            }
        }, terminate);
    }

    private static void CheckPattern(ReadOnlySpan<byte> pattern)
    {
        bool any = false;
        foreach (byte p in pattern)
        {
            if (p > 1)
                throw new ArgumentException("pattern must be 0 or 1", nameof(pattern));
            any |= p == 1;
        }
        if (!any)
            throw new ArgumentException("pattern must keep at least one position", nameof(pattern));
    }

    /// <summary>The code bits that <paramref name="pattern"/> keeps: bit i where pattern[i mod P] is 1,
    /// P the pattern's length (conventions: Puncturing; ADR 0910). The bits need not fill whole
    /// periods.</summary>
    /// <param name="bits">The code bits, 0 or 1.</param>
    /// <param name="pattern">The puncturing pattern, 0 or 1, keeping at least one position.</param>
    /// <returns>The kept bits, in order.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] Puncture(ReadOnlySpan<byte> bits, ReadOnlySpan<byte> pattern)
    {
        foreach (byte b in bits)
        {
            if (b > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
        }
        CheckPattern(pattern);
        var output = new List<byte>(bits.Length);
        for (int i = 0; i < bits.Length; i++)
        {
            if (pattern[i % pattern.Length] == 1)
                output.Add(bits[i]);
        }
        return [.. output];
    }

    /// <summary>The inverse placement of <see cref="Puncture"/> for a receiver (conventions:
    /// Puncturing; ADR 0910): the positions <paramref name="pattern"/> keeps filled with
    /// <paramref name="llrs"/> in order and the punctured ones 0.0, an erasure that
    /// <see cref="ViterbiDecodeSoft"/> counts as no information. The values are not checked.</summary>
    /// <param name="llrs">One LLR per kept position.</param>
    /// <param name="pattern">The puncturing pattern, as for <see cref="Puncture"/>.</param>
    /// <param name="length">The number of code bits before puncturing.</param>
    /// <returns>The <paramref name="length"/> values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] Depuncture(ReadOnlySpan<double> llrs, ReadOnlySpan<byte> pattern, int length)
    {
        CheckPattern(pattern);
        ArgumentOutOfRangeException.ThrowIfNegative(length);
        int kept = 0;
        for (int i = 0; i < length; i++)
            kept += pattern[i % pattern.Length];
        if (llrs.Length != kept)
            throw new ArgumentException($"llrs must have {kept} values, one per kept position", nameof(llrs));
        var output = new double[length];
        int j = 0;
        for (int i = 0; i < length; i++)
        {
            if (pattern[i % pattern.Length] == 1)
                output[i] = llrs[j++];
        }
        return output;
    }

    private static int BlockSize<T>(ReadOnlySpan<T> values, int rows, int columns)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rows, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(columns, 1);
        long size = (long)rows * columns;
        if (values.Length % size != 0)
            throw new ArgumentException("values must be a whole number of blocks of rows * columns", nameof(values));
        return (int)Math.Min(size, int.MaxValue);
    }

    /// <summary>Block interleaving (conventions: Block interleaving; ADR 0911): each block of
    /// rows × columns values is written into a rows × columns array row by row and read out column by
    /// column, out[c·rows + r] = in[r·columns + c] within the block.</summary>
    /// <typeparam name="T">The element type.</typeparam>
    /// <param name="values">The values, a whole number of blocks.</param>
    /// <param name="rows">The number of rows, at least 1.</param>
    /// <param name="columns">The number of columns, at least 1.</param>
    /// <returns>The interleaved values.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static T[] BlockInterleave<T>(ReadOnlySpan<T> values, int rows, int columns)
    {
        int size = BlockSize(values, rows, columns);
        var output = new T[values.Length];
        for (int b = 0; b < values.Length; b += size)
        {
            for (int r = 0; r < rows; r++)
            {
                for (int c = 0; c < columns; c++)
                    output[b + (c * rows) + r] = values[b + (r * columns) + c];
            }
        }
        return output;
    }

    /// <summary>The inverse of <see cref="BlockInterleave{T}"/> with the same rows and columns
    /// (conventions: Block interleaving; ADR 0911), which is <see cref="BlockInterleave{T}"/> with the
    /// two swapped.</summary>
    /// <typeparam name="T">The element type.</typeparam>
    /// <param name="values">The interleaved values, a whole number of blocks.</param>
    /// <param name="rows">The number of rows, at least 1.</param>
    /// <param name="columns">The number of columns, at least 1.</param>
    /// <returns>The values in their original order.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static T[] BlockDeinterleave<T>(ReadOnlySpan<T> values, int rows, int columns)
    {
        int size = BlockSize(values, rows, columns);
        var output = new T[values.Length];
        for (int b = 0; b < values.Length; b += size)
        {
            for (int r = 0; r < rows; r++)
            {
                for (int c = 0; c < columns; c++)
                    output[b + (r * columns) + c] = values[b + (c * rows) + r];
            }
        }
        return output;
    }

    private static (long Taps, long Full) Scrambler(ReadOnlySpan<byte> bits, long poly, long seed)
    {
        foreach (byte b in bits)
        {
            if (b > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
        }
        int m = Waveforms.Degree(poly, nameof(poly), 62);
        long full = (1L << m) - 1;
        if (seed < 0 || seed > full)
            throw new ArgumentOutOfRangeException(nameof(seed), seed, "must be in 0 .. 2^m - 1");
        return (poly >> 1, full);
    }

    /// <summary>The self-synchronizing (multiplicative) scrambler of 1 + Σ gᵢxⁱ of degree m
    /// (conventions: Scramblers; ADR 0912): y[t] = x[t] XOR (XOR over gᵢ = 1 of y[t − i]). An additive
    /// scrambler is the bits XOR <see cref="Waveforms.LfsrSequence"/>.</summary>
    /// <param name="bits">The bits, 0 or 1.</param>
    /// <param name="poly">The polynomial, gᵢ in bit i, bit 0 set, degree 1 … 62.</param>
    /// <param name="seed">The m outputs before the stream, y[−m] in the most significant position, in
    /// 0 … 2ᵐ − 1.</param>
    /// <returns>The scrambled bits.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] Scramble(ReadOnlySpan<byte> bits, long poly, long seed = 0)
    {
        var (taps, full) = Scrambler(bits, poly, seed);
        long state = seed;
        var output = new byte[bits.Length];
        // state holds the last m outputs, y[t - i] in bit i - 1
        for (int t = 0; t < bits.Length; t++)
        {
            int y = bits[t] ^ (System.Numerics.BitOperations.PopCount((ulong)(state & taps)) & 1);
            output[t] = (byte)y;
            state = ((state << 1) | (long)y) & full;
        }
        return output;
    }

    /// <summary>The inverse of <see cref="Scramble"/> (conventions: Scramblers; ADR 0912):
    /// x[t] = y[t] XOR (XOR over gᵢ = 1 of y[t − i]). The output is right from bit m on whatever the
    /// seed, and one wrong input bit makes one wrong output bit per term of the polynomial.</summary>
    /// <param name="bits">The scrambled bits, 0 or 1.</param>
    /// <param name="poly">The polynomial, as for <see cref="Scramble"/>.</param>
    /// <param name="seed">The m scrambled bits before the stream, as for <see cref="Scramble"/>.</param>
    /// <returns>The descrambled bits.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] Descramble(ReadOnlySpan<byte> bits, long poly, long seed = 0)
    {
        var (taps, full) = Scrambler(bits, poly, seed);
        long state = seed;
        var output = new byte[bits.Length];
        for (int t = 0; t < bits.Length; t++)
        {
            int y = bits[t];
            output[t] = (byte)(y ^ (System.Numerics.BitOperations.PopCount((ulong)(state & taps)) & 1));
            state = ((state << 1) | (long)y) & full;
        }
        return output;
    }

    private static int HammingBlock(ReadOnlySpan<byte> bits, int parityBits, bool coded, bool extended = false)
    {
        foreach (byte b in bits)
        {
            if (b > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
        }
        if (parityBits < 2 || parityBits > 16)
            throw new ArgumentOutOfRangeException(nameof(parityBits), parityBits, "must be in 2 .. 16");
        int n = (1 << parityBits) - 1;
        int size = coded ? n + (extended ? 1 : 0) : n - parityBits;
        if (bits.Length % size != 0)
            throw new ArgumentException($"must be a whole number of blocks of {size}", nameof(bits));
        return n;
    }

    /// <summary>The (2ʳ − 1, 2ʳ − 1 − r) Hamming code in Hamming's positional form (conventions:
    /// Hamming codes; ADR 0914): in each block of n = 2ʳ − 1 positions numbered from 1, the data fill
    /// the positions that are not powers of two, in order, and parity bit 2ʲ makes the XOR over the
    /// positions with bit j set zero.</summary>
    /// <param name="bits">The data bits, 0 or 1, a whole number of blocks of n − r.</param>
    /// <param name="parityBits">r, in 2 … 16.</param>
    /// <returns>The code bits, n per block.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] HammingEncode(ReadOnlySpan<byte> bits, int parityBits)
    {
        int n = HammingBlock(bits, parityBits, false);
        int k = n - parityBits;
        var output = new byte[bits.Length / k * n];
        for (int block = 0, i = 0; block < bits.Length / k; block++)
        {
            int o = block * n, syndrome = 0;
            for (int p = 1; p <= n; p++)
            {
                if ((p & (p - 1)) == 0)
                    continue;
                output[o + p - 1] = bits[i++];
                if (output[o + p - 1] != 0)
                    syndrome ^= p;
            }
            for (int j = 0; j < parityBits; j++)
                output[o + (1 << j) - 1] = (byte)((syndrome >> j) & 1);
        }
        return output;
    }

    /// <summary>The data bits of <see cref="HammingEncode"/>'s blocks (conventions: Hamming codes;
    /// ADR 0914), after correcting one error per block: the syndrome, the XOR of the positions holding
    /// a 1, is the position in error, 0 for none. Two or more errors in a block decode to a wrong
    /// codeword.</summary>
    /// <param name="bits">The code bits, 0 or 1, a whole number of blocks of n.</param>
    /// <param name="parityBits">r, in 2 … 16.</param>
    /// <returns>The data bits, n − r per block.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] HammingDecode(ReadOnlySpan<byte> bits, int parityBits)
    {
        int n = HammingBlock(bits, parityBits, true);
        int k = n - parityBits;
        var output = new byte[bits.Length / n * k];
        for (int block = 0, i = 0; block < bits.Length / n; block++)
        {
            int o = block * n, syndrome = 0;
            for (int p = 1; p <= n; p++)
            {
                if (bits[o + p - 1] != 0)
                    syndrome ^= p;
            }
            for (int p = 1; p <= n; p++)
            {
                if ((p & (p - 1)) != 0)
                    output[i++] = (byte)(bits[o + p - 1] ^ (p == syndrome ? 1 : 0));
            }
        }
        return output;
    }

    /// <summary>The (2ʳ, 2ʳ − 1 − r) extended Hamming code (conventions: Extended Hamming codes;
    /// ADR 0917): each block is <see cref="HammingEncode"/>'s block followed by one bit that makes
    /// the XOR of all 2ʳ bits zero.</summary>
    /// <param name="bits">The data bits, 0 or 1, a whole number of blocks of 2ʳ − 1 − r.</param>
    /// <param name="parityBits">r, in 2 … 16.</param>
    /// <returns>The code bits, 2ʳ per block.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] ExtendedHammingEncode(ReadOnlySpan<byte> bits, int parityBits)
    {
        int n = HammingBlock(bits, parityBits, false);
        byte[] inner = HammingEncode(bits, parityBits);
        var output = new byte[inner.Length / n * (n + 1)];
        for (int block = 0; block < inner.Length / n; block++)
        {
            int parity = 0;
            for (int p = 0; p < n; p++)
            {
                output[(block * (n + 1)) + p] = inner[(block * n) + p];
                parity ^= inner[(block * n) + p];
            }
            output[(block * (n + 1)) + n] = (byte)parity;
        }
        return output;
    }

    /// <summary>Single-error correction, double-error detection on
    /// <see cref="ExtendedHammingEncode"/>'s blocks (conventions: Extended Hamming codes; ADR 0917).
    /// With s the syndrome of the first 2ʳ − 1 bits and p the XOR of all 2ʳ: p = 1 flips position s
    /// (the overall bit when s = 0), status 1; p = 0, s ≠ 0 changes nothing, status 2; otherwise
    /// status 0.</summary>
    /// <param name="bits">The code bits, 0 or 1, a whole number of blocks of 2ʳ.</param>
    /// <param name="parityBits">r, in 2 … 16.</param>
    /// <returns>The data bits, 2ʳ − 1 − r per block, and each block's status.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static ExtendedHammingDecoding ExtendedHammingDecode(ReadOnlySpan<byte> bits, int parityBits)
    {
        int n = HammingBlock(bits, parityBits, true, true);
        int k = n - parityBits, blocks = bits.Length / (n + 1);
        var output = new byte[blocks * k];
        var status = new byte[blocks];
        for (int block = 0, i = 0; block < blocks; block++)
        {
            int o = block * (n + 1), syndrome = 0, parity = bits[o + n];
            for (int p = 1; p <= n; p++)
            {
                if (bits[o + p - 1] != 0)
                {
                    syndrome ^= p;
                    parity ^= 1;
                }
            }
            byte found = 0;
            if (parity != 0)
                found = 1;
            else if (syndrome != 0)
                found = 2;
            status[block] = found;
            int flip = parity != 0 ? syndrome : 0;
            for (int p = 1; p <= n; p++)
            {
                if ((p & (p - 1)) != 0)
                    output[i++] = (byte)(bits[o + p - 1] ^ (p == flip ? 1 : 0));
            }
        }
        return new ExtendedHammingDecoding(output, status);
    }

    private static T[] Commutate<T>(ReadOnlySpan<T> values, int branches, int delay, bool forward)
    {
        if (branches < 1)
            throw new ArgumentOutOfRangeException(nameof(branches), branches, "must be at least 1");
        if (delay < 0)
            throw new ArgumentOutOfRangeException(nameof(delay), delay, "must be at least 0");
        var output = new T[values.Length];
        for (int t = 0; t < values.Length; t++)
        {
            int branch = t % branches;
            // branch i holds i·M cells going in and (B − 1 − i)·M coming out; each cell is B values long;
            // i·M·B can pass 64 bits, so test M ≤ t / (i·B) first (ADR 0972)
            long cells = (long)(forward ? branch : branches - 1 - branch) * branches;
            if (cells == 0)
                output[t] = values[t];
            else if (delay <= t / cells)
                output[t] = values[(int)(t - (delay * cells))];
        }
        return output;
    }

    /// <summary>The Forney convolutional interleaver (conventions: Convolutional interleaving;
    /// ADR 0915): value t goes to branch i = t mod B, a FIFO of i·M cells starting at default(T), so
    /// out[t] = in[t − i·M·B], default(T) before the start.</summary>
    /// <typeparam name="T">The element type.</typeparam>
    /// <param name="values">The values.</param>
    /// <param name="branches">B, at least 1.</param>
    /// <param name="delay">M, at least 0.</param>
    /// <returns>A new array of the same length.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static T[] ConvolutionalInterleave<T>(ReadOnlySpan<T> values, int branches, int delay) =>
        Commutate(values, branches, delay, true);

    /// <summary>The inverse of <see cref="ConvolutionalInterleave"/> with the same B and M
    /// (conventions: Convolutional interleaving; ADR 0915): branch i holds (B − 1 − i)·M cells. The
    /// pair delays every value by (B − 1)·M·B; append that many fill values to flush the tail.</summary>
    /// <typeparam name="T">The element type.</typeparam>
    /// <param name="values">The values.</param>
    /// <param name="branches">B, at least 1.</param>
    /// <param name="delay">M, at least 0.</param>
    /// <returns>A new array of the same length.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static T[] ConvolutionalDeinterleave<T>(ReadOnlySpan<T> values, int branches, int delay) =>
        Commutate(values, branches, delay, false);
}
