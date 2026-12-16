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
        if (bits.Length % n != 0)
            throw new ArgumentException("bits must be a whole number of groups of generators.Length", nameof(bits));
        int steps = bits.Length / n;
        if (terminate && steps < k - 1)
            throw new ArgumentException("bits must hold at least the K - 1 tail groups when terminated", nameof(bits));
        int ns = 1 << (k - 1);
        byte[,] table = Outputs(k, generators);
        const long Inf = 1L << 40;
        var metric = new long[ns];
        var next = new long[ns];
        Array.Fill(metric, Inf);
        metric[0] = 0;
        var dist = new long[1 << k];
        var choice = new bool[steps, ns];
        for (int t = 0; t < steps; t++)
        {
            for (int r = 0; r < 1 << k; r++)
            {
                long d = 0;
                for (int j = 0; j < n; j++)
                    d += table[r, j] ^ bits[(t * n) + j];
                dist[r] = d;
            }
            for (int s = 0; s < ns; s++)
            {
                // predecessors s0 (low bit 0) and s0 | 1, through registers r0 and r0 | 1
                int s0 = (s << 1) & (ns - 1);
                int r0 = ((s >> (k - 2)) << (k - 1)) | s0;
                long m0 = metric[s0] + dist[r0], m1 = metric[s0 | 1] + dist[r0 | 1];
                choice[t, s] = m1 < m0;
                next[s] = Math.Min(Math.Min(m0, m1), Inf);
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
}
