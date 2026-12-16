namespace SignalForge;

/// <summary>Channel coding: error-detecting codes. Definitions in docs/conventions.md.</summary>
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
}
