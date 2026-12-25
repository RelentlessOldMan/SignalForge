using System.Numerics;

namespace SignalForge;

/// <summary>Which sideband <see cref="Modulation.SsbModulate"/> keeps (conventions: Analog modulation;
/// ADR 0765).</summary>
public enum Sideband
{
    /// <summary>The message's positive frequencies: the analytic signal.</summary>
    Upper,

    /// <summary>The message's negative frequencies: the analytic signal's conjugate.</summary>
    Lower,
}

/// <summary>Symbol mapping, FSK, OFDM and analog modulation. Definitions in docs/conventions.md.</summary>
public static class Modulation
{
    private static readonly double InvSqrt2 = 1.0 / Math.Sqrt(2.0);

    /// <summary>BPSK: bit b to 1 − 2·b, imaginary part +0 (conventions: Bits and symbols; ADR 0769).</summary>
    /// <param name="bits">The bits, each 0 or 1.</param>
    /// <returns>One symbol per bit.</returns>
    /// <exception cref="ArgumentException">A bit is not 0 or 1.</exception>
    public static Complex[] BpskMap(ReadOnlySpan<byte> bits)
    {
        var symbols = new Complex[bits.Length];
        for (int s = 0; s < symbols.Length; s++)
        {
            if (bits[s] > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
            symbols[s] = new Complex(1.0 - 2.0 * bits[s], 0.0);
        }
        return symbols;
    }

    /// <summary>Hard-decision BPSK: bit 1 where I is negative; 0 of either sign gives bit 0, Q is ignored
    /// and a NaN refused (conventions: Bits and symbols; ADR 0769).</summary>
    /// <param name="symbols">Received symbols, not NaN.</param>
    /// <returns>One bit per symbol.</returns>
    /// <exception cref="ArgumentException">A symbol has a NaN part.</exception>
    public static byte[] BpskDemapHard(ReadOnlySpan<Complex> symbols)
    {
        var bits = new byte[symbols.Length];
        for (int s = 0; s < symbols.Length; s++)
        {
            if (double.IsNaN(symbols[s].Real) || double.IsNaN(symbols[s].Imaginary))
                throw new ArgumentException("symbols must not be NaN", nameof(symbols));
            bits[s] = symbols[s].Real < 0 ? (byte)1 : (byte)0;
        }
        return bits;
    }

    /// <summary>Gray-coded 4-PAM: (b0, b1) to (1 − 2·b0)·(3 − 2·b1)/√5, imaginary part +0 (conventions: Bits
    /// and symbols; ADR 0775).</summary>
    /// <param name="bits">The bits, each 0 or 1, an even number.</param>
    /// <returns>One symbol per bit pair.</returns>
    /// <exception cref="ArgumentException">A bit is not 0 or 1, or the count is odd.</exception>
    public static Complex[] Pam4Map(ReadOnlySpan<byte> bits)
    {
        if (bits.Length % 2 != 0)
            throw new ArgumentException("4-PAM needs a multiple of 2 bits", nameof(bits));
        var symbols = new Complex[bits.Length / 2];
        for (int s = 0; s < symbols.Length; s++)
        {
            byte b0 = bits[2 * s], b1 = bits[2 * s + 1];
            if (b0 > 1 || b1 > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
            double level = (1 - 2 * b0) * (3 - 2 * b1);
            symbols[s] = new Complex(level * InvSqrt5, 0.0);
        }
        return symbols;
    }

    /// <summary>Hard-decision 4-PAM on v = Re y: first bit v &lt; 0, second |v| &lt; 2/√5; Q is ignored and a
    /// NaN refused (conventions: Bits and symbols; ADR 0775).</summary>
    /// <param name="symbols">Received symbols, not NaN.</param>
    /// <returns>Two bits per symbol.</returns>
    /// <exception cref="ArgumentException">A symbol has a NaN part.</exception>
    public static byte[] Pam4DemapHard(ReadOnlySpan<Complex> symbols)
    {
        var bits = new byte[2 * symbols.Length];
        for (int s = 0; s < symbols.Length; s++)
        {
            double v = symbols[s].Real;
            if (double.IsNaN(v) || double.IsNaN(symbols[s].Imaginary))
                throw new ArgumentException("symbols must not be NaN", nameof(symbols));
            bits[2 * s] = v < 0 ? (byte)1 : (byte)0;
            bits[2 * s + 1] = Math.Abs(v) < Pam4Threshold ? (byte)1 : (byte)0;
        }
        return bits;
    }

    /// <summary>Gray-coded 8-PAM: (a, b, c) to (1 − 2·a)·(4 + (1 − 2·b)·(3 − 2·c))/√21, imaginary part +0
    /// (conventions: Bits and symbols; ADR 0779).</summary>
    /// <param name="bits">The bits, each 0 or 1, a multiple of 3.</param>
    /// <returns>One symbol per three bits.</returns>
    /// <exception cref="ArgumentException">A bit is not 0 or 1, or the count is not a multiple of 3.</exception>
    public static Complex[] Pam8Map(ReadOnlySpan<byte> bits)
    {
        CheckLength(bits, 3, "8-PAM");
        var symbols = new Complex[bits.Length / 3];
        for (int s = 0; s < symbols.Length; s++)
            symbols[s] = new Complex(Pam8(Label(bits, 3 * s, 3)) * InvSqrt21, 0.0);
        return symbols;
    }

    /// <summary>Hard-decision 8-PAM on v = Re y with a = |v|: bits v &lt; 0, a &lt; 4/√21 and
    /// 2/√21 &lt; a &lt; 6/√21; Q is ignored and a NaN refused (conventions: Bits and symbols; ADR 0779).</summary>
    /// <param name="symbols">Received symbols, not NaN.</param>
    /// <returns>Three bits per symbol.</returns>
    /// <exception cref="ArgumentException">A symbol has a NaN part.</exception>
    public static byte[] Pam8DemapHard(ReadOnlySpan<Complex> symbols)
    {
        NotNaN(symbols);
        var bits = new byte[3 * symbols.Length];
        for (int s = 0; s < symbols.Length; s++)
        {
            double v = symbols[s].Real, a = Math.Abs(v);
            bits[3 * s] = v < 0 ? (byte)1 : (byte)0;
            bits[3 * s + 1] = a < Pam8T4 ? (byte)1 : (byte)0;
            bits[3 * s + 2] = a > Pam8T2 && a < Pam8T6 ? (byte)1 : (byte)0;
        }
        return bits;
    }

    /// <summary>Gray-coded QPSK: bit pair (b0, b1) to ((1−2·b0) + j·(1−2·b1)) / √2.</summary>
    public static Complex[] QpskMap(ReadOnlySpan<byte> bits)
    {
        if (bits.Length % 2 != 0)
            throw new ArgumentException("QPSK needs an even number of bits", nameof(bits));
        var symbols = new Complex[bits.Length / 2];
        for (int s = 0; s < symbols.Length; s++)
        {
            byte b0 = bits[2 * s], b1 = bits[2 * s + 1];
            if (b0 > 1 || b1 > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
            symbols[s] = new Complex((1.0 - 2.0 * b0) * InvSqrt2, (1.0 - 2.0 * b1) * InvSqrt2);
        }
        return symbols;
    }

    /// <summary>Hard-decision QPSK demapping: bit is 1 where I (or Q) is negative; exactly 0 gives 0.</summary>
    public static byte[] QpskDemapHard(ReadOnlySpan<Complex> symbols)
    {
        NotNaN(symbols);
        var bits = new byte[2 * symbols.Length];
        for (int s = 0; s < symbols.Length; s++)
        {
            bits[2 * s] = symbols[s].Real < 0 ? (byte)1 : (byte)0;
            bits[2 * s + 1] = symbols[s].Imaginary < 0 ? (byte)1 : (byte)0;
        }
        return bits;
    }

    private static readonly double InvSqrt10 = 1.0 / Math.Sqrt(10.0);
    private static readonly double Qam16Threshold = 2.0 / Math.Sqrt(10.0);
    private static readonly double InvSqrt5 = 1.0 / Math.Sqrt(5.0);
    private static readonly double Pam4Threshold = 2.0 / Math.Sqrt(5.0);
    private static readonly double InvSqrt21 = 1.0 / Math.Sqrt(21.0);
    private static readonly double Pam8T2 = 2.0 / Math.Sqrt(21.0);
    private static readonly double Pam8T4 = 4.0 / Math.Sqrt(21.0);
    private static readonly double Pam8T6 = 6.0 / Math.Sqrt(21.0);
    private static readonly double InvSqrt42 = 1.0 / Math.Sqrt(42.0);
    private static readonly double InvSqrt170 = 1.0 / Math.Sqrt(170.0);
    private static readonly double[] Qam256T = Qam256Thresholds();

    // index k holds k/√170
    private static double[] Qam256Thresholds()
    {
        var t = new double[15];
        for (int k = 0; k < t.Length; k++)
            t[k] = k / Math.Sqrt(170.0);
        return t;
    }
    private static readonly double Qam64T2 = 2.0 / Math.Sqrt(42.0);
    private static readonly double Qam64T4 = 4.0 / Math.Sqrt(42.0);
    private static readonly double Qam64T6 = 6.0 / Math.Sqrt(42.0);

    private static int Label(ReadOnlySpan<byte> bits, int start, int k)
    {
        int m = 0;
        for (int i = 0; i < k; i++)
        {
            byte b = bits[start + i];
            if (b > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
            m = 2 * m + b;
        }
        return m;
    }

    private static void NotNaN(ReadOnlySpan<Complex> symbols)
    {
        foreach (Complex s in symbols)
            if (double.IsNaN(s.Real) || double.IsNaN(s.Imaginary))
                throw new ArgumentException("symbols must not be NaN", nameof(symbols));
    }

    private static void CheckLength(ReadOnlySpan<byte> bits, int k, string name)
    {
        // the values before the count, as in Python (ADR 0985)
        foreach (byte b in bits)
        {
            if (b > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
        }

        if (bits.Length % k != 0)
            throw new ArgumentException($"{name} needs a multiple of {k} bits", nameof(bits));
    }

    /// <summary>Gray-coded 8-PSK: label m (3 bits, MSB first) to e^{jπp/4} where p ⊕ (p &gt;&gt; 1) = m
    /// (conventions: Bits and symbols).</summary>
    /// <param name="bits">Bits, 0 or 1, a multiple of 3.</param>
    public static Complex[] Psk8Map(ReadOnlySpan<byte> bits)
    {
        CheckLength(bits, 3, "8-PSK");
        var symbols = new Complex[bits.Length / 3];
        for (int s = 0; s < symbols.Length; s++)
        {
            int m = Label(bits, 3 * s, 3);
            int p = m ^ (m >> 1) ^ (m >> 2);
            symbols[s] = Complex.FromPolarCoordinates(1, Math.PI / 4 * p);
        }
        return symbols;
    }

    /// <summary>Hard-decision 8-PSK: the nearest point's label; 0 decides 000.</summary>
    /// <param name="symbols">Received symbols, not NaN.</param>
    public static byte[] Psk8DemapHard(ReadOnlySpan<Complex> symbols)
    {
        NotNaN(symbols);
        var bits = new byte[3 * symbols.Length];
        for (int s = 0; s < symbols.Length; s++)
        {
            double sector = Math.Floor(Math.Atan2(symbols[s].Imaginary, symbols[s].Real) / (Math.PI / 4) + 0.5);
            int p = (((int)sector % 8) + 8) % 8;
            int m = p ^ (p >> 1);
            for (int i = 0; i < 3; i++)
                bits[3 * s + i] = (byte)((m >> (2 - i)) & 1);
        }
        return bits;
    }

    /// <summary>Gray-coded 16-PSK: label m (4 bits, MSB first) to exp(jπp/8) where p ⊕ (p &gt;&gt; 1) = m
    /// (conventions: Bits and symbols, 16-PSK; ADR 0782).</summary>
    /// <param name="bits">Bits, 0 or 1, a multiple of 4.</param>
    public static Complex[] Psk16Map(ReadOnlySpan<byte> bits)
    {
        CheckLength(bits, 4, "16-PSK");
        var symbols = new Complex[bits.Length / 4];
        for (int s = 0; s < symbols.Length; s++)
        {
            int m = Label(bits, 4 * s, 4);
            int p = m ^ (m >> 1) ^ (m >> 2) ^ (m >> 3);
            symbols[s] = Complex.FromPolarCoordinates(1, Math.PI / 8 * p);
        }
        return symbols;
    }

    /// <summary>Hard-decision 16-PSK: the nearest point's label; 0 decides 0000 (ADR 0782).</summary>
    /// <param name="symbols">Received symbols, not NaN.</param>
    public static byte[] Psk16DemapHard(ReadOnlySpan<Complex> symbols)
    {
        NotNaN(symbols);
        var bits = new byte[4 * symbols.Length];
        for (int s = 0; s < symbols.Length; s++)
        {
            double sector = Math.Floor(Math.Atan2(symbols[s].Imaginary, symbols[s].Real) / (Math.PI / 8) + 0.5);
            int p = (((int)sector % 16) + 16) % 16;
            int m = p ^ (p >> 1);
            for (int i = 0; i < 4; i++)
                bits[4 * s + i] = (byte)((m >> (3 - i)) & 1);
        }
        return bits;
    }

    /// <summary>Gray-coded 16-QAM: I from (b0, b1), Q from (b2, b3), each (1 − 2·first)·(3 − 2·second),
    /// over √10 (conventions: Bits and symbols).</summary>
    /// <param name="bits">Bits, 0 or 1, a multiple of 4.</param>
    public static Complex[] Qam16Map(ReadOnlySpan<byte> bits)
    {
        CheckLength(bits, 4, "16-QAM");
        var symbols = new Complex[bits.Length / 4];
        for (int s = 0; s < symbols.Length; s++)
        {
            int m = Label(bits, 4 * s, 4);
            double i = (1 - 2 * ((m >> 3) & 1)) * (3 - 2 * ((m >> 2) & 1));
            double q = (1 - 2 * ((m >> 1) & 1)) * (3 - 2 * (m & 1));
            symbols[s] = new Complex(i * InvSqrt10, q * InvSqrt10);
        }
        return symbols;
    }

    /// <summary>Hard-decision 16-QAM: per component v, first bit v &lt; 0, second |v| &lt; 2/√10.</summary>
    /// <param name="symbols">Received symbols, not NaN.</param>
    public static byte[] Qam16DemapHard(ReadOnlySpan<Complex> symbols)
    {
        NotNaN(symbols);
        var bits = new byte[4 * symbols.Length];
        for (int s = 0; s < symbols.Length; s++)
        {
            double i = symbols[s].Real, q = symbols[s].Imaginary;
            bits[4 * s] = i < 0 ? (byte)1 : (byte)0;
            bits[4 * s + 1] = Math.Abs(i) < Qam16Threshold ? (byte)1 : (byte)0;
            bits[4 * s + 2] = q < 0 ? (byte)1 : (byte)0;
            bits[4 * s + 3] = Math.Abs(q) < Qam16Threshold ? (byte)1 : (byte)0;
        }
        return bits;
    }

    /// <summary>Gray-coded 64-QAM: I from (b0, b1, b2), Q from (b3, b4, b5), each
    /// (1 − 2·a)·(4 + (1 − 2·b)·(3 − 2·c)), over √42 (conventions: Bits and symbols; ADR 0052).</summary>
    /// <param name="bits">Bits, 0 or 1, a multiple of 6.</param>
    public static Complex[] Qam64Map(ReadOnlySpan<byte> bits)
    {
        CheckLength(bits, 6, "64-QAM");
        var symbols = new Complex[bits.Length / 6];
        for (int s = 0; s < symbols.Length; s++)
        {
            int m = Label(bits, 6 * s, 6);
            symbols[s] = new Complex(Pam8(m >> 3) * InvSqrt42, Pam8(m & 7) * InvSqrt42);
        }
        return symbols;
    }

    private static double Pam8(int g) =>
        (1 - 2 * ((g >> 2) & 1)) * (4 + (1 - 2 * ((g >> 1) & 1)) * (3 - 2 * (g & 1)));

    /// <summary>Hard-decision 64-QAM: per component v with a = |v|, bits v &lt; 0, a &lt; 4/√42 and
    /// 2/√42 &lt; a &lt; 6/√42.</summary>
    /// <param name="symbols">Received symbols, not NaN.</param>
    public static byte[] Qam64DemapHard(ReadOnlySpan<Complex> symbols)
    {
        NotNaN(symbols);
        var bits = new byte[6 * symbols.Length];
        for (int s = 0; s < symbols.Length; s++)
        {
            for (int j = 0; j < 2; j++)
            {
                double v = j == 0 ? symbols[s].Real : symbols[s].Imaginary, a = Math.Abs(v);
                bits[6 * s + 3 * j] = v < 0 ? (byte)1 : (byte)0;
                bits[6 * s + 3 * j + 1] = a < Qam64T4 ? (byte)1 : (byte)0;
                bits[6 * s + 3 * j + 2] = a > Qam64T2 && a < Qam64T6 ? (byte)1 : (byte)0;
            }
        }
        return bits;
    }

    /// <summary>Gray-coded 256-QAM: I from (b0, b1, b2, b3), Q from (b4, b5, b6, b7), each
    /// (1 − 2·a)·(8 + (1 − 2·b)·(4 + (1 − 2·c)·(3 − 2·d))), over √170 (conventions: Bits and symbols;
    /// ADR 0776).</summary>
    /// <param name="bits">Bits, 0 or 1, a multiple of 8.</param>
    /// <returns>One symbol per eight bits.</returns>
    /// <exception cref="ArgumentException">A bit is not 0 or 1, or the count is not a multiple of 8.</exception>
    public static Complex[] Qam256Map(ReadOnlySpan<byte> bits)
    {
        CheckLength(bits, 8, "256-QAM");
        var symbols = new Complex[bits.Length / 8];
        for (int s = 0; s < symbols.Length; s++)
        {
            int m = Label(bits, 8 * s, 8);
            symbols[s] = new Complex(Pam16(m >> 4) * InvSqrt170, Pam16(m & 15) * InvSqrt170);
        }
        return symbols;
    }

    private static double Pam16(int g) =>
        (1 - 2 * ((g >> 3) & 1)) * (8 + (1 - 2 * ((g >> 2) & 1)) * (4 + (1 - 2 * ((g >> 1) & 1)) * (3 - 2 * (g & 1))));

    /// <summary>Hard-decision 256-QAM: per component v with a = |v| and Tk = k/√170, bits v &lt; 0, a &lt; T8,
    /// T4 &lt; a &lt; T12 and T2 &lt; a &lt; T6 or T10 &lt; a &lt; T14 (conventions: Bits and symbols; ADR 0776).</summary>
    /// <param name="symbols">Received symbols, not NaN.</param>
    /// <returns>Eight bits per symbol.</returns>
    /// <exception cref="ArgumentException">A symbol has a NaN part.</exception>
    public static byte[] Qam256DemapHard(ReadOnlySpan<Complex> symbols)
    {
        NotNaN(symbols);
        double[] t = Qam256T;
        var bits = new byte[8 * symbols.Length];
        for (int s = 0; s < symbols.Length; s++)
        {
            for (int j = 0; j < 2; j++)
            {
                double v = j == 0 ? symbols[s].Real : symbols[s].Imaginary, a = Math.Abs(v);
                bits[8 * s + 4 * j] = v < 0 ? (byte)1 : (byte)0;
                bits[8 * s + 4 * j + 1] = a < t[8] ? (byte)1 : (byte)0;
                bits[8 * s + 4 * j + 2] = a > t[4] && a < t[12] ? (byte)1 : (byte)0;
                bits[8 * s + 4 * j + 3] = (a > t[2] && a < t[6]) || (a > t[10] && a < t[14]) ? (byte)1 : (byte)0;
            }
        }
        return bits;
    }

    private static byte[] LabelBits(int k)
    {
        var bits = new byte[k << k];
        for (int m = 0; m < 1 << k; m++)
            for (int i = 0; i < k; i++)
                bits[m * k + i] = (byte)((m >> (k - 1 - i)) & 1);
        return bits;
    }

    private static readonly Complex[] BpskPoints = BpskMap(LabelBits(1));
    private static readonly Complex[] Pam4Points = Pam4Map(LabelBits(2));
    private static readonly Complex[] Pam8Points = Pam8Map(LabelBits(3));
    private static readonly Complex[] QpskPoints = QpskMap(LabelBits(2));
    private static readonly Complex[] Psk8Points = Psk8Map(LabelBits(3));
    private static readonly Complex[] Psk16Points = Psk16Map(LabelBits(4));
    private static readonly Complex[] Qam16Points = Qam16Map(LabelBits(4));
    private static readonly Complex[] Qam64Points = Qam64Map(LabelBits(6));
    private static readonly Complex[] Qam256Points = Qam256Map(LabelBits(8));

    /// <summary>Max-log LLRs of BPSK, exact and equal to 4·Re(y)/N0, positive for bit 0 (conventions: Bits
    /// and symbols, Soft demapping; ADR 0769).</summary>
    /// <param name="symbols">Received symbols, finite.</param>
    /// <param name="noiseVariance">N0 = E|n|² of the complex noise, positive and finite.</param>
    /// <returns>One LLR per symbol.</returns>
    public static double[] BpskDemapLlr(ReadOnlySpan<Complex> symbols, double noiseVariance) =>
        DemapLlr(symbols, noiseVariance, BpskPoints, 1);

    /// <summary>Max-log LLRs of 4-PAM, positive for bit 0 (conventions: Bits and symbols, Soft demapping;
    /// ADR 0775).</summary>
    /// <param name="symbols">Received symbols, finite.</param>
    /// <param name="noiseVariance">N0 = E|n|² of the complex noise, positive and finite.</param>
    /// <returns>Two LLRs per symbol.</returns>
    public static double[] Pam4DemapLlr(ReadOnlySpan<Complex> symbols, double noiseVariance) =>
        DemapLlr(symbols, noiseVariance, Pam4Points, 2);

    /// <summary>Max-log LLRs of 8-PAM, positive for bit 0 (conventions: Bits and symbols, Soft demapping;
    /// ADR 0779).</summary>
    /// <param name="symbols">Received symbols, finite.</param>
    /// <param name="noiseVariance">N0 = E|n|² of the complex noise, positive and finite.</param>
    /// <returns>Three LLRs per symbol.</returns>
    public static double[] Pam8DemapLlr(ReadOnlySpan<Complex> symbols, double noiseVariance) =>
        DemapLlr(symbols, noiseVariance, Pam8Points, 3);

    /// <summary>Max-log LLRs of QPSK, positive for bit 0 (conventions: Bits and symbols, Soft
    /// demapping).</summary>
    /// <param name="symbols">Received symbols, finite.</param>
    /// <param name="noiseVariance">N0 = E|n|² of the complex noise, positive and finite.</param>
    public static double[] QpskDemapLlr(ReadOnlySpan<Complex> symbols, double noiseVariance) =>
        DemapLlr(symbols, noiseVariance, QpskPoints, 2);

    /// <summary>Max-log LLRs of 8-PSK, positive for bit 0 (conventions: Bits and symbols, Soft
    /// demapping).</summary>
    /// <param name="symbols">Received symbols, finite.</param>
    /// <param name="noiseVariance">N0 = E|n|² of the complex noise, positive and finite.</param>
    public static double[] Psk8DemapLlr(ReadOnlySpan<Complex> symbols, double noiseVariance) =>
        DemapLlr(symbols, noiseVariance, Psk8Points, 3);

    /// <summary>Max-log LLRs of 16-PSK, positive for bit 0 (conventions: Bits and symbols, Soft
    /// demapping; ADR 0782).</summary>
    /// <param name="symbols">Received symbols, finite.</param>
    /// <param name="noiseVariance">N0 = E|n|² of the complex noise, positive and finite.</param>
    public static double[] Psk16DemapLlr(ReadOnlySpan<Complex> symbols, double noiseVariance) =>
        DemapLlr(symbols, noiseVariance, Psk16Points, 4);

    /// <summary>Max-log LLRs of 16-QAM, positive for bit 0 (conventions: Bits and symbols, Soft
    /// demapping).</summary>
    /// <param name="symbols">Received symbols, finite.</param>
    /// <param name="noiseVariance">N0 = E|n|² of the complex noise, positive and finite.</param>
    public static double[] Qam16DemapLlr(ReadOnlySpan<Complex> symbols, double noiseVariance) =>
        DemapLlr(symbols, noiseVariance, Qam16Points, 4);

    /// <summary>Max-log LLRs of 64-QAM, six per symbol, positive for bit 0 (conventions: Soft
    /// demapping).</summary>
    /// <param name="symbols">Received symbols, all finite.</param>
    /// <param name="noiseVariance">N0 = E|n|², positive and finite.</param>
    public static double[] Qam64DemapLlr(ReadOnlySpan<Complex> symbols, double noiseVariance) =>
        DemapLlr(symbols, noiseVariance, Qam64Points, 6);

    /// <summary>Max-log LLRs of 256-QAM, eight per symbol, positive for bit 0 (conventions: Soft
    /// demapping; ADR 0776).</summary>
    /// <param name="symbols">Received symbols, all finite.</param>
    /// <param name="noiseVariance">N0 = E|n|², positive and finite.</param>
    /// <returns>Eight LLRs per symbol.</returns>
    public static double[] Qam256DemapLlr(ReadOnlySpan<Complex> symbols, double noiseVariance) =>
        DemapLlr(symbols, noiseVariance, Qam256Points, 8);

    private static double[] DemapLlr(ReadOnlySpan<Complex> symbols, double noiseVariance, Complex[] points, int k)
    {
        if (!(noiseVariance > 0 && double.IsFinite(noiseVariance)))
            throw new ArgumentOutOfRangeException(nameof(noiseVariance), noiseVariance, "must be positive and finite");
        foreach (Complex s in symbols)
            if (!double.IsFinite(s.Real) || !double.IsFinite(s.Imaginary))
                throw new ArgumentException("symbols must be finite", nameof(symbols));
        // |y − p|² − |y − c|² = 2^(e+1)·f_p for c the nearest point, with y = y′·2^e and
        // f_p = ((p + c)·2^(−e−1) − y′)·(p − c) by parts: no overflow, and no rounding of y
        // against the points (ADR 0636).
        int j = Math.ILogB(noiseVariance);
        double scale = Math.ScaleB(noiseVariance, -j);
        var llr = new double[k * symbols.Length];
        Span<double> min0 = stackalloc double[k], min1 = stackalloc double[k];
        for (int n = 0; n < symbols.Length; n++)
        {
            double top = Math.Max(Math.Abs(symbols[n].Real), Math.Abs(symbols[n].Imaginary));
            int e = Math.Max(top > 0 ? Math.ILogB(top) : 0, -1000);
            double yr = Math.ScaleB(symbols[n].Real, -e), yi = Math.ScaleB(symbols[n].Imaginary, -e);
            double h = Math.ScaleB(1.0, -e - 1);
            int c = 0;
            double best = double.PositiveInfinity;
            for (int m = 0; m < points.Length; m++)
            {
                double pr = points[m].Real, pi = points[m].Imaginary;
                double a = (pr * h - yr) * pr + (pi * h - yi) * pi;
                if (a < best)
                {
                    c = m;
                    best = a;
                }
            }
            double cr = points[c].Real, ci = points[c].Imaginary;
            min0.Fill(double.PositiveInfinity);
            min1.Fill(double.PositiveInfinity);
            for (int m = 0; m < points.Length; m++)
            {
                double pr = points[m].Real, pi = points[m].Imaginary;
                double f = ((pr + cr) * h - yr) * (pr - cr) + ((pi + ci) * h - yi) * (pi - ci);
                for (int i = 0; i < k; i++)
                {
                    Span<double> mins = ((m >> (k - 1 - i)) & 1) == 1 ? min1 : min0;
                    if (f < mins[i])
                        mins[i] = f;
                }
            }
            for (int i = 0; i < k; i++)
                llr[n * k + i] = Math.ScaleB((min1[i] - min0[i]) / scale, e + 1 - j);
        }
        return llr;
    }

    private static int FskBits(int order, int samplesPerSymbol, double modulationIndex)
    {
        int k = order switch
        {
            2 => 1,
            4 => 2,
            8 => 3,
            16 => 4,
            _ => throw new ArgumentException("order must be 2, 4, 8 or 16", nameof(order)),
        };
        if (samplesPerSymbol < 1)
            throw new ArgumentException("samplesPerSymbol must be at least 1", nameof(samplesPerSymbol));
        Check.PositiveFinite(modulationIndex, nameof(modulationIndex));
        return k;
    }

    // the phase stays within (π·h)·bound; where that overflows the samples would be NaN (ADR 0865)
    private static void PhaseBound(double modulationIndex, long bound)
    {
        if (double.IsInfinity(Math.PI * modulationIndex * bound))
            throw new ArgumentException("modulationIndex is too large: the phase overflows", nameof(modulationIndex));
    }

    private static readonly Complex[] QuarterTurns = [Complex.One, Complex.ImaginaryOne, new(-1, 0), new(0, -1)];

    /// <summary>Differential BPSK: a reference 1, then each symbol the last times 1 − 2·b (conventions:
    /// Differential PSK; ADR 0770).</summary>
    /// <param name="bits">The bits, each 0 or 1.</param>
    /// <returns>One symbol more than there are bits.</returns>
    /// <exception cref="ArgumentException">A bit is not 0 or 1.</exception>
    public static Complex[] DbpskModulate(ReadOnlySpan<byte> bits)
    {
        var symbols = new Complex[bits.Length + 1];
        int p = 0;
        symbols[0] = QuarterTurns[0];
        for (int n = 0; n < bits.Length; n++)
        {
            if (bits[n] > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
            p = (p + 2 * bits[n]) % 4;
            symbols[n + 1] = QuarterTurns[p];
        }
        return symbols;
    }

    /// <summary>Differential QPSK: a reference 1, then each symbol the last turned by the bit pair's Gray
    /// step of 0 to 3 quarter turns, 00 → 0, 01 → 1, 11 → 2, 10 → 3 (conventions: Differential PSK;
    /// ADR 0770).</summary>
    /// <param name="bits">The bits, each 0 or 1, an even number.</param>
    /// <returns>One symbol more than there are bit pairs.</returns>
    /// <exception cref="ArgumentException">A bit is not 0 or 1, or the count is odd.</exception>
    public static Complex[] DqpskModulate(ReadOnlySpan<byte> bits)
    {
        if (bits.Length % 2 != 0)
            throw new ArgumentException("DQPSK needs an even number of bits", nameof(bits));
        var symbols = new Complex[bits.Length / 2 + 1];
        int p = 0;
        symbols[0] = QuarterTurns[0];
        for (int n = 1; n < symbols.Length; n++)
        {
            byte b0 = bits[2 * n - 2], b1 = bits[2 * n - 1];
            if (b0 > 1 || b1 > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
            int k = b0 == 0 ? b1 : 3 - b1;
            p = (p + k) % 4;
            symbols[n] = QuarterTurns[p];
        }
        return symbols;
    }

    private static (double Re, double Im)[] Differential(ReadOnlySpan<Complex> symbols)
    {
        if (symbols.IsEmpty)
            throw new ArgumentException("symbols must not be empty", nameof(symbols));
        CheckFinite(symbols, nameof(symbols));
        var z = new (double Re, double Im)[symbols.Length - 1];
        (double pi, double pq) = UnitScaled(symbols[0]);
        for (int n = 1; n < symbols.Length; n++)
        {
            (double i, double q) = UnitScaled(symbols[n]);
            z[n - 1] = ((i * pi) + (q * pq), (q * pi) - (i * pq));
            (pi, pq) = (i, q);
        }
        return z;
    }

    /// <summary>Differential BPSK detection: bit 1 where Re(y[n]·conj(y[n−1])) &lt; 0 (conventions:
    /// Differential PSK; ADR 0770).</summary>
    /// <param name="symbols">The symbols, finite, at least 1.</param>
    /// <returns>One bit fewer than there are symbols.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] DbpskDemodulate(ReadOnlySpan<Complex> symbols)
    {
        (double Re, double Im)[] z = Differential(symbols);
        var bits = new byte[z.Length];
        for (int n = 0; n < z.Length; n++)
            bits[n] = z[n].Re < 0 ? (byte)1 : (byte)0;
        return bits;
    }

    /// <summary>Differential QPSK detection: y[n]·conj(y[n−1]) to the nearest quarter turn, a tie to the
    /// lower step, then to its Gray pair (conventions: Differential PSK; ADR 0770).</summary>
    /// <param name="symbols">The symbols, finite, at least 1.</param>
    /// <returns>Two bits for each symbol after the first.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] DqpskDemodulate(ReadOnlySpan<Complex> symbols)
    {
        (double Re, double Im)[] z = Differential(symbols);
        var bits = new byte[2 * z.Length];
        for (int n = 0; n < z.Length; n++)
        {
            (double re, double im) = z[n];
            int k = Math.Abs(re) >= Math.Abs(im) ? (re >= 0 ? 0 : 2) : (im > 0 ? 1 : 3);
            bits[2 * n] = k >= 2 ? (byte)1 : (byte)0;
            bits[2 * n + 1] = k is 1 or 2 ? (byte)1 : (byte)0;
        }
        return bits;
    }

    private static readonly double H = Math.Sqrt(0.5);

    // every zero part +0
    private static readonly Complex[] EighthTurns =
        [new(1, 0), new(H, H), new(0, 1), new(-H, H), new(-1, 0), new(-H, -H), new(0, -1), new(H, -H)];

    /// <summary>π/4-DQPSK: a reference 1, then each symbol the last turned by +π/4, +3π/4, −π/4 or −3π/4
    /// for the pairs 00, 01, 10, 11 (conventions: Differential PSK; ADR 0772).</summary>
    /// <param name="bits">The bits, each 0 or 1, an even number.</param>
    /// <returns>One symbol more than there are bit pairs.</returns>
    /// <exception cref="ArgumentException">A bit is not 0 or 1, or the count is odd.</exception>
    public static Complex[] Pi4DqpskModulate(ReadOnlySpan<byte> bits)
    {
        if (bits.Length % 2 != 0)
            throw new ArgumentException("pi/4-DQPSK needs an even number of bits", nameof(bits));
        var symbols = new Complex[bits.Length / 2 + 1];
        int p = 0;
        symbols[0] = EighthTurns[0];
        for (int n = 1; n < symbols.Length; n++)
        {
            byte b0 = bits[2 * n - 2], b1 = bits[2 * n - 1];
            if (b0 > 1 || b1 > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
            int k = b0 == 0 ? 1 + 2 * b1 : 7 - 2 * b1;
            p = (p + k) % 8;
            symbols[n] = EighthTurns[p];
        }
        return symbols;
    }

    /// <summary>π/4-DQPSK detection: from z = y[n]·conj(y[n−1]), the first bit 1 where Im z &lt; 0, the
    /// second where Re z &lt; 0 (conventions: Differential PSK; ADR 0772).</summary>
    /// <param name="symbols">The symbols, finite, at least 1.</param>
    /// <returns>Two bits for each symbol after the first.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] Pi4DqpskDemodulate(ReadOnlySpan<Complex> symbols)
    {
        (double Re, double Im)[] z = Differential(symbols);
        var bits = new byte[2 * z.Length];
        for (int n = 0; n < z.Length; n++)
        {
            bits[2 * n] = z[n].Im < 0 ? (byte)1 : (byte)0;
            bits[2 * n + 1] = z[n].Re < 0 ? (byte)1 : (byte)0;
        }
        return bits;
    }

    /// <summary>Differential 8-PSK: a reference 1, then each symbol the last turned by p eighth turns, where
    /// p ⊕ (p &gt;&gt; 1) is the three bits' label (conventions: Differential PSK; ADR 0774).</summary>
    /// <param name="bits">The bits, each 0 or 1, a multiple of 3.</param>
    /// <returns>One symbol more than there are bit triples.</returns>
    /// <exception cref="ArgumentException">A bit is not 0 or 1, or the count is not a multiple of 3.</exception>
    public static Complex[] D8pskModulate(ReadOnlySpan<byte> bits)
    {
        if (bits.Length % 3 != 0)
            throw new ArgumentException("D8PSK needs a multiple of 3 bits", nameof(bits));
        var symbols = new Complex[bits.Length / 3 + 1];
        int p = 0;
        symbols[0] = EighthTurns[0];
        for (int n = 1; n < symbols.Length; n++)
        {
            byte b0 = bits[3 * n - 3], b1 = bits[3 * n - 2], b2 = bits[3 * n - 1];
            if (b0 > 1 || b1 > 1 || b2 > 1)
                throw new ArgumentException("bits must be 0 or 1", nameof(bits));
            int m = 4 * b0 + 2 * b1 + b2;
            p = (p + (m ^ (m >> 1) ^ (m >> 2))) % 8;
            symbols[n] = EighthTurns[p];
        }
        return symbols;
    }

    /// <summary>Differential 8-PSK detection: the step nearest the angle of z = y[n]·conj(y[n−1]), a zero z
    /// deciding 0 (conventions: Differential PSK; ADR 0774).</summary>
    /// <param name="symbols">The symbols, finite, at least 1.</param>
    /// <returns>Three bits for each symbol after the first.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static byte[] D8pskDemodulate(ReadOnlySpan<Complex> symbols)
    {
        (double Re, double Im)[] z = Differential(symbols);
        var bits = new byte[3 * z.Length];
        for (int n = 0; n < z.Length; n++)
        {
            // + 0.0 turns -0 into +0, so atan2 of a zero product is 0 whatever its zeros' signs
            double sector = Math.Floor(Math.Atan2(z[n].Im + 0.0, z[n].Re + 0.0) / (Math.PI / 4) + 0.5);
            int p = (((int)sector % 8) + 8) % 8;
            int m = p ^ (p >> 1);
            for (int i = 0; i < 3; i++)
                bits[3 * n + i] = (byte)((m >> (2 - i)) & 1);
        }
        return bits;
    }

    /// <summary>Continuous-phase M-FSK, natural binary labels, tone levels 2m − (M − 1) at a·h/2 cycles
    /// per symbol (conventions: Bits and symbols, FSK; ADR 0054).</summary>
    /// <param name="bits">Bits, 0 or 1, a multiple of log2(order).</param>
    /// <param name="order">2, 4, 8 or 16.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 1.</param>
    /// <param name="modulationIndex">Tone spacing in symbol rates, positive and finite.</param>
    public static Complex[] FskModulate(ReadOnlySpan<byte> bits, int order, int samplesPerSymbol, double modulationIndex)
    {
        int k = FskBits(order, samplesPerSymbol, modulationIndex);
        CheckLength(bits, k, $"{order}-FSK");
        PhaseBound(modulationIndex, (long)(order - 1) * (bits.Length / k));
        int sps = samplesPerSymbol;
        var samples = new Complex[bits.Length / k * sps];
        long start = 0;
        for (int i = 0; i < bits.Length / k; i++)
        {
            long a = 2L * Label(bits, k * i, k) - (order - 1);
            for (int n = 0; n < sps; n++)
            {
                double phi = Math.PI * modulationIndex * (start + a * n / (double)sps);
                samples[i * sps + n] = new Complex(Math.Cos(phi), Math.Sin(phi));
            }
            start += a;
        }
        return samples;
    }

    /// <summary>Square-law M-FSK detection, one block of samplesPerSymbol per symbol; the label with the
    /// most energy wins, ties to the smallest (conventions: Bits and symbols, FSK; ADR 0054).</summary>
    /// <param name="samples">Samples, finite, a multiple of samplesPerSymbol.</param>
    /// <param name="order">2, 4, 8 or 16.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 1.</param>
    /// <param name="modulationIndex">Tone spacing in symbol rates, positive and finite.</param>
    public static byte[] FskDemodNoncoherent(ReadOnlySpan<Complex> samples, int order, int samplesPerSymbol, double modulationIndex)
    {
        int k = FskBits(order, samplesPerSymbol, modulationIndex);
        PhaseBound(modulationIndex, order - 1);
        int sps = samplesPerSymbol;
        if (samples.Length % sps != 0)
            throw new ArgumentException("samples must be a multiple of samplesPerSymbol", nameof(samples));
        foreach (Complex x in samples)
            if (!double.IsFinite(x.Real) || !double.IsFinite(x.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
        // no symbols: the samplesPerSymbol-long tone references are not made (ADR 0976)
        if (samples.IsEmpty)
            return [];
        var cosRef = new double[order * sps];
        var sinRef = new double[order * sps];
        for (int m = 0; m < order; m++)
        {
            long a = 2L * m - (order - 1);
            for (int n = 0; n < sps; n++)
            {
                double psi = Math.PI * modulationIndex * (a * n / (double)sps);
                cosRef[m * sps + n] = Math.Cos(psi);
                sinRef[m * sps + n] = Math.Sin(psi);
            }
        }
        int symbols = samples.Length / sps;
        var bits = new byte[symbols * k];
        var energy = new double[order];
        for (int i = 0; i < symbols; i++)
        {
            ReadOnlySpan<Complex> block = samples.Slice(i * sps, sps);
            FskEnergies(block, cosRef, sinRef, 0, energy);
            bool fine = true;
            double most = double.NegativeInfinity;
            foreach (double e in energy)
            {
                fine &= double.IsFinite(e);
                most = Math.Max(most, e);
            }
            if (!fine || !(most >= Math.ScaleB(1.0, -968)))
            {
                // the block times 2^-m, 2^m just above its largest part, exact (ADR 0884)
                double top = 0;
                foreach (Complex x in block)
                    top = Math.Max(top, Math.Max(Math.Abs(x.Real), Math.Abs(x.Imaginary)));
                if (top > 0)
                    FskEnergies(block, cosRef, sinRef, Math.ILogB(top) + 1, energy);
            }
            int best = 0;
            double bestEnergy = double.NegativeInfinity;
            for (int m = 0; m < order; m++)
            {
                if (energy[m] > bestEnergy)
                {
                    best = m;
                    bestEnergy = energy[m];
                }
            }
            for (int b = 0; b < k; b++)
                bits[i * k + b] = (byte)((best >> (k - 1 - b)) & 1);
        }
        return bits;
    }

    // |Σ_n x[n] 2^-shift e^(−jψ_m(n))|² for each label m
    private static void FskEnergies(ReadOnlySpan<Complex> block, double[] cosRef, double[] sinRef, int shift, double[] energy)
    {
        int sps = block.Length;
        for (int m = 0; m < energy.Length; m++)
        {
            double re = 0, im = 0;
            for (int n = 0; n < sps; n++)
            {
                double xr = Math.ScaleB(block[n].Real, -shift), xi = Math.ScaleB(block[n].Imaginary, -shift);
                double c = cosRef[m * sps + n], s = sinRef[m * sps + n];
                re += xr * c + xi * s;
                im += xi * c - xr * s;
            }
            energy[m] = re * re + im * im;
        }
    }

    /// <summary>MSK: continuous-phase 2-FSK with modulation index ½, bit 1 turning the phase up a quarter
    /// turn over its symbol and bit 0 down; FskModulate(bits, 2, sps, 0.5) (conventions: Bits and symbols,
    /// MSK; ADR 0780).</summary>
    /// <param name="bits">Bits, 0 or 1.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 1.</param>
    /// <returns>Unit-amplitude samples, samplesPerSymbol per bit.</returns>
    public static Complex[] MskModulate(ReadOnlySpan<byte> bits, int samplesPerSymbol) =>
        FskModulate(bits, 2, samplesPerSymbol, 0.5);

    /// <summary>GMSK: MSK whose frequency pulse is smoothed by a Gaussian filter of 3 dB bandwidth bt symbol
    /// rates, the phase π/2·Σ_k a_k·p(t − k − ½) over every bit (conventions: Bits and symbols, GMSK;
    /// ADR 0861).</summary>
    /// <param name="bits">Bits, 0 or 1.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 1.</param>
    /// <param name="bt">The filter's 3 dB bandwidth times the symbol time, positive and finite, with
    /// c = 2π·bt/√(ln 2) finite (bt below about 1.3e307).</param>
    /// <returns>Unit-amplitude samples, samplesPerSymbol per bit.</returns>
    /// <exception cref="ArgumentException">A bit is not 0 or 1, samplesPerSymbol is below 1, or bt is not
    /// positive and finite or is too large.</exception>
    public static Complex[] GmskModulate(ReadOnlySpan<byte> bits, int samplesPerSymbol, double bt) =>
        GaussianFsk(bits, samplesPerSymbol, bt, 0.5);

    /// <summary>Binary GFSK: GMSK's Gaussian-smoothed phase pulse at modulation index h, the phase
    /// π·h·Σ_k a_k·p(t − k − ½); at h = ½ it is <see cref="GmskModulate"/> (conventions: Bits and symbols,
    /// GMSK; ADR 0864).</summary>
    /// <param name="bits">Bits, 0 or 1.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 1.</param>
    /// <param name="bt">The filter's 3 dB bandwidth times the symbol time, positive and finite, with
    /// c = 2π·bt/√(ln 2) finite (bt below about 1.3e307).</param>
    /// <param name="modulationIndex">The modulation index h, positive and finite: the phase turns π·h
    /// over a whole symbol of one sign.</param>
    /// <returns>Unit-amplitude samples, samplesPerSymbol per bit.</returns>
    /// <exception cref="ArgumentException">A bit is not 0 or 1, samplesPerSymbol is below 1, or bt or
    /// modulationIndex is not positive and finite, or bt is too large.</exception>
    public static Complex[] GfskModulate(ReadOnlySpan<byte> bits, int samplesPerSymbol, double bt, double modulationIndex)
    {
        Check.PositiveFinite(modulationIndex, nameof(modulationIndex));
        return GaussianFsk(bits, samplesPerSymbol, bt, modulationIndex);
    }

    private static Complex[] GaussianFsk(ReadOnlySpan<byte> bits, int samplesPerSymbol, double bt, double h)
    {
        if (samplesPerSymbol < 1)
            throw new ArgumentException("samplesPerSymbol must be at least 1", nameof(samplesPerSymbol));
        Check.PositiveFinite(bt, nameof(bt));
        double c = 2 * Math.PI * bt / Math.Sqrt(Math.Log(2));
        if (double.IsInfinity(c))
            throw new ArgumentException("bt is too large", nameof(bt));
        int sps = samplesPerSymbol, count = bits.Length;
        var before = new long[count + 1];
        for (int k = 0; k < count; k++)
            before[k + 1] = before[k] + 2 * Label(bits, k, 1) - 1;
        PhaseBound(h, count);
        var samples = new Complex[checked(count * sps)];
        if (count == 0)
            return samples;
        // offsets d = n − k·sps below lo give p = 0 and from hi on p = 1, with a sample to spare
        long lo = (long)Math.Max(Math.Floor(-14 / c * sps) - 1, -(count - 1.0) * sps);
        long hi = (long)Math.Min(Math.Ceiling((1 + 14 / c) * sps) + 1, samples.Length);
        var table = new double[hi - lo];
        for (long d = lo; d < hi; d++)
            table[d - lo] = GmskPulse((2 * d - sps) / (2.0 * sps), c);
        for (int n = 0; n < samples.Length; n++)
        {
            // symbols before first are past the pulse (p = 1); those after last have not begun (p = 0)
            long first = (long)Math.Clamp(Math.Floor((double)(n - hi) / sps) + 1, 0, count);
            long last = Math.Min((n - lo) / sps, count - 1);
            double part = 0;
            for (long k = first; k <= last; k++)
                part += (2 * bits[(int)k] - 1) * table[n - k * sps - lo];
            double phi = Math.PI * h * (before[first] + part);
            samples[n] = new Complex(Math.Cos(phi), Math.Sin(phi));
        }
        return samples;
    }

    /// <summary>Differential GMSK detection, one symbol apart: bit 1 where the phase rises from the first
    /// sample of a symbol to its last, Im(x[(k+1)·sps − 1]·conj(x[k·sps])) &gt; 0; no phase reference needed
    /// (conventions: Bits and symbols, GMSK; ADR 0862).</summary>
    /// <param name="samples">Samples, finite, a multiple of samplesPerSymbol.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 2.</param>
    /// <returns>One bit per symbol.</returns>
    /// <exception cref="ArgumentException">samplesPerSymbol is below 2, or the samples are not finite or
    /// not a multiple of it.</exception>
    public static byte[] GmskDemodulate(ReadOnlySpan<Complex> samples, int samplesPerSymbol)
    {
        int sps = samplesPerSymbol;
        if (sps < 2)
            throw new ArgumentException("samplesPerSymbol must be at least 2", nameof(samplesPerSymbol));
        if (samples.Length % sps != 0)
            throw new ArgumentException("samples must be a multiple of samplesPerSymbol", nameof(samples));
        foreach (Complex x in samples)
            if (!double.IsFinite(x.Real) || !double.IsFinite(x.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
        var bits = new byte[samples.Length / sps];
        for (int k = 0; k < bits.Length; k++)
        {
            Complex last = samples[(k + 1) * sps - 1], first = samples[k * sps];
            // the sign of Im u Re v - Re u Im v from mantissas and exponents, so neither product
            // overflows or underflows (ADR 0880)
            (double ma, int ea) = Frexp(last.Imaginary);
            (double md, int ed) = Frexp(first.Real);
            (double mb, int eb) = Frexp(last.Real);
            (double mc, int ec) = Frexp(first.Imaginary);
            double p = ma * md, q = mb * mc;
            double im = q == 0 ? p : Math.ScaleB(p, (ea + ed) - (eb + ec)) - q;
            bits[k] = im > 0 ? (byte)1 : (byte)0;
        }
        return bits;
    }

    // v = m 2^e, 1/2 <= |m| < 1, as C's frexp; 0 gives (0, 0)
    private static (double M, int E) Frexp(double v)
    {
        if (v == 0)
            return (v, 0);
        int e = Math.ILogB(v) + 1;
        return (Math.ScaleB(v, -e), e);
    }

    private static double GmskPulse(double tau, double c)
    {
        // p(τ) = 1 − p(−τ); for τ ≤ 0 the form below has no cancellation and no overflow
        if (tau > 0)
            return 1 - GmskPulse(-tau, c);
        double y1 = c * (tau + 0.5), y2 = c * (tau - 0.5);
        if (y1 <= -14)
            return 0;
        double big1 = SpecialFunctions.Erfc(-y1 / Math.Sqrt(2)) / 2, big2 = SpecialFunctions.Erfc(-y2 / Math.Sqrt(2)) / 2;
        double small1 = Math.Exp(-y1 * y1 / 2) / Math.Sqrt(2 * Math.PI);
        return tau * (big1 - big2) + (big1 + big2) / 2 - small1 * Spectral.ExpM1(c * (c * tau)) / c;
    }

    /// <summary>Coherent MSK detection, the phase starting at 0 and the symbols aligned: the half-sine
    /// matched filter decides the phase at each symbol boundary, I at even boundaries and Q at odd, and the
    /// bits come from neighbouring decisions (conventions: Bits and symbols, MSK; ADR 0780).</summary>
    /// <param name="samples">Samples, finite, a multiple of samplesPerSymbol.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, at least 2.</param>
    /// <returns>One bit per symbol.</returns>
    /// <exception cref="ArgumentException">samplesPerSymbol is below 2, or the samples are not finite or
    /// not a multiple of it.</exception>
    public static byte[] MskDemodulate(ReadOnlySpan<Complex> samples, int samplesPerSymbol)
    {
        int sps = samplesPerSymbol;
        if (sps < 2)
            throw new ArgumentOutOfRangeException(nameof(samplesPerSymbol), "samplesPerSymbol must be at least 2");
        if (samples.Length % sps != 0)
            throw new ArgumentException("samples must be a multiple of samplesPerSymbol", nameof(samples));
        foreach (Complex x in samples)
            if (!double.IsFinite(x.Real) || !double.IsFinite(x.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
        int n = samples.Length / sps;
        var d = new double[n + 1];
        d[0] = 1;
        int scale = -BitLength(2 * sps - 1);
        for (int k = 1; k <= n; k++)
        {
            double z = 0;
            for (int j = -(sps - 1); j < sps && k * sps + j < samples.Length; j++)
            {
                Complex x = samples[k * sps + j];
                z += Math.Cos(Math.PI * j / (2 * sps)) * (k % 2 == 0 ? x.Real : x.Imaginary);
            }
            if (!double.IsFinite(z))
            {
                // past the doubles: the window times 2^-k, 2^k above 2·sps − 1, so no sum can (ADR 0971)
                z = 0;
                for (int j = -(sps - 1); j < sps && k * sps + j < samples.Length; j++)
                {
                    Complex x = samples[k * sps + j];
                    z += Math.Cos(Math.PI * j / (2 * sps)) * Math.ScaleB(k % 2 == 0 ? x.Real : x.Imaginary, scale);
                }
            }
            d[k] = z < 0 ? -1 : 1;
        }
        var bits = new byte[n];
        for (int k = 0; k < n; k++)
            bits[k] = d[k + 1] * d[k] * (k % 2 == 0 ? 1 : -1) > 0 ? (byte)1 : (byte)0;
        return bits;
    }

    private static int BitLength(int value) => 32 - System.Numerics.BitOperations.LeadingZeroCount((uint)value);

    private static int OqpskSps(int samplesPerSymbol) =>
        samplesPerSymbol < 2 || samplesPerSymbol % 2 != 0
            ? throw new ArgumentOutOfRangeException(nameof(samplesPerSymbol), "samplesPerSymbol must be even and at least 2")
            : samplesPerSymbol;

    /// <summary>Offset QPSK with rectangular pulses: the QPSK symbols' I held for samplesPerSymbol samples
    /// from i·sps, Q from i·sps + sps/2 (conventions: Bits and symbols, OQPSK; ADR 0781).</summary>
    /// <param name="bits">Bits, 0 or 1, an even number.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, even and at least 2.</param>
    /// <returns>n·sps + sps/2 samples for n symbols, none for no bits.</returns>
    public static Complex[] OqpskModulate(ReadOnlySpan<byte> bits, int samplesPerSymbol)
    {
        int sps = OqpskSps(samplesPerSymbol);
        Complex[] s = QpskMap(bits);
        if (s.Length == 0)
            return [];
        int half = sps / 2;
        var re = new double[s.Length * sps + half];
        var im = new double[re.Length];
        for (int i = 0; i < s.Length; i++)
            for (int n = 0; n < sps; n++)
            {
                re[i * sps + n] = s[i].Real;
                im[half + i * sps + n] = s[i].Imaginary;
            }
        var samples = new Complex[re.Length];
        for (int n = 0; n < re.Length; n++)
            samples[n] = new Complex(re[n], im[n]);
        return samples;
    }

    /// <summary>Offset QPSK integrate-and-dump: each symbol's I summed over its samplesPerSymbol samples and
    /// Q over its offset ones, bit 1 where a sum is negative (conventions: Bits and symbols, OQPSK; ADR
    /// 0781).</summary>
    /// <param name="samples">Samples, finite, n·sps + sps/2 of them for n ≥ 1, or none.</param>
    /// <param name="samplesPerSymbol">Samples per symbol, even and at least 2.</param>
    /// <returns>Two bits per symbol.</returns>
    /// <exception cref="ArgumentException">samplesPerSymbol is odd or below 2, or the samples are not
    /// finite or not a whole number of symbols plus half a symbol.</exception>
    public static byte[] OqpskDemodulate(ReadOnlySpan<Complex> samples, int samplesPerSymbol)
    {
        int sps = OqpskSps(samplesPerSymbol), half = sps / 2;
        if (samples.Length != 0 && (samples.Length <= half || (samples.Length - half) % sps != 0))
            throw new ArgumentException("samples must be a whole number of symbols plus samplesPerSymbol/2", nameof(samples));
        foreach (Complex x in samples)
            if (!double.IsFinite(x.Real) || !double.IsFinite(x.Imaginary))
                throw new ArgumentException("samples must be finite", nameof(samples));
        int count = samples.Length == 0 ? 0 : (samples.Length - half) / sps;
        var bits = new byte[2 * count];
        for (int i = 0; i < count; i++)
        {
            double zi = 0, zq = 0;
            for (int n = 0; n < sps; n++)
            {
                zi += samples[i * sps + n].Real;
                zq += samples[half + i * sps + n].Imaginary;
            }
            // past the doubles: that rail's samples times 2^-k, 2^k above sps, so no sum can (ADR 0971)
            if (!double.IsFinite(zi))
            {
                zi = 0;
                for (int n = 0; n < sps; n++)
                    zi += Math.ScaleB(samples[i * sps + n].Real, -BitLength(sps));
            }
            if (!double.IsFinite(zq))
            {
                zq = 0;
                for (int n = 0; n < sps; n++)
                    zq += Math.ScaleB(samples[half + i * sps + n].Imaginary, -BitLength(sps));
            }
            bits[2 * i] = zi < 0 ? (byte)1 : (byte)0;
            bits[2 * i + 1] = zq < 0 ? (byte)1 : (byte)0;
        }
        return bits;
    }

    /// <summary>OFDM blocks: symbols on the listed subcarriers, unitary inverse DFT of <paramref name="nfft"/>,
    /// cyclic prefix of <paramref name="cpLen"/> (conventions: Bits and symbols, OFDM; ADR 0060).</summary>
    /// <param name="symbols">Finite symbols, a whole number of blocks of the used subcarriers.</param>
    /// <param name="nfft">DFT size, at least 1.</param>
    /// <param name="cpLen">Cyclic prefix length, 0 to <paramref name="nfft"/>.</param>
    /// <param name="subcarriers">Distinct signed subcarrier indices, −⌊N/2⌋ to N − 1 − ⌊N/2⌋, filled in this
    /// order; null for all of them, ascending.</param>
    /// <returns>The blocks in order, nfft + cpLen samples each.</returns>
    public static Complex[] OfdmModulate(ReadOnlySpan<Complex> symbols, int nfft, int cpLen, int[]? subcarriers = null)
    {
        int[] bins = OfdmBins(nfft, cpLen, subcarriers);
        int u = bins.Length, w = nfft + cpLen;
        if (symbols.Length % u != 0)
            throw new ArgumentException("symbols must fill a whole number of blocks", nameof(symbols));
        CheckFinite(symbols, nameof(symbols));
        double scale = Math.Sqrt(nfft);
        var output = new Complex[symbols.Length / u * w];
        var spectrum = new Complex[nfft];
        for (int b = 0; b < symbols.Length / u; b++)
        {
            Array.Clear(spectrum);
            for (int i = 0; i < u; i++)
                spectrum[bins[i]] = symbols[b * u + i];
            Complex[] x = UnitaryBlock(spectrum, s => Spectral.Ifft(s), scale, nameof(symbols), "symbols give a sample");
            for (int n = 0; n < w; n++)
                output[b * w + n] = x[(n + nfft - cpLen) % nfft];
        }
        return output;
    }

    /// <summary>Drop each block's cyclic prefix, take the unitary DFT of <paramref name="nfft"/>, and read the
    /// listed subcarriers in order (conventions: Bits and symbols, OFDM; ADR 0060).</summary>
    /// <param name="samples">Finite samples, a whole number of blocks of nfft + cpLen.</param>
    /// <param name="nfft">DFT size, at least 1.</param>
    /// <param name="cpLen">Cyclic prefix length, 0 to <paramref name="nfft"/>.</param>
    /// <param name="subcarriers">Distinct signed subcarrier indices, as for <see cref="OfdmModulate"/>; null for
    /// all of them, ascending.</param>
    /// <returns>The symbols on the listed subcarriers, block after block.</returns>
    public static Complex[] OfdmDemodulate(ReadOnlySpan<Complex> samples, int nfft, int cpLen, int[]? subcarriers = null)
    {
        int[] bins = OfdmBins(nfft, cpLen, subcarriers);
        int u = bins.Length, w = nfft + cpLen;
        if (samples.Length % w != 0)
            throw new ArgumentException("samples must be a whole number of blocks of nfft + cpLen", nameof(samples));
        CheckFinite(samples, nameof(samples));
        double scale = 1 / Math.Sqrt(nfft);
        var output = new Complex[samples.Length / w * u];
        for (int b = 0; b < samples.Length / w; b++)
        {
            Complex[] y = UnitaryBlock(samples.Slice(b * w + cpLen, nfft).ToArray(), s => Spectral.Fft(s), scale, nameof(samples),
                "samples give a symbol");
            for (int i = 0; i < u; i++)
                output[b * u + i] = y[bins[i]];
        }
        return output;
    }

    /// <summary>A block's transform times <paramref name="gain"/>; a block with a value past the doubles is
    /// transformed again at 2^−e, 2^e above its largest part, and scaled back (ADR 0974).</summary>
    private static Complex[] UnitaryBlock(Complex[] block, Func<Complex[], Complex[]> transform, double gain,
        string paramName, string what)
    {
        Complex[] z = transform(block);
        bool finite = true;
        for (int i = 0; i < z.Length; i++)
        {
            z[i] = new Complex(z[i].Real * gain, z[i].Imaginary * gain);
            finite &= double.IsFinite(z[i].Real) && double.IsFinite(z[i].Imaginary);
        }
        if (finite)
            return z;
        double top = 0;
        foreach (Complex v in block)
            top = Math.Max(top, Math.Max(Math.Abs(v.Real), Math.Abs(v.Imaginary)));
        int e = Math.ILogB(top) + 1;
        var scaled = new Complex[block.Length];
        for (int i = 0; i < block.Length; i++)
            scaled[i] = new Complex(Math.ScaleB(block[i].Real, -e), Math.ScaleB(block[i].Imaginary, -e));
        z = transform(scaled);
        for (int i = 0; i < z.Length; i++)
        {
            z[i] = new Complex(Math.ScaleB(z[i].Real * gain, e), Math.ScaleB(z[i].Imaginary * gain, e));
            if (!double.IsFinite(z[i].Real) || !double.IsFinite(z[i].Imaginary))
                throw new ArgumentException(what + " past the doubles", paramName);
        }
        return z;
    }

    /// <summary>The DFT bins of the subcarriers, after checking the OFDM arguments.</summary>
    private static int[] OfdmBins(int nfft, int cpLen, int[]? subcarriers)
    {
        if (nfft < 1)
            throw new ArgumentOutOfRangeException(nameof(nfft), "nfft must be at least 1");
        if (cpLen < 0 || cpLen > nfft)
            throw new ArgumentOutOfRangeException(nameof(cpLen), "cpLen must be 0 to nfft");
        int low = -(nfft / 2);
        if (subcarriers is null)
            return [.. Enumerable.Range(low, nfft).Select(k => ((k % nfft) + nfft) % nfft)];
        if (subcarriers.Length == 0)
            throw new ArgumentException("subcarriers must not be empty", nameof(subcarriers));
        if (subcarriers.Any(k => k < low || k > low + nfft - 1))
            throw new ArgumentException($"subcarriers must lie in {low} ... {low + nfft - 1}", nameof(subcarriers));
        if (subcarriers.Distinct().Count() != subcarriers.Length)
            throw new ArgumentException("subcarriers must be distinct", nameof(subcarriers));
        return [.. subcarriers.Select(k => ((k % nfft) + nfft) % nfft)];
    }

    /// <summary>Double-sideband AM with carrier at complex baseband, <c>1 + μ·x[n]</c> (conventions: Analog
    /// modulation; ADR 0764).</summary>
    /// <param name="message">The message, real and finite; may be empty.</param>
    /// <param name="modulationIndex">The modulation index μ, positive and finite.</param>
    /// <returns>The complex baseband samples, the imaginary parts 0.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a sample is past the doubles.</exception>
    public static Complex[] AmModulate(ReadOnlySpan<double> message, double modulationIndex)
    {
        double mu = PositiveScale(modulationIndex, nameof(modulationIndex));
        CheckMessage(message);
        var y = new Complex[message.Length];
        for (int n = 0; n < y.Length; n++)
            y[n] = new Complex(FiniteResult(1.0 + (mu * message[n]), "1 + modulationIndex·message"), 0);
        return y;
    }

    /// <summary>Envelope detection of AM, <c>(|y[n]| − 1)/μ</c> (conventions: Analog modulation; ADR 0764).</summary>
    /// <param name="samples">The samples, finite; may be empty.</param>
    /// <param name="modulationIndex">The modulation index μ, positive and finite.</param>
    /// <returns>The message.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a result is past the doubles.</exception>
    public static double[] AmDemodulate(ReadOnlySpan<Complex> samples, double modulationIndex)
    {
        double mu = PositiveScale(modulationIndex, nameof(modulationIndex));
        CheckFinite(samples, nameof(samples));
        var x = new double[samples.Length];
        for (int n = 0; n < x.Length; n++)
            x[n] = FiniteResult((double.Hypot(samples[n].Real, samples[n].Imaginary) - 1.0) / mu, "the demodulated message");
        return x;
    }

    /// <summary>FM of unit amplitude: the phase in cycles is the running sum of the message times
    /// <c>deviation/sampleRate</c>, reduced by its exact remainder (conventions: Analog modulation; ADR 0764).</summary>
    /// <param name="message">The message, real and finite; may be empty.</param>
    /// <param name="deviation">The frequency deviation in Hz per unit of message, positive and finite.</param>
    /// <param name="sampleRate">The sample rate in Hz, positive and finite.</param>
    /// <returns>The complex baseband samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the phase is past the doubles.</exception>
    public static Complex[] FmModulate(ReadOnlySpan<double> message, double deviation, double sampleRate)
    {
        double r = CyclesPerSample(deviation, sampleRate);
        CheckMessage(message);
        var y = new Complex[message.Length];
        double sum = 0;
        for (int n = 0; n < y.Length; n++)
        {
            sum += message[n];
            double nu = FiniteResult(sum * r, "the phase");
            double phi = 2.0 * Math.PI * (nu - Math.Round(nu));
            y[n] = new Complex(Math.Cos(phi), Math.Sin(phi));
        }
        return y;
    }

    /// <summary>FM discriminator: the angle between neighbouring samples over 2π and <c>deviation/sampleRate</c>,
    /// the sample before the first 1 (conventions: Analog modulation; ADR 0764).</summary>
    /// <param name="samples">The samples, finite; may be empty.</param>
    /// <param name="deviation">The frequency deviation in Hz per unit of message, positive and finite.</param>
    /// <param name="sampleRate">The sample rate in Hz, positive and finite.</param>
    /// <returns>The message.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a result is past the doubles.</exception>
    public static double[] FmDemodulate(ReadOnlySpan<Complex> samples, double deviation, double sampleRate)
    {
        double r = CyclesPerSample(deviation, sampleRate);
        CheckFinite(samples, nameof(samples));
        var x = new double[samples.Length];
        (double pi, double pq) = (1.0, 0.0);
        bool previousZero = false;
        for (int n = 0; n < x.Length; n++)
        {
            (double i, double q) = UnitScaled(samples[n]);
            bool zero = samples[n] == Complex.Zero;
            double theta = zero || previousZero ? 0.0 : Math.Atan2(((q * pi) - (i * pq)) + 0.0, (i * pi) + (q * pq));
            x[n] = FiniteResult(theta / (2.0 * Math.PI) / r, "the demodulated message");
            (pi, pq, previousZero) = (i, q, zero);
        }
        return x;
    }

    /// <summary>PLL FM demodulator: a second-order phase-locked loop whose frequency word, over 2π and
    /// <c>deviation/sampleRate</c>, is the message (conventions: Analog modulation; ADR 0926).</summary>
    /// <param name="samples">The samples, finite; may be empty.</param>
    /// <param name="deviation">The frequency deviation in Hz per unit of message, positive and finite.</param>
    /// <param name="sampleRate">The sample rate in Hz, positive and finite.</param>
    /// <param name="kp">The proportional gain on the phase error, finite, not negative.</param>
    /// <param name="ki">The integral gain on the phase error, finite, not negative.</param>
    /// <returns>The message.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a result is past the doubles.</exception>
    public static double[] FmPllDemodulate(ReadOnlySpan<Complex> samples, double deviation, double sampleRate,
        double kp, double ki)
    {
        double r = CyclesPerSample(deviation, sampleRate);
        CheckFinite(samples, nameof(samples));
        if (!(kp >= 0 && double.IsFinite(kp)))
            throw new ArgumentOutOfRangeException(nameof(kp), kp, "must be finite and not negative");
        if (!(ki >= 0 && double.IsFinite(ki)))
            throw new ArgumentOutOfRangeException(nameof(ki), ki, "must be finite and not negative");
        var x = new double[samples.Length];
        double phi = 0, v = 0;
        for (int n = 0; n < x.Length; n++)
        {
            double e = 0;
            if (samples[n] != Complex.Zero)
            {
                (double i, double q) = UnitScaled(samples[n]);
                (double c, double s) = (Math.Cos(phi), Math.Sin(phi));
                e = Math.Atan2(((q * c) - (i * s)) + 0.0, (i * c) + (q * s));
            }
            v += ki * e;
            double w = (kp * e) + v;
            x[n] = FiniteResult(w / (2.0 * Math.PI) / r, "the demodulated message");
            phi += w;
            phi -= Math.Tau * Math.Round(phi / Math.Tau);
        }
        return x;
    }

    /// <summary>FM de-emphasis, the one-pole low-pass <c>y[n] = c·x[n] + a·y[n−1]</c> with <c>a = e^−T</c>,
    /// <c>c = 1 − a</c>, <c>T = 1/(timeConstant·sampleRate)</c>, <c>y[−1] = 0</c> (conventions: Analog modulation;
    /// ADR 0927).</summary>
    /// <param name="message">The message, real and finite; may be empty.</param>
    /// <param name="timeConstant">The time constant in seconds (75 µs or 50 µs in broadcast), positive and finite.</param>
    /// <param name="sampleRate">The sample rate in Hz, positive and finite.</param>
    /// <returns>The de-emphasized message.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] FmDeemphasis(ReadOnlySpan<double> message, double timeConstant, double sampleRate)
    {
        (double a, double c) = Emphasis(timeConstant, sampleRate);
        CheckMessage(message);
        var y = new double[message.Length];
        double prev = 0;
        for (int n = 0; n < y.Length; n++)
        {
            prev = (c * message[n]) + (a * prev);
            y[n] = prev;
        }
        return y;
    }

    /// <summary>FM pre-emphasis, the inverse of <see cref="FmDeemphasis"/>: <c>y[n] = (x[n] − a·x[n−1])/c</c>,
    /// <c>x[−1] = 0</c> (conventions: Analog modulation; ADR 0927).</summary>
    /// <param name="message">The message, real and finite; may be empty.</param>
    /// <param name="timeConstant">The time constant in seconds (75 µs or 50 µs in broadcast), positive and finite.</param>
    /// <param name="sampleRate">The sample rate in Hz, positive and finite.</param>
    /// <returns>The pre-emphasized message.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a result is past the doubles.</exception>
    public static double[] FmPreemphasis(ReadOnlySpan<double> message, double timeConstant, double sampleRate)
    {
        (double a, double c) = Emphasis(timeConstant, sampleRate);
        CheckMessage(message);
        var y = new double[message.Length];
        double prev = 0;
        for (int n = 0; n < y.Length; n++)
        {
            y[n] = FiniteResult((message[n] - (a * prev)) / c, "the pre-emphasized message");
            prev = message[n];
        }
        return y;
    }

    /// <summary>The FM stereo multiplex <c>(1 − p)(M + S·sin 2θ) + p·sin θ</c>, <c>M = L/2 + R/2</c>,
    /// <c>S = L/2 − R/2</c>, <c>θ = 2π·u</c>, <c>u</c> the pilot's cycles <c>ν·n</c> less <c>round(ν·n)</c>,
    /// <c>ν = fmod(pilotFrequency, sampleRate)/sampleRate</c> (conventions: Analog modulation; ADR 0928).</summary>
    /// <param name="left">The left channel, real and finite; may be empty.</param>
    /// <param name="right">The right channel, the same length, real and finite.</param>
    /// <param name="pilotFrequency">The pilot frequency in Hz (19 kHz in broadcast), positive and finite; the
    /// subcarrier is at twice it.</param>
    /// <param name="sampleRate">The sample rate in Hz, positive and finite.</param>
    /// <param name="pilotLevel">The pilot's share of the peak, in [0, 1).</param>
    /// <returns>The composite baseband.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double[] FmStereoComposite(ReadOnlySpan<double> left, ReadOnlySpan<double> right, double pilotFrequency, double sampleRate, double pilotLevel)
    {
        CheckChannel(left, nameof(left));
        CheckChannel(right, nameof(right));
        if (left.Length != right.Length)
            throw new ArgumentException("left and right must be the same length", nameof(right));
        double fp = PositiveScale(pilotFrequency, nameof(pilotFrequency));
        double fs = PositiveScale(sampleRate, nameof(sampleRate));
        if (!(pilotLevel >= 0 && pilotLevel < 1))
            throw new ArgumentOutOfRangeException(nameof(pilotLevel), pilotLevel, "pilotLevel must be in [0, 1)");
        double nu = fp % fs / fs;
        var y = new double[left.Length];
        for (int n = 0; n < y.Length; n++)
        {
            double k = n * nu;
            double theta = 2 * Math.PI * (k - Math.Round(k));
            double mid = (0.5 * left[n]) + (0.5 * right[n]), side = (0.5 * left[n]) - (0.5 * right[n]);
            y[n] = ((1 - pilotLevel) * (mid + (side * Math.Sin(2 * theta)))) + (pilotLevel * Math.Sin(theta));
        }
        return y;
    }

    /// <summary>Decodes an FM stereo multiplex with its own pilot phase θ (as
    /// <see cref="FmStereoComposite"/>): m = h * c, d = h * (c·sin 2θ), h the causal FIR taps,
    /// left = (m + 2d)/(1 − p) and right = (m − 2d)/(1 − p) (conventions: Analog modulation;
    /// ADR 0936).</summary>
    /// <param name="composite">The multiplex, real and finite.</param>
    /// <param name="pilotFrequency">Pilot frequency in Hz, positive and finite.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="pilotLevel">The pilot's share p of the peak, in [0, 1).</param>
    /// <param name="taps">The low-pass FIR taps, at least one, finite.</param>
    /// <returns>The left and right channels.</returns>
    public static LeftRight FmStereoDecode(ReadOnlySpan<double> composite, double pilotFrequency, double sampleRate,
        double pilotLevel, ReadOnlySpan<double> taps)
    {
        CheckChannel(composite, nameof(composite));
        double fp = PositiveScale(pilotFrequency, nameof(pilotFrequency));
        double fs = PositiveScale(sampleRate, nameof(sampleRate));
        double nu = fp % fs / fs;
        var theta = new double[composite.Length];
        for (int n = 0; n < theta.Length; n++)
        {
            double k = n * nu;
            theta[n] = 2 * Math.PI * (k - Math.Round(k));
        }
        return Demultiplex(composite, theta, pilotLevel, taps);
    }

    /// <summary>The pilot phase found by a second-order phase-locked loop: φ = v = 0 at the start, and for each
    /// sample the output is φ, then e = x·cos φ, v ← v + ki·e, φ ← φ + ω0 + kp·e + v, wrapped to [−π, π], ω0 the
    /// nominal pilot's radians per sample (conventions: Analog modulation; ADR 0937).</summary>
    /// <param name="signal">The multiplex, or the pilot filtered from it, real and finite.</param>
    /// <param name="pilotFrequency">The nominal pilot frequency in Hz, positive and finite.</param>
    /// <param name="sampleRate">Sample rate in Hz, positive and finite.</param>
    /// <param name="kp">Proportional gain, finite and not negative.</param>
    /// <param name="ki">Integral gain, finite and not negative.</param>
    /// <returns>The phase φ for each sample, in [−π, π].</returns>
    public static double[] FmStereoPilotPhase(ReadOnlySpan<double> signal, double pilotFrequency, double sampleRate,
        double kp, double ki)
    {
        CheckChannel(signal, nameof(signal));
        double fp = PositiveScale(pilotFrequency, nameof(pilotFrequency));
        double fs = PositiveScale(sampleRate, nameof(sampleRate));
        if (!(kp >= 0 && double.IsFinite(kp)))
            throw new ArgumentOutOfRangeException(nameof(kp), kp, "must be finite and not negative");
        if (!(ki >= 0 && double.IsFinite(ki)))
            throw new ArgumentOutOfRangeException(nameof(ki), ki, "must be finite and not negative");
        double w0 = 2.0 * Math.PI * (fp % fs / fs);
        var output = new double[signal.Length];
        double phi = 0, v = 0;
        for (int n = 0; n < output.Length; n++)
        {
            output[n] = phi;
            double e = signal[n] * Math.Cos(phi);
            v += ki * e;
            phi += w0 + (kp * e) + v;
            if (!double.IsFinite(phi))
                throw new ArgumentException("the loop's phase is past the doubles", nameof(signal));
            phi -= Math.Tau * Math.Round(phi / Math.Tau);
        }
        return output;
    }

    /// <summary>The pilot level, a lock detector for <see cref="FmStereoPilotPhase"/>: y = 0 at the start, and for
    /// each sample z = (2x)·sin φ, y ← y + s·(z − y), and the output is y. For a pilot a·sin θ the mean of z is
    /// a·cos(θ − φ), so a locked loop reads the pilot's amplitude and an unlocked one about 0 (conventions: Analog
    /// modulation; ADR 0939).</summary>
    /// <param name="signal">The multiplex, or the pilot filtered from it, real and finite.</param>
    /// <param name="phase">The loop's phase for each sample, finite, as long as the signal.</param>
    /// <param name="smoothing">The one-pole smoothing s, in (0, 1].</param>
    /// <returns>The level y after each sample.</returns>
    public static double[] FmStereoPilotLevel(ReadOnlySpan<double> signal, ReadOnlySpan<double> phase, double smoothing)
    {
        CheckChannel(signal, nameof(signal));
        CheckChannel(phase, nameof(phase));
        if (phase.Length != signal.Length)
            throw new ArgumentException("phase must be as long as signal", nameof(phase));
        if (!(smoothing > 0 && smoothing <= 1))
            throw new ArgumentOutOfRangeException(nameof(smoothing), smoothing, "smoothing must be in (0, 1]");
        var output = new double[signal.Length];
        double y = 0;
        for (int n = 0; n < output.Length; n++)
        {
            double z = 2.0 * signal[n] * Math.Sin(phase[n]);
            double d = z - y;
            if (double.IsInfinity(d))
            {
                // z and y of opposite signs near the ends of the doubles: the new level lies between
                // them, so take the step in halves (ADR 0946), held between them where the halves
                // round past one (ADR 0949)
                double h = smoothing * ((0.5 * z) - (0.5 * y));
                y = Math.Clamp(y + h + h, Math.Min(y, z), Math.Max(y, z));
            }
            else
            {
                y += smoothing * d;
            }
            if (!double.IsFinite(y))
                throw new ArgumentException("the pilot level is past the doubles", nameof(signal));
            output[n] = y;
        }
        return output;
    }

    /// <summary>Decodes an FM stereo multiplex with a given pilot phase, as from <see cref="FmStereoPilotPhase"/>:
    /// m = h * c, d = h * (c·sin 2φ), h the causal FIR taps, left = (m + 2d)/(1 − p) and right = (m − 2d)/(1 − p)
    /// (conventions: Analog modulation; ADR 0937).</summary>
    /// <param name="composite">The multiplex, real and finite.</param>
    /// <param name="phase">The pilot phase for each sample, finite, as long as the composite.</param>
    /// <param name="pilotLevel">The pilot's share p of the peak, in [0, 1).</param>
    /// <param name="taps">The low-pass FIR taps, at least one, finite.</param>
    /// <returns>The left and right channels.</returns>
    public static LeftRight FmStereoDemultiplex(ReadOnlySpan<double> composite, ReadOnlySpan<double> phase,
        double pilotLevel, ReadOnlySpan<double> taps)
    {
        CheckChannel(composite, nameof(composite));
        CheckChannel(phase, nameof(phase));
        if (phase.Length != composite.Length)
            throw new ArgumentException("phase must be as long as composite", nameof(phase));
        return Demultiplex(composite, phase, pilotLevel, taps);
    }

    private static LeftRight Demultiplex(ReadOnlySpan<double> composite, ReadOnlySpan<double> theta, double pilotLevel,
        ReadOnlySpan<double> taps)
    {
        if (!(pilotLevel >= 0 && pilotLevel < 1))
            throw new ArgumentOutOfRangeException(nameof(pilotLevel), pilotLevel, "pilotLevel must be in [0, 1)");
        var midFilter = new FirFilter(taps);
        var sideFilter = new FirFilter(taps);
        var product = new double[composite.Length];
        for (int n = 0; n < product.Length; n++)
            product[n] = composite[n] * Math.Sin(2 * theta[n]);
        double[] m = midFilter.Process(composite);
        double[] d = sideFilter.Process(product);
        var left = new double[m.Length];
        var right = new double[m.Length];
        for (int n = 0; n < m.Length; n++)
        {
            left[n] = (m[n] + (2 * d[n])) / (1 - pilotLevel);
            right[n] = (m[n] - (2 * d[n])) / (1 - pilotLevel);
            if (!double.IsFinite(left[n]) || !double.IsFinite(right[n]))
                throw new ArgumentException("the decoded channels are past the doubles", nameof(composite));
        }
        return new LeftRight(left, right);
    }

    private static void CheckChannel(ReadOnlySpan<double> x, string paramName)
    {
        foreach (double v in x)
            if (!double.IsFinite(v))
                throw new ArgumentException($"{paramName} must be finite", paramName);
    }

    // a = e^−T and c = 1 − a, T = 1/(timeConstant·sampleRate)
    private static (double A, double C) Emphasis(double timeConstant, double sampleRate)
    {
        double p = PositiveScale(timeConstant, nameof(timeConstant)) * PositiveScale(sampleRate, nameof(sampleRate));
        if (!double.IsFinite(p))
            throw new ArgumentException("timeConstant*sampleRate must be finite", nameof(timeConstant));
        if (p == 0)
            throw new ArgumentException("timeConstant*sampleRate must be positive", nameof(timeConstant));
        double t = 1 / p;
        return (Math.Exp(-t), -Spectral.ExpM1(-t));
    }

    /// <summary>PM of unit amplitude, <c>e^{j·k·x[n]}</c>, <c>k</c> in radians per unit (conventions: Analog
    /// modulation; ADR 0764).</summary>
    /// <param name="message">The message, real and finite; may be empty.</param>
    /// <param name="deviation">The phase deviation <c>k</c> in radians per unit of message, positive and finite.</param>
    /// <returns>The complex baseband samples.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a phase is past the doubles.</exception>
    public static Complex[] PmModulate(ReadOnlySpan<double> message, double deviation)
    {
        double k = PositiveScale(deviation, nameof(deviation));
        CheckMessage(message);
        var y = new Complex[message.Length];
        for (int n = 0; n < y.Length; n++)
        {
            double phi = FiniteResult(k * message[n], "the phase");
            y[n] = new Complex(Math.Cos(phi), Math.Sin(phi));
        }
        return y;
    }

    /// <summary>PM detection: the angle of each sample in (−π, π] over <c>k</c>, 0 for a sample of 0
    /// (conventions: Analog modulation; ADR 0764).</summary>
    /// <param name="samples">The samples, finite; may be empty.</param>
    /// <param name="deviation">The phase deviation <c>k</c> in radians per unit of message, positive and finite.</param>
    /// <returns>The message.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a result is past the doubles.</exception>
    public static double[] PmDemodulate(ReadOnlySpan<Complex> samples, double deviation)
    {
        double k = PositiveScale(deviation, nameof(deviation));
        CheckFinite(samples, nameof(samples));
        var x = new double[samples.Length];
        for (int n = 0; n < x.Length; n++)
        {
            double theta = samples[n] == Complex.Zero ? 0.0 : Math.Atan2(samples[n].Imaginary + 0.0, samples[n].Real);
            x[n] = FiniteResult(theta / k, "the demodulated message");
        }
        return x;
    }

    /// <summary>Single-sideband AM, suppressed carrier: the analytic signal of the message for the upper sideband,
    /// its conjugate for the lower (conventions: Analog modulation; ADR 0765).</summary>
    /// <param name="message">The message, real and finite; may be empty.</param>
    /// <param name="sideband">The sideband kept.</param>
    /// <returns>The complex baseband samples, their real parts the message to rounding.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or the Hilbert part is past the
    /// doubles.</exception>
    public static Complex[] SsbModulate(ReadOnlySpan<double> message, Sideband sideband = Sideband.Upper)
    {
        if (sideband is not (Sideband.Upper or Sideband.Lower))
            throw new ArgumentException("sideband must be Upper or Lower", nameof(sideband));
        CheckMessage(message);
        if (message.IsEmpty)
            return [];
        Complex[] z = Spectral.AnalyticSignal(message);
        for (int n = 0; n < z.Length; n++)
        {
            _ = FiniteResult(z[n].Imaginary, "the Hilbert transform");
            if (sideband == Sideband.Lower)
                z[n] = Complex.Conjugate(z[n]);
        }
        return z;
    }

    /// <summary>Coherent detection of single-sideband AM, <c>I·cos φ + Q·sin φ</c> (conventions: Analog
    /// modulation; ADR 0765).</summary>
    /// <param name="samples">The samples, finite; may be empty.</param>
    /// <param name="phase">The carrier phase φ in radians, finite.</param>
    /// <returns>The message.</returns>
    /// <exception cref="ArgumentException">An argument is out of range, or a result is past the doubles.</exception>
    public static double[] SsbDemodulate(ReadOnlySpan<Complex> samples, double phase = 0.0)
    {
        if (!double.IsFinite(phase))
            throw new ArgumentException("phase must be finite", nameof(phase));
        CheckFinite(samples, nameof(samples));
        (double c, double s) = (Math.Cos(phase), Math.Sin(phase));
        var x = new double[samples.Length];
        for (int n = 0; n < x.Length; n++)
            x[n] = FiniteResult((samples[n].Real * c) + (samples[n].Imaginary * s), "the demodulated message");
        return x;
    }

    /// <summary>AM depth, the envelope's <c>(max − min)/(max + min)</c>, as <c>(1 − ρ)/(1 + ρ)</c> with
    /// <c>ρ = min/max</c> (conventions: Analog modulation; ADR 0767).</summary>
    /// <param name="samples">The samples, finite, at least one, not all zero.</param>
    /// <returns>The depth, 0 for a constant envelope and 1 where it reaches 0.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double AmDepth(ReadOnlySpan<Complex> samples)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        CheckFinite(samples, nameof(samples));
        double top = 0.0;
        foreach (Complex z in samples)
            top = Math.Max(top, Math.Max(Math.Abs(z.Real), Math.Abs(z.Imaginary)));
        if (top == 0)
            throw new ArgumentException("samples must not all be zero", nameof(samples));
        int s = Math.ILogB(top) + 1; // the largest part in [1/2, 1): no envelope overflows
        (double lo, double hi) = (double.PositiveInfinity, 0.0);
        foreach (Complex z in samples)
        {
            double e = double.Hypot(Math.ScaleB(z.Real, -s), Math.ScaleB(z.Imaginary, -s));
            (lo, hi) = (Math.Min(lo, e), Math.Max(hi, e));
        }
        double rho = lo / hi;
        return (1.0 - rho) / (1.0 + rho);
    }

    /// <summary>Peak FM deviation, <c>fs·(c_max − c_min)/2</c>, <c>c</c> the discriminator's angle between
    /// neighbouring samples in cycles (conventions: Analog modulation; ADR 0767).</summary>
    /// <param name="samples">The samples, finite and nonzero, at least 2.</param>
    /// <param name="sampleRate">The sample rate, positive and finite.</param>
    /// <returns>The peak deviation, in the units of <paramref name="sampleRate"/>.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double FmDeviation(ReadOnlySpan<Complex> samples, double sampleRate)
    {
        double fs = PositiveScale(sampleRate, nameof(sampleRate));
        if (samples.Length < 2)
            throw new ArgumentException("samples must hold at least 2 values", nameof(samples));
        CheckFinite(samples, nameof(samples));
        foreach (Complex z in samples)
            if (z == Complex.Zero)
                throw new ArgumentException("samples must be nonzero", nameof(samples));
        (double lo, double hi) = (double.PositiveInfinity, double.NegativeInfinity);
        (double pi, double pq) = UnitScaled(samples[0]);
        for (int n = 1; n < samples.Length; n++)
        {
            (double i, double q) = UnitScaled(samples[n]);
            double c = Math.Atan2(((q * pi) - (i * pq)) + 0.0, (i * pi) + (q * pq)) / (2.0 * Math.PI);
            (lo, hi) = (Math.Min(lo, c), Math.Max(hi, c));
            (pi, pq) = (i, q);
        }
        return fs * ((hi - lo) / 2.0);
    }

    /// <summary>Peak PM deviation in radians, half the spread of the phase unwrapped by summing the
    /// discriminator's angles left to right (conventions: Analog modulation; ADR 0768).</summary>
    /// <param name="samples">The samples, finite and nonzero, at least 1.</param>
    /// <returns>The peak phase deviation in radians.</returns>
    /// <exception cref="ArgumentException">An argument is out of range.</exception>
    public static double PmDeviation(ReadOnlySpan<Complex> samples)
    {
        if (samples.IsEmpty)
            throw new ArgumentException("samples must not be empty", nameof(samples));
        CheckFinite(samples, nameof(samples));
        foreach (Complex z in samples)
            if (z == Complex.Zero)
                throw new ArgumentException("samples must be nonzero", nameof(samples));
        (double p, double lo, double hi) = (0.0, 0.0, 0.0);
        (double pi, double pq) = UnitScaled(samples[0]);
        for (int n = 1; n < samples.Length; n++)
        {
            (double i, double q) = UnitScaled(samples[n]);
            p += Math.Atan2(((q * pi) - (i * pq)) + 0.0, (i * pi) + (q * pq));
            (lo, hi) = (Math.Min(lo, p), Math.Max(hi, p));
            (pi, pq) = (i, q);
        }
        return (hi - lo) / 2.0;
    }

    private static double PositiveScale(double v, string paramName) =>
        double.IsFinite(v) && v > 0 ? v : throw new ArgumentException($"{paramName} must be positive and finite", paramName);

    private static double CyclesPerSample(double deviation, double sampleRate)
    {
        double r = PositiveScale(deviation, nameof(deviation)) / PositiveScale(sampleRate, nameof(sampleRate));
        return double.IsFinite(r) && r > 0 ? r
            : throw new ArgumentException("deviation/sampleRate must be positive and finite", nameof(deviation));
    }

    private static void CheckMessage(ReadOnlySpan<double> message)
    {
        foreach (double v in message)
            if (!double.IsFinite(v))
                throw new ArgumentException("message must be finite", nameof(message));
    }

    private static double FiniteResult(double v, string what) =>
        double.IsFinite(v) ? v : throw new ArgumentException($"{what} is past the doubles");

    private static (double I, double Q) UnitScaled(Complex z)
    {
        // the sample times the power of 2 that puts its larger part in [1/2, 1); 0 stays 0
        double m = Math.Max(Math.Abs(z.Real), Math.Abs(z.Imaginary));
        int e = m == 0 ? 0 : Math.ILogB(m) + 1;
        return (Math.ScaleB(z.Real, -e), Math.ScaleB(z.Imaginary, -e));
    }

    private static void CheckFinite(ReadOnlySpan<Complex> x, string paramName)
    {
        foreach (Complex z in x)
            if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary))
                throw new ArgumentException($"{paramName} must be finite", paramName);
    }
}
