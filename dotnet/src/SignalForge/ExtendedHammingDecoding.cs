namespace SignalForge;

/// <summary>The data bits of <see cref="Coding.ExtendedHammingDecode"/> and each block's status
/// (conventions: Extended Hamming codes; ADR 0917).</summary>
/// <param name="Bits">The data bits, 2ʳ − 1 − r per block.</param>
/// <param name="Status">Per block: 0 no error found, 1 one error corrected, 2 an even number of
/// errors found and the block's data left as received.</param>
public sealed record ExtendedHammingDecoding(byte[] Bits, byte[] Status);
