# ADR 0959: appending to a `.npy` file

Status: accepted, 2026-12-21.

## Context

ADR 0958 lets a WAV file grow a piece at a time. `.npy` is the other plain-sample format here, and
`read_npy` / `read_npy_2d` already read it a range at a time (ADR 0957), so it is the next
streaming write.

## Decision

- `append_npy(path, x)` (C# `AppendNpy(path, x)` for `ReadOnlySpan<double>`,
  `ReadOnlySpan<Complex>`, `double[,]` and `Complex[,]`) adds items to the end of a 1-D `.npy`
  file, or rows to the end of a 2-D one. A 1-D file takes a 1-D `x`; a 2-D file takes a 2-D `x`
  with the file's number of columns.
- The file must be one `read_npy` or `read_npy_2d` reads (the same checks and errors), with a
  float or complex descr of 4 or 8 bytes per part, in either byte order: `'<f8'`, `'>f8'`,
  `'<f4'`, `'>f4'`, `'<c16'`, `'>c16'`, `'<c8'`, `'>c8'`. Binary16 and integer files are
  rejected: narrowing to them needs rounding and range rules of their own that nothing asks for
  yet. A 2-D file in Fortran order is rejected too, since its rows are not contiguous. A 1-D file
  may have either `fortran_order`; for one dimension the layout is the same.
- Values are written in the file's own descr. Python converts `x` to `float64` (`complex128` for
  complex `x`) first, as `write_npy` does; C# takes doubles already. Narrowing a part to binary32
  rounds to nearest, ties to even; a value beyond the binary32 range becomes an infinity of its
  sign, as a cast does. NaN stays NaN. A real `x` goes into a complex file with zero imaginary
  parts; a complex `x` into a real file is invalid.
- The header is rewritten in `write_npy`'s layout, `{'descr': …, 'fortran_order': …, 'shape': …, }`
  with the file's descr and `fortran_order` and the new shape, padded with spaces to the old header
  length less one, then a newline. The header length and version stay, so the data does not move.
  If the new text and its newline do not fit, the append is invalid. `numpy.save` leaves room for
  shapes to grow, and `write_npy`'s 118 bytes fit any shape, so this only rejects hand-made files
  with tight headers. The text is rewritten even when `x` is empty.
- A 2-D shape past 2147483591 rows is invalid, as `read_npy_2d` would reject it.
- Every check and the encoding come before the file is changed, so a rejected append leaves it as
  it was. The data is written first, then the header; nothing makes the write atomic.
- So appending to a file `write_npy` wrote gives the bytes `write_npy` writes for the joined
  array.

## Consequences

- An `append_npy` vector op copies a fixture, appends, and returns the file's bytes; the
  generator packs the expected bytes with `struct`.
- Not built: appending to SigMF recordings, to `.npz` members, to binary16 and integer `.npy`
  files, and to 2-D Fortran-order ones.
