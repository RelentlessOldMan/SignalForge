# ADR 0889: a Welch median over a NaN segment is NaN

Status: accepted, 2026-12-15.

## Context

`welch_psd` with `average="median"` takes the median over segments of each bin's power.
Samples are not checked, so a NaN sample makes its segment's powers NaN. Python's `np.median`
returns NaN for a bin with any NaN. C# sorted each bin with `Array.Sort`, which puts NaN first,
and took the middle value, so for three or more segments it returned a finite value (2.4 for
9.6, or 9.6 for NaN). A cross-language differential fuzz found it: it put a NaN or an infinity
into one element of each vector case's data, and the C# runner checked Python's result.

## Decision

- In C#, a bin whose sorted values start with NaN gives NaN, as NumPy's median does.

## Consequences

- Both languages give NaN in every bin that a NaN segment reaches.
- A new vector, `welch_psd.median_nan_segment`, with a NaN in one of five segments, and a test
  in each language for 2 to 5 segments.
