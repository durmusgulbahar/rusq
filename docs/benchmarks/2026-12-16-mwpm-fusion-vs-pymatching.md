# MWPM decoders: fusion-blossom (Rust) vs PyMatching 2 (C++)

Date: 2026-12-16. Machine: Apple M3, single thread. Question: can Rusq use the
existing Rust MWPM library (fusion-blossom) instead of writing its own?

## Setup (`benchmarks/mwpm/`)

- `gen.py`: Stim rotated surface code memory, `rounds = d`, standard circuit noise p.
  Matching graph from `pymatching.Matching.from_detector_error_model` so both decoders
  see the same graph. Weights are discretized as PyMatching does internally (2^24 levels),
  doubled for fusion-blossom (it needs even integers): both solve the same integer problem.
  PyMatching is timed on `decode_batch` (C++ loop, no per-shot Python).
- `fusion_bench`: fusion-blossom 0.2.13 (commit fa69060), `SolverSerial`, default
  features off, release + fat LTO. Each boundary edge has its own virtual vertex.

## Results

| config | shots | defects/shot | PyMatching LER | fusion LER | same prediction | PyMatching µs/shot | fusion µs/shot | fusion slower by |
|---|---|---|---|---|---|---|---|---|
| d5 p=0.001 | 200000 | 1.8 | 0.00014 | 0.00014 | 100% | 0.23 | 2.86 | 12x |
| d5 p=0.005 | 100000 | 8.3 | 0.01473 | 0.01471 | 99.998% | 1.29 | 20.3 | 16x |
| d9 p=0.001 | 100000 | 11.9 | 0 | 0 | 100% | 1.56 | 30.2 | 19x |
| d9 p=0.005 | 50000 | 55.9 | 0.00664 | 0.00664 | 100% | 10.5 | 295 | 28x |
| d13 p=0.001 | 50000 | 37.9 | 0 | 0 | 100% | 4.93 | 129 | 26x |
| d13 p=0.005 | 20000 | 177 | 0.00260 | 0.00260 | 100% | 37.4 | 1384 | 37x |
| d17 p=0.001 | 20000 | 87.3 | 0 | 0 | 100% | 11.1 | 351 | 32x |
| d17 p=0.005 | 10000 | 407 | 0.00100 | 0.00100 | 100% | 95.4 | 4412 | 46x |

- **Correctness: equal.** Both are exact MWPM; the 2 differing shots in 100k are ties.
- **Speed: fusion-blossom is 12-46x slower** single-threaded, and the gap grows with
  defects per shot (fusion: 2.4 → 10.8 µs per defect; PyMatching: 0.16 → 0.23).
  The authors report 5-20x and recommend PyMatching for CPU efficiency. Their `unsafe_pointer`
  mode (said to be 1.5-3x faster) needs nightly Rust and wasn't measured.
- **Footprint:** 74 crates in the dependency tree (clap, chrono, parking_lot, petgraph, ...).

## Decision

Rusq writes its own Rust-native sparse blossom (the PyMatching 2 algorithm;
PyMatching is Apache-2.0, about 6k lines of C++ core). Goal: PyMatching's speed or better.
fusion-blossom and PyMatching serve as test oracles (exact MWPM, so the matching weight must
agree on every shot). fusion-blossom's idea of splitting one shot across threads and fusing the
results is kept for later (low-latency decoding).

## What PyMatching doesn't do → can Rusq?

| Gap | Rusq |
|---|---|
| Rust-native, no Python: decoding inside the same process as sampling, no bit-array transfer | Yes: the decoder reads the frame simulator's output directly |
| Single-threaded; sinter parallelizes with processes | Yes: threads over shot batches, shared read-only graph |
| One shot can't use more than one core (latency at large d) | Later: fusion-blossom-style partition and fuse |
| Needs graphlike (decomposed) errors; hyperedges are dropped or must be decomposed | Later: hypergraph decoders (MWPF, BP+OSD, Relay-BP) behind the same `Decoder` trait |
