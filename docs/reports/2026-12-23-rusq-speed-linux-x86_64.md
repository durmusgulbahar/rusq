# Rusq speed on Linux x86-64, 2026-12-23

## Summary

AVX2 makes Rusq's detection-event sampling 4–6% faster on this Ryzen 5 7500F, and the results are identical. That is too little to make it the default, because such a build would not start on processors without AVX2. Rusq's sampling takes 0.08–0.14 of Stim's time, but the two do not do the same work, so this is not a fair speed ratio (see Sampling). Against PyMatching every prediction is the same; Rusq is slower on small codes (12–30% at d=5, 4–7% at d=9), equal or up to 7% faster at d=13 and 5–16% faster at d=17 and d=21. It is faster than ldpc everywhere and 5–13% faster than relay-bp. Two benchmark scripts were wrong and are fixed on this branch (findings 1 and 2).

## Environment

| | |
|---|---|
| CPU | AMD Ryzen 5 7500F, 6 cores / 12 threads, 32 MiB L3 |
| System | Ubuntu 26.04.1 under WSL 3.0.5.0, kernel 6.18.58.1-microsoft-standard-WSL2, 10 GiB memory visible |
| Rust | rustc and cargo 1.100.1 |
| Python | 3.14.4; stim 1.16.0, pymatching 2.4.0, ldpc 2.4.1, relay-bp 0.3.0, numpy 2.5.5, scipy 1.18.1 |
| Commits | rusq `6ca82b4`, rust_matching `3b134ef` (`pypi-release`) |
| Checks before measuring | Rusq Python tests 44 passed, rust_matching Python tests 23 passed |

Stim's wheel contains only an SSE2 and a portable build, so Stim did not use AVX2 here.

## Sampling

`benchmarks/frame/compare.py`, three runs per build, alternating. Median [lowest–highest].

| Circuit | Shots | Stim s (6 runs) | Rusq SSE2 s | Rusq AVX2 s | SSE2 / Stim | AVX2 / Stim | Events per shot, Stim / Rusq |
|---|---|---|---|---|---|---|---|
| surface d=3 r=3 p=0.001 | 1,000,000 | 0.086 [0.083–0.126] | 0.011 [0.011–0.011] | 0.010 [0.010–0.010] | 0.13 | 0.12 | 0.29 / 0.30 |
| surface d=5 r=5 p=0.001 | 1,000,000 | 0.288 [0.283–0.312] | 0.041 [0.041–0.046] | 0.039 [0.038–0.041] | 0.14 | 0.14 | 1.76 / 1.77 |
| surface d=11 r=11 p=0.001 | 100,000 | 0.285 [0.279–0.291] | 0.041 [0.040–0.048] | 0.038 [0.038–0.038] | 0.14 | 0.13 | 22.51 / 22.51 |
| surface d=21 r=21 p=0.001 | 20,000 | 0.639 [0.579–0.673] | 0.057 [0.057–0.062] | 0.054 [0.052–0.058] | 0.09 | 0.08 | 167.26 / 167.01 |

- **Not equal work.** Stim's time includes turning the data to one row per shot and copying it into numpy. Rusq's stops at one row per detector.
- **Mean events agree.** Both are compared with the exact mean from Stim's error model:

```
d=3 exact 0.2948 | Stim 0.2942 (-0.9 standard errors) | Rusq 0.2954 (+0.7) | standard error 0.0008
d=5 exact 1.7647 | Stim 1.7613 (-1.7 standard errors) | Rusq 1.7705 (+2.8) | standard error 0.0020
d=11 exact 22.5104 | Stim 22.4992 (-0.5 standard errors) | Rusq 22.5071 (-0.1) | standard error 0.0243
d=21 exact 167.2971 | Stim 167.2280 (-0.5 standard errors) | Rusq 167.0130 (-1.9) | standard error 0.1507
```

  Rusq's largest deviation (d=5, +2.8) is chance: with 20 million shots it is +0.2. At d=21, 200,000 shots gave −2.7 and 1.5 million gave −1.1 (`event-rates-more-shots.log`).

### SSE2 against AVX2, more precisely

The script prints milliseconds, and its AVX2 gain (1–3 ms) is hardly larger than that. So the same two binaries (equal checksums) were also run directly, 20 alternating pairs per circuit with 5–20 times more shots:

| Circuit | Shots | SSE2 s | AVX2 s | AVX2 / SSE2, median of pairs | Middle half of the pairs |
|---|---|---|---|---|---|
| d=3 | 20,000,000 | 0.2099 | 0.2014 | 0.964 | 0.948–0.971 |
| d=5 | 5,000,000 | 0.2033 | 0.1913 | 0.944 | 0.929–0.952 |
| d=11 | 500,000 | 0.2315 | 0.2195 | 0.951 | 0.927–0.969 |
| d=21 | 100,000 | 0.2878 | 0.2696 | 0.937 | 0.934–0.939 |

Both builds count exactly the same events. The AVX2 binary has 547 disassembly lines with 256-bit registers, the default one has none.

## Decoders

Default build, two runs (first / second). Decoding time only.

| Script | Setting | Reference s | Rusq 1 thread s | Rusq 8 threads s | Rusq 1t / reference | Different predictions | Logical errors, reference / Rusq |
|---|---|---|---|---|---|---|---|
| correlated | d=5 p=0.005, 100,000 shots, plain | 0.15 / 0.15 | 0.17 / 0.17 | 0.03 / 0.03 | 1.13 / 1.13 | 0 of 100,000 | 1638 / 1638 |
| correlated | d=5 p=0.005, 100,000 shots, correlated | 0.39 / 0.39 | 0.42 / 0.43 | 0.08 / 0.07 | 1.08 / 1.10 | 0 of 100,000 | 1209 / 1209 |
| correlated | d=7 p=0.005, 50,000 shots, plain | 0.27 / 0.27 | 0.29 / 0.29 | 0.05 / 0.05 | 1.07 / 1.07 | 0 of 50,000 | 606 / 606 |
| correlated | d=7 p=0.005, 50,000 shots, correlated | 0.69 / 0.70 | 0.70 / 0.70 | 0.12 / 0.13 | 1.01 / 1.00 | 0 of 50,000 | 345 / 345 |
| correlated | d=9 p=0.005, 20,000 shots, plain | 0.26 / 0.26 | 0.27 / 0.27 | 0.05 / 0.05 | 1.04 / 1.04 | 0 of 20,000 | 173 / 173 |
| correlated | d=9 p=0.005, 20,000 shots, correlated | 0.68 / 0.68 | 0.66 / 0.66 | 0.12 / 0.12 | 0.97 / 0.97 | 0 of 20,000 | 55 / 55 |
| correlated | d=11 p=0.003, 20,000 shots, plain | 0.25 / 0.25 | 0.26 / 0.26 | 0.05 / 0.05 | 1.04 / 1.04 | 0 of 20,000 | 4 / 4 |
| correlated | d=11 p=0.003, 20,000 shots, correlated | 0.69 / 0.70 | 0.65 / 0.64 | 0.12 / 0.12 | 0.94 / 0.91 | 0 of 20,000 | 0 / 0 |
| bposd | color d=3 r=3 p=0.004, 100,000 shots | 0.76 / 0.76 | 0.49 / 0.48 | 0.09 / 0.10 | 0.64 / 0.63 | 2156 of 100,000 | 6155 / 4669 |
| bposd | color d=5 r=5 p=0.003, 10,000 shots | 7.77 / 7.77 | 3.26 / 3.19 | 0.58 / 0.59 | 0.42 / 0.41 | 0 of 10,000 | 155 / 155 |
| bposd | BB [[72,12,6]] r=6 p=0.001, 2,000 shots | 658.72 / 648.34 | 36.73 / 36.79 | 6.79 / 6.61 | 0.06 / 0.06 | 0 of 2,000 | 10 / 10 |
| relay | surface d=7 r=7 p=0.004, 3,000 shots | 58.04 / 57.46 | 52.85 / 53.13 | 9.82 / 9.43 | 0.91 / 0.92 | 4 of 3,000 | 7 / 5 |
| relay | BB [[72,12,6]] r=6 p=0.003, 2,000 shots | 148.82 / 152.09 | 141.00 / 140.95 | 25.28 / 25.38 | 0.95 / 0.93 | 12 of 2,000 | 15 / 13 |
| relay | gross [[144,12,12]] r=12 p=0.003, 300 shots | 310.08 / 321.08 | 280.43 / 280.52 | 138.52 / 139.51 | 0.90 / 0.87 | 0 of 300 | 0 / 0 |

The reference uses one thread. relay-bp was also run on all 12 hardware threads: 7.94 / 7.99 s, 26.76 / 26.72 s and 195.10 / 194.71 s for its three circuits.

### PyMatching, plain matching, d=5 to d=21

`benchmarks/decode/compare.py` after its fix (finding 1), two runs (first / second), microseconds per shot, one thread each.

| d | p | Shots | PyMatching | Rusq | Rusq / PyMatching | Different predictions | Logical errors, PyMatching / Rusq |
|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200,000 | 0.27 / 0.24 | 0.31 / 0.31 | 1.16 / 1.30 | 0 | 23 / 23 |
| 5 | 0.005 | 100,000 | 1.42 / 1.43 | 1.74 / 1.69 | 1.22 / 1.18 | 0 | 1439 / 1439 |
| 5 | 0.01 | 100,000 | 3.47 / 3.52 | 3.94 / 3.94 | 1.13 / 1.12 | 0 | 8490 / 8490 |
| 9 | 0.001 | 100,000 | 1.87 / 1.89 | 2.00 / 2.00 | 1.07 / 1.06 | 0 | 0 / 0 |
| 9 | 0.005 | 50,000 | 12.76 / 12.90 | 13.48 / 13.48 | 1.06 / 1.04 | 0 | 318 / 318 |
| 9 | 0.01 | 20,000 | 35.98 / 36.19 | 37.46 / 37.58 | 1.04 / 1.04 | 0 | 2540 / 2540 |
| 13 | 0.001 | 50,000 | 6.54 / 6.74 | 6.22 / 6.26 | 0.95 / 0.93 | 0 | 0 / 0 |
| 13 | 0.005 | 20,000 | 45.89 / 46.52 | 45.97 / 46.19 | 1.00 / 0.99 | 0 | 68 / 68 |
| 17 | 0.001 | 20,000 | 15.34 / 16.12 | 14.44 / 14.41 | 0.94 / 0.89 | 0 | 0 / 0 |
| 17 | 0.005 | 5,000 | 118.60 / 119.85 | 112.23 / 112.56 | 0.95 / 0.94 | 0 | 7 / 7 |
| 21 | 0.001 | 10,000 | 32.70 / 33.51 | 28.02 / 28.04 | 0.86 / 0.84 | 0 | 0 / 0 |
| 21 | 0.005 | 2,000 | 259.19 / 264.29 | 227.62 / 227.94 | 0.88 / 0.86 | 0 | 1 / 1 |

## Noise

- **Sampling script:** up to 20% between runs for Rusq and 16% for Stim, apart from one Stim run at d=3 (0.126 s against 0.083–0.088 s). The script alone cannot show the AVX2 gain; the paired runs can.
- **Decoders:** at most 4% between the two runs for one thread, and up to 14% for the shortest 8-thread times, which are printed as 0.07–0.13 s.
- **`decode`:** about 5% at most between the two runs, except PyMatching at d=5, p=0.001 (0.27 and 0.24 µs).
- **Rounding:** `correlated` prints 0.01 s steps, which is 4–7% of the plain times. The 4% differences at d=9 and d=11 plain are one such step, so read them as a tie. The same goes for correlated d=7 and d=9.

## Findings

1. **`benchmarks/decode/compare.py` is out of date.** It calls the example `decode_b8` with four arguments. The example needs a thread count, a decoder and an output file too, since `7bf350f`, and stops with "index out of bounds" (`decode_b8-arguments.log`). The script also expects the older text output, while the example prints JSON. Not specific to Linux. **Fixed** after the measurement; the 12 settings are in the table above.
2. **`benchmarks/relay/compare.py` gives the decoders different numbers.** relay-bp gets Stim's error model, Rusq builds its own from the circuit. That is why 4 of 3,000 and 12 of 2,000 predictions differ. With the same model text for both, 0 of 3,000 and 0 of 2,000 differ, and the logical errors are equal: 7 and 15 (`relay-same-input.log`). It is the cause already fixed in the Python test. **Fixed** in the script too: relay-bp now gets Rusq's model, and a full run gives 0 differences on all three circuits and equal logical errors, with times like before (`relay-fixed-1.log`). The table above is from before the fix.
3. **`bposd`, color code d=3: the models differ.** ldpc has 64 columns, one per set of detectors. The circuit has 72 distinct errors: 8 sets occur both with and without a logical flip (`color-d3-columns.log`). Rusq keeps all 72 and makes fewer logical errors, 4,669 against 6,155. The other two circuits have equal columns and equal predictions.
4. **Threads:** 8 threads make Rusq's Relay-BP 5.4–5.6 times faster on the two smaller circuits, but only 2.0 times on the gross code. relay-bp gains only 1.6 times there with 12. The cause was not studied.

## Not run / limitations

- The fixed `relay` script was run once, the fixed `decode` script twice. Both were run after the main measurement, on the same day.
- `benchmarks/pipeline` and `benchmarks/dem`: not run. They use `time -l`, which only macOS has.
- **The runs were made in two sessions.** The first was stopped by hand during the first `relay` run, so the computer could be used. That partial run is not in the tables (`relay-1-interrupted.log`). The first `correlated` and `bposd` runs are from the first session, the rest of the decoders from the second.
- Load was below 1 before every script. The programs open in Windows were not controlled.
- ldpc is called once per shot from Python, as in its own sinter decoder. That call is part of its time and matters most for the smallest circuit.
- AVX2 was measured for sampling only, not for the decoders, and on this processor only.

Logs and the scripts behind the extra checks are in `2026-12-23-rusq-speed-linux-x86_64/`. The home folder and the account name are masked.
