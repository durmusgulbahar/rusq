# User guide: from a circuit to a logical error rate

This guide starts with a small error correction circuit, finds out what can go wrong in it,
decodes it, and ends with a plot of logical error rates. It uses Python; the
[command line](#the-command-line) does the same without writing code, and all of it is
available in Rust (`rusq_stab`, `rusq_decode`).

Every example here is run by the tests, and the outputs are compared with what is printed
below them.

- [Install](#install)
- [A circuit](#a-circuit)
- [Sampling](#sampling)
- [What can go wrong: the error model](#what-can-go-wrong-the-error-model)
- [Decoding](#decoding)
- [Checking a circuit](#checking-a-circuit)
- [Logical error rates for many circuits](#logical-error-rates-for-many-circuits)
- [Choosing a decoder](#choosing-a-decoder)
- [Pauli strings and tableaus](#pauli-strings-and-tableaus)
- [The command line](#the-command-line)
- [Coming from Stim](#coming-from-stim)

## Install

Rusq is not on PyPI yet. From a copy of the repository, with Rust and Python installed:

```sh
cd rusq_py && pip install maturin && maturin develop --release
```

## A circuit

A quantum error correcting code spreads one qubit of information over many. This is the
smallest example, a repetition code: qubits 0, 2 and 4 hold the data, and qubits 1 and 3
measure whether their neighbours agree. If one data qubit flips, the comparisons say which.

```python
import rusq

circuit = rusq.Circuit("""
    R 0 1 2 3 4
    TICK
    X_ERROR(0.1) 0 2 4
    CX 0 1 2 3
    CX 2 1 4 3
    M 1 3
    DETECTOR rec[-2]
    DETECTOR rec[-1]
    TICK
    M 0 2 4
    DETECTOR rec[-3] rec[-2] rec[-5]
    DETECTOR rec[-2] rec[-1] rec[-4]
    OBSERVABLE_INCLUDE(0) rec[-1]
""")
print(circuit.num_qubits, circuit.num_detectors, circuit.num_observables)
```

```text
5 4 1
```

The format is [Stim's](https://github.com/quantumlib/Stim/blob/main/doc/file_format_stim_circuit.md):

- `R`, `CX`, `M` reset, entangle and measure. The numbers are qubits.
- `X_ERROR(0.1)` is noise: each of these qubits flips with probability 0.1.
- `rec[-1]` is the last measurement result, `rec[-2]` the one before.
- A `DETECTOR` is a set of results whose parity is always the same without noise. When it
  is not, something went wrong nearby: a *detection event*.
- `OBSERVABLE_INCLUDE(0)` says which results give the logical qubit. A *logical error* is a
  flip of the observable that the decoder does not know about.

A picture helps to check a circuit. `diagram("timeline-svg")` gives an image, in a notebook
or as a file.

```python
print(rusq.Circuit("H 0\nCX 0 1\nTICK\nREPEAT 3 {\n    MZZ 0 1\n    DETECTOR rec[-1]\n}").diagram())
```

```text
     /-\ /REP 3 /--------------------------------------------\ \
q0: -H-@-|------MZZ:rec[0+iter]-DETECTOR:D[0+iter]=rec[0+iter]-|-
       | |      |                                              |
q1: ---X-|------MZZ--------------------------------------------|-
     \-/ \      \--------------------------------------------/ /
```

The circuits that people use most can be generated, with noise:

```python
surface = rusq.Circuit.generated(
    "surface_code:rotated_memory_z", distance=5, rounds=5,
    after_clifford_depolarization=0.004,
    before_measure_flip_probability=0.004,
    after_reset_flip_probability=0.004,
)
print(surface.num_qubits, surface.num_measurements, surface.num_detectors)
```

```text
64 145 120
```

The others are `surface_code:rotated_memory_x`, `unrotated_memory_x` and `_z`,
`repetition_code:memory` and `color_code:memory_xyz`. The noise parameters are
`after_clifford_depolarization`, `before_round_data_depolarization`,
`before_measure_flip_probability` and `after_reset_flip_probability`.

## Sampling

A detector sampler runs the circuit many times and gives the detection events, one row per
shot, one column per detector. With the same `seed`, the results are the same on every
machine, however many cores it has. Without one, they are different each time.

```python
sampler = surface.compile_detector_sampler(seed=7)
events, flips = sampler.sample(100_000, separate_observables=True)
print(events.shape, flips.shape, f"{events.mean():.3f}")
```

```text
(100000, 120) (100000, 1) 0.049
```

`compile_sampler()` gives the measurement results themselves.

## What can go wrong: the error model

The detector error model lists every independent error, its probability, and what it flips:
detectors `D0`, `D1`, … and observables `L0`, …

```python
print(circuit.detector_error_model())
```

```text
error(0.1) D0
error(0.1) D0 D1
error(0.1) D1 L0
detector D2
detector D3
```

The error in the middle qubit sets off both comparisons, the others one each. (Detectors 2
and 3 compare the final measurements with the earlier ones; nothing goes wrong in between.)

Matching decoders need errors that flip at most two detectors. With
`decompose_errors=True`, larger ones are split into such parts.

## Decoding

A decoder guesses from the detection events whether the observable flipped. Where the guess
is wrong, there is a logical error.

```python
model = surface.detector_error_model(decompose_errors=True)
decoder = rusq.Matching(model)
wrong = (decoder.decode_batch(events) != flips).any(axis=1)
print(f"without a decoder {flips.mean():.4f}, with {wrong.mean():.4f}")
```

```text
without a decoder 0.1514, with 0.0035
```

`estimate` does the three steps at once, in small batches on all cores, so the number of
shots is not limited by the memory:

```python
result = rusq.estimate(surface, 1_000_000, seed=7)
print(result["errors"], result["shots"])
```

```text
3809 1000000
```

With `k` errors in `n` shots, the rate is `k / n`, give or take `sqrt(k) / n`: a hundred
errors give it to about 10%.

## Checking a circuit

How many errors does it take to flip the observable without setting off any detector? For a
good circuit of distance 5, five. Fewer means that the circuit spreads errors, for example
because the gates are in a bad order.

```python
print(len(surface.shortest_graphlike_error()))
```

```text
5
```

Each of these errors also says where in the circuit it comes from. Here a detector is
missing: nothing looks at qubit 0, and a single error goes unnoticed.

```python
bad = rusq.Circuit("R 0 1\nX_ERROR(0.1) 0\nM 0 1\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-2]")
print(bad.shortest_graphlike_error()[0])
```

```text
ExplainedError {
    dem_error_terms: L0
    CircuitErrorLocation {
        flipped_pauli_product: X0
        Circuit location stack trace:
            (after 0 TICKs)
            at instruction #2 (X_ERROR) in the circuit
            at target #1 of the instruction
            resolving to X_ERROR(0.1) 0
    }
}
```

This looks at errors with at most two detectors. `search_for_undetectable_logical_errors`
also combines larger ones (it can miss the shortest), and `shortest_error_sat_problem`
writes a problem file for a maxSAT solver, which finds the exact answer.

## Logical error rates for many circuits

Whether a code works shows in how the logical error rate changes with the distance: below
the *threshold*, larger codes are better. `collect` samples and decodes many circuits. It
stops at `max_shots`, or as soon as a circuit has `max_errors` errors, which saves most of
the time where errors are common.

```python
tasks = [
    (rusq.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                            after_clifford_depolarization=p), {"d": d, "p": p})
    for p in [0.004, 0.02]
    for d in [3, 5, 7]
]
stats = rusq.collect(tasks, max_shots=200_000, max_errors=2000, decoders=["matching"],
                     save_resume_filepath="results.csv")
for s in stats:
    m = s["json_metadata"]
    print(f"p={m['p']:<5} d={m['d']}  {s['logical_error_rate']:.5f} ± {s['standard_error']:.5f}")
```

```text
p=0.004 d=3  0.00331 ± 0.00013
p=0.004 d=5  0.00196 ± 0.00010
p=0.004 d=7  0.00089 ± 0.00007
p=0.02  d=3  0.06631 ± 0.00142
p=0.02  d=5  0.13034 ± 0.00272
p=0.02  d=7  0.19619 ± 0.00392
```

At `p = 0.004` each step in distance lowers the rate, at `p = 0.02` it raises it: the
threshold is in between.

Results are written to the file as they come in. When a run is stopped, by Ctrl-C or a crash,
the same call goes on where it was; with a larger `max_shots` or `max_errors` it adds the
missing shots. The file has the format of [sinter](https://pypi.org/project/sinter/), which
can also plot it:

    sinter plot --in results.csv --group_func "f'd={m.d}'" --x_func m.p --show

## Choosing a decoder

| Decoder | For | In `collect` |
|---|---|---|
| `Matching` | surface and repetition codes: the fastest | `matching` |
| `Matching(enable_correlations=True)` | the same codes, more accurate, slower | `matching_correlated` |
| `BpOsdDecoder` | any code, also qLDPC and color codes; much slower | `bposd` |
| `RelayBpDecoder` | qLDPC codes, often more accurate than BP+OSD there | `relay` |

BP+OSD and Relay-BP take the model without `decompose_errors`. Options go after the name.
They matter: with its default options BP+OSD is worse than matching in this example, with
the ones below it is better.
All decoders see the same shots, so small differences between them show early.

```python
circuit = rusq.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=3,
                                 after_clifford_depolarization=0.01)
names = ["matching", "matching_correlated",
         "bposd max_iter=30 ms_scaling_factor=0.625 osd_method=osd_cs osd_order=5"]
for s in rusq.collect([(circuit, {})], max_shots=20_000, decoders=names):
    print(f"{s['errors']:>4}  {s['decoder']}")
```

```text
 410  matching
 391  matching_correlated
 358  bposd max_iter=30 ms_scaling_factor=0.625 osd_method=osd_cs osd_order=5
```

## Pauli strings and tableaus

A `PauliString` is a product of X, Y and Z with a sign. `after` moves it through a circuit,
which answers questions like "what does this error become?":

```python
error = rusq.PauliString("X__")
print(error.after(rusq.Circuit("CX 0 1\nCX 1 2")))

xx, zz = rusq.PauliString("XX"), rusq.PauliString("ZZ")
print(xx * zz, xx.commutes(zz), xx.commutes(rusq.PauliString("Z_")))
```

```text
+XXX
-YY True False
```

A `Tableau` is a whole Clifford operation: what it does to each X and each Z. It can be made
from a circuit, a gate, or the stabilizers of the state you want, and be turned into a
circuit again:

```python
bell = rusq.Tableau.from_stabilizers([xx, zz])
print(bell.to_circuit())
print(bell.then(bell.inverse()) == rusq.Tableau(2))
```

```text
H 1
CX 1 0
H 1 0
True
```

## The command line

`cargo install --path rusq_cli` installs the `rusq` command. It has Stim's and PyMatching's
command names, flags and file formats. `rusq help` lists everything.

```sh
rusq gen --code repetition_code --task memory --distance 3 --rounds 2 --before_round_data_depolarization 0.01 --out c.stim
rusq analyze_errors --in c.stim --out c.dem
rusq distance --in c.stim
```

```text
{"errors":["D0","D0 D1","D1 L0"],"graphlike_distance":3}
```

The steps one by one, through files:

```sh
rusq detect --in c.stim --shots 100000 --seed 1 --out events.b8 --out_format b8 --obs_out flips.b8 --obs_out_format b8
rusq count_mistakes --dem c.dem --in events.b8 --in_format b8 --obs_in flips.b8 --obs_in_format b8
```

```text
31 / 100000
```

A sweep, saved to a file. Run it again to go on after an interruption:

```sh
rusq collect --code surface_code --task rotated_memory_z --distance 3,5 --p 0.005,0.01 --max_shots 20000 --max_errors 500 --save sweep.csv > sweep.json
```

And a picture:

```sh
echo "H 0
CX 0 1
M 0 1" | rusq diagram
```

```text
q0: -H-@-M:rec[0]-
       |
q1: ---X-M:rec[1]-
```

## Coming from Stim

Circuits, models and result files are the same, and so are the names, so often only the
import changes. `str(circuit)` goes from one to the other. The differences:

- `rusq.Circuit` is read-only: build the text, or build it with Stim.
- The random numbers are different, so the same seed gives other shots.
- `MPAD` bits do not count as qubits.
- `PauliString.after` also passes noise that acts on other qubits, `MXX`, `MYY`, `MZZ` and
  heralded noise.
- `Tableau` has no unitary matrices, and `PauliString` no iterators yet.
- Circuits that would take too much memory or time are refused with an error, see
  [Limits](../README.md#limits).
