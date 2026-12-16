**Project Report: Rusq (Rust-based Quantum SDK)**
**Date:** December 17, 2025
**Status:** Phase 1 Complete / Phase 2 (Simulation) In Progress

---

## 1. Executive Summary

This report summarizes the development of  **Rusq** , a high-performance, Rust-native Quantum SDK. The project was initiated to address the performance bottlenecks inherent in Python-based SDKs (like Qiskit) regarding large-scale Quantum Error Correction (QEC) simulations.

We have successfully established an  **LLVM-style Compiler Architecture** , decoupling the internal logic from the output format. The system is currently capable of constructing dynamic quantum circuits, optimizing them, and transpiling them into valid **OpenQASM 3.0** code. A preliminary statevector simulator has also been initialized.

---

## 2. Technical Architecture

We moved away from a monolithic structure to a modular **Cargo Workspace** design to ensure sustainability and future-proofing.

### The "Hourglass" Design Pattern

* **Frontend (User API):** A Builder Pattern API allowing users to write high-level Rust code (`qc.h(0)`, `qc.if_true(...)`).
* **Middle-end (IR - Intermediate Representation):** The core of Rusq. A pure mathematical representation of the circuit (`Gate` Enum, `QuantumCircuit` Struct). It is agnostic to the output format.
* **Backend (Code Generation):** A Trait-based system (`QuantumBackend`) that translates IR into specific languages. Currently implements `OpenQasm3Generator`.

---

## 3. Implementation Status

### A. Core Logic (`rusq_core`)

* **Type Safety:** Implemented `VirtualQubit` and `VirtualBit` wrapper types to prevent integer confusion errors.
* **Instruction Set:** defined a comprehensive `Gate` Enum supporting:
  * Single Qubit: `H`, `X`, `Y`, `Z`.
  * Phase Gates: `S`, `Sdg`, `T`, `Tdg`.
  * Multi-Qubit: `CX`, `CZ`, `SWAP`, `CCX` (Toffoli).
  * Parametric: `RX`, `RY`, `RZ`.
  * **Control Flow (Critical for Thesis):** Recursive `If` blocks for dynamic circuits.
* **Symbol Table:** Implemented `Register` logic to map named logical registers (`data`, `ancilla`) to physical qubit indices.
* **Optimization:** Implemented a "Peep-hole Optimizer" loop that detects and removes redundant self-inverse gates (e.g., adjacent `X-X` or `H-H`).

### B. The Backend (`rusq_qasm`)

* **Standard Compliance:** Fully compliant with  **OpenQASM 3.0** .
* **Features:**
  * Generates `qubit[N]` and `bit[N]` array declarations.
  * Resolves register names (e.g., converts index `2` to `ancilla[0]`).
  * Handles indentation for nested `if` blocks.
  * Includes `stdgates.inc`.

### C. The Frontend / CLI (`rusq_cli`)

* **Builder API:** Syntax sugar methods (`qc.h()`, `qc.measure()`) implemented.
* **Modularity:** Implemented `.compose()` to allow stacking sub-circuits (e.g., Oracle + Diffuser for Grover's Algorithm).
* **Validation:** successfully tested with:
  * Bell States.
  * QEC Syndrome Measurement (Data/Ancilla parity check).
  * Grover's Search Algorithm.

### D. The Simulator (`rusq_sim`)

* **Status:** Initialized.
* **Logic:** Implemented a basic `StatevectorSimulator` using `ndarray` and `num-complex`.
* **Current Capability:** Can simulate the `X` (Bit-flip) gate using optimized bitwise operations (no matrix multiplication yet).
* **Output:** Returns probability amplitudes (e.g., `|11> : 1.00+0.00i`).

---

## 4. Code Structure (Directory Tree)

The project follows a clean separation of concerns:

**Plaintext**

```
rusq/
├── Cargo.toml          (Workspace Root)
├── rusq_core/          (The Logic Engine)
│   ├── src/lib.rs      (IR Definitions)
│   └── src/optimization.rs (Compiler Passes)
├── rusq_qasm/          (The Transpiler)
│   └── src/lib.rs      (QASM 3.0 Generator)
├── rusq_sim/           (The Simulator - In Progress)
│   └── src/lib.rs      (Statevector Engine)
└── rusq_cli/           (User Interface)
    └── src/main.rs     (Integration Tests & Demos)
```

---

## 5. Quality Assurance

* **Documentation:** All public structs and methods in `rusq_core` are documented with English docstrings (compatible with `cargo doc`).
* **Unit Testing:** Written strict unit tests for the `CircuitOptimizer` to prove mathematical convergence of gate cancellation.
* **Integration Testing:** Verified end-to-end workflows via the CLI, producing valid QASM output.

---

## 6. Project Roadmap & Next Steps

We are currently transitioning from **Compiler Construction** to  **Physics Simulation** .

* **Immediate Next Step:** Implement Linear Algebra logic (Tensor Products) in `rusq_sim` to support Superposition (`H`) and Entanglement (`CX`).
* **Short Term:** Add Noise Models (Pauli Channel) to the simulator to enable QEC Threshold experiments for the Master's Thesis.
* **Long Term:** Expand the backend to support other hardware providers (Rigetti, IonQ) and optimize the simulator for GPU (via CUDA).

**Conclusion:**
Rusq has evolved from a concept into a working, architecturally sound SDK prototype. It solves the "Python bottleneck" by offering compile-time safety and modular backend generation, specifically tailored for the dynamic needs of Quantum Error Correction.
