//! The gate table of the Stim circuit format.
//!
//! Every gate, its argument count and its flags match Stim's gate data
//! (`src/stim/gates/gate_data_*.cc`). `tests/golden.rs` checks this table
//! against `stim.gate_data()`.

/// How many parenthesized arguments a gate takes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ArgCount {
    Exactly(u8),
    ZeroOrOne,
    Any,
}

// Flags, same meaning and bit values as Stim's `GateFlags`.
pub const IS_UNITARY: u16 = 1 << 0;
pub const IS_NOISY: u16 = 1 << 1;
pub const ARGS_ARE_DISJOINT_PROBABILITIES: u16 = 1 << 2;
pub const PRODUCES_RESULTS: u16 = 1 << 3;
pub const IS_NOT_FUSABLE: u16 = 1 << 4;
pub const IS_BLOCK: u16 = 1 << 5;
pub const TARGETS_PAIRS: u16 = 1 << 6;
pub const TARGETS_PAULI_STRING: u16 = 1 << 7;
pub const ONLY_TARGETS_MEASUREMENT_RECORD: u16 = 1 << 8;
pub const CAN_TARGET_BITS: u16 = 1 << 9;
pub const TAKES_NO_TARGETS: u16 = 1 << 10;
pub const ARGS_ARE_UNSIGNED_INTEGERS: u16 = 1 << 11;
pub const TARGETS_COMBINERS: u16 = 1 << 12;
pub const IS_RESET: u16 = 1 << 13;
pub const HAS_NO_EFFECT_ON_QUBITS: u16 = 1 << 14;
pub const IS_SINGLE_QUBIT_GATE: u16 = 1 << 15;

pub struct GateInfo {
    pub name: &'static str,
    pub args: ArgCount,
    pub flags: u16,
}

use ArgCount::{Any, Exactly, ZeroOrOne};

const SQ_UNITARY: u16 = IS_SINGLE_QUBIT_GATE | IS_UNITARY;
const PAIR_UNITARY: u16 = IS_UNITARY | TARGETS_PAIRS;
const PAIR_CONTROL: u16 = IS_UNITARY | TARGETS_PAIRS | CAN_TARGET_BITS;
const SQ_MEASURE: u16 =
    IS_SINGLE_QUBIT_GATE | PRODUCES_RESULTS | IS_NOISY | ARGS_ARE_DISJOINT_PROBABILITIES;
const SQ_NOISE: u16 = IS_SINGLE_QUBIT_GATE | IS_NOISY | ARGS_ARE_DISJOINT_PROBABILITIES;
const PAIR_NOISE: u16 = IS_NOISY | ARGS_ARE_DISJOINT_PROBABILITIES | TARGETS_PAIRS;
const PAIR_MEASURE: u16 =
    TARGETS_PAIRS | PRODUCES_RESULTS | IS_NOISY | ARGS_ARE_DISJOINT_PROBABILITIES;

/// Declares the `Gate` enum and its table together, so they can't drift apart.
macro_rules! gate_table {
    ($($variant:ident = $name:literal, $args:expr, $flags:expr;)*) => {
        /// A gate of the Stim circuit format.
        #[repr(u8)]
        #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
        pub enum Gate { $($variant),* }

        static TABLE: &[GateInfo] = &[$(GateInfo { name: $name, args: $args, flags: $flags }),*];

        /// Every gate, in declaration order.
        pub const ALL_GATES: &[Gate] = &[$(Gate::$variant),*];
    };
}

gate_table! {
    // Annotations and blocks.
    Detector = "DETECTOR", Any, ONLY_TARGETS_MEASUREMENT_RECORD | IS_NOT_FUSABLE | HAS_NO_EFFECT_ON_QUBITS;
    ObservableInclude = "OBSERVABLE_INCLUDE", Exactly(1),
        ONLY_TARGETS_MEASUREMENT_RECORD | TARGETS_PAULI_STRING | IS_NOT_FUSABLE | ARGS_ARE_UNSIGNED_INTEGERS | HAS_NO_EFFECT_ON_QUBITS;
    Tick = "TICK", Exactly(0), IS_NOT_FUSABLE | TAKES_NO_TARGETS | HAS_NO_EFFECT_ON_QUBITS;
    QubitCoords = "QUBIT_COORDS", Any, IS_NOT_FUSABLE | HAS_NO_EFFECT_ON_QUBITS;
    ShiftCoords = "SHIFT_COORDS", Any, IS_NOT_FUSABLE | TAKES_NO_TARGETS | HAS_NO_EFFECT_ON_QUBITS;
    Mpad = "MPAD", ZeroOrOne, PRODUCES_RESULTS | ARGS_ARE_DISJOINT_PROBABILITIES;
    Repeat = "REPEAT", Exactly(0), IS_BLOCK | IS_NOT_FUSABLE;

    // Collapsing gates.
    Mx = "MX", ZeroOrOne, SQ_MEASURE;
    My = "MY", ZeroOrOne, SQ_MEASURE;
    M = "M", ZeroOrOne, SQ_MEASURE;
    Mrx = "MRX", ZeroOrOne, SQ_MEASURE | IS_RESET;
    Mry = "MRY", ZeroOrOne, SQ_MEASURE | IS_RESET;
    Mr = "MR", ZeroOrOne, SQ_MEASURE | IS_RESET;
    Rx = "RX", Exactly(0), IS_SINGLE_QUBIT_GATE | IS_RESET;
    Ry = "RY", Exactly(0), IS_SINGLE_QUBIT_GATE | IS_RESET;
    R = "R", Exactly(0), IS_SINGLE_QUBIT_GATE | IS_RESET;

    // Controlled gates.
    Xcx = "XCX", Exactly(0), PAIR_UNITARY;
    Xcy = "XCY", Exactly(0), PAIR_UNITARY;
    Xcz = "XCZ", Exactly(0), PAIR_CONTROL;
    Ycx = "YCX", Exactly(0), PAIR_UNITARY;
    Ycy = "YCY", Exactly(0), PAIR_UNITARY;
    Ycz = "YCZ", Exactly(0), PAIR_CONTROL;
    Cx = "CX", Exactly(0), PAIR_CONTROL;
    Cy = "CY", Exactly(0), PAIR_CONTROL;
    Cz = "CZ", Exactly(0), PAIR_CONTROL;

    // Hadamard-like gates.
    H = "H", Exactly(0), SQ_UNITARY;
    HXy = "H_XY", Exactly(0), SQ_UNITARY;
    HYz = "H_YZ", Exactly(0), SQ_UNITARY;
    HNxy = "H_NXY", Exactly(0), SQ_UNITARY;
    HNxz = "H_NXZ", Exactly(0), SQ_UNITARY;
    HNyz = "H_NYZ", Exactly(0), SQ_UNITARY;

    // Heralded noise.
    HeraldedErase = "HERALDED_ERASE", Exactly(1), SQ_NOISE | PRODUCES_RESULTS;
    HeraldedPauliChannel1 = "HERALDED_PAULI_CHANNEL_1", Exactly(4), SQ_NOISE | PRODUCES_RESULTS;

    // Noise channels.
    Depolarize1 = "DEPOLARIZE1", Exactly(1), SQ_NOISE;
    Depolarize2 = "DEPOLARIZE2", Exactly(1), PAIR_NOISE;
    IError = "I_ERROR", Any, SQ_NOISE;
    IiError = "II_ERROR", Any, PAIR_NOISE;
    XError = "X_ERROR", Exactly(1), SQ_NOISE;
    YError = "Y_ERROR", Exactly(1), SQ_NOISE;
    ZError = "Z_ERROR", Exactly(1), SQ_NOISE;
    PauliChannel1 = "PAULI_CHANNEL_1", Exactly(3), SQ_NOISE;
    PauliChannel2 = "PAULI_CHANNEL_2", Exactly(15), PAIR_NOISE;
    CorrelatedError = "E", Exactly(1), IS_NOISY | ARGS_ARE_DISJOINT_PROBABILITIES | TARGETS_PAULI_STRING | IS_NOT_FUSABLE;
    ElseCorrelatedError = "ELSE_CORRELATED_ERROR", Exactly(1),
        IS_NOISY | ARGS_ARE_DISJOINT_PROBABILITIES | TARGETS_PAULI_STRING | IS_NOT_FUSABLE;

    // Pair measurements.
    Mxx = "MXX", ZeroOrOne, PAIR_MEASURE;
    Myy = "MYY", ZeroOrOne, PAIR_MEASURE;
    Mzz = "MZZ", ZeroOrOne, PAIR_MEASURE;

    // Paulis.
    I = "I", Exactly(0), SQ_UNITARY;
    X = "X", Exactly(0), SQ_UNITARY;
    Y = "Y", Exactly(0), SQ_UNITARY;
    Z = "Z", Exactly(0), SQ_UNITARY;

    // Pauli products.
    Mpp = "MPP", ZeroOrOne,
        PRODUCES_RESULTS | IS_NOISY | TARGETS_PAULI_STRING | TARGETS_COMBINERS | ARGS_ARE_DISJOINT_PROBABILITIES;
    Spp = "SPP", Exactly(0), TARGETS_PAULI_STRING | TARGETS_COMBINERS | IS_UNITARY;
    SppDag = "SPP_DAG", Exactly(0), TARGETS_PAULI_STRING | TARGETS_COMBINERS | IS_UNITARY;

    // Period 3 and 4 gates.
    CXyz = "C_XYZ", Exactly(0), SQ_UNITARY;
    CNxyz = "C_NXYZ", Exactly(0), SQ_UNITARY;
    CXnyz = "C_XNYZ", Exactly(0), SQ_UNITARY;
    CXynz = "C_XYNZ", Exactly(0), SQ_UNITARY;
    CZyx = "C_ZYX", Exactly(0), SQ_UNITARY;
    CZynx = "C_ZYNX", Exactly(0), SQ_UNITARY;
    CZnyx = "C_ZNYX", Exactly(0), SQ_UNITARY;
    CNzyx = "C_NZYX", Exactly(0), SQ_UNITARY;
    SqrtX = "SQRT_X", Exactly(0), SQ_UNITARY;
    SqrtXDag = "SQRT_X_DAG", Exactly(0), SQ_UNITARY;
    SqrtY = "SQRT_Y", Exactly(0), SQ_UNITARY;
    SqrtYDag = "SQRT_Y_DAG", Exactly(0), SQ_UNITARY;
    S = "S", Exactly(0), SQ_UNITARY;
    SDag = "S_DAG", Exactly(0), SQ_UNITARY;

    // Two-qubit Pauli-product rotations.
    Ii = "II", Exactly(0), PAIR_UNITARY;
    SqrtXx = "SQRT_XX", Exactly(0), PAIR_UNITARY;
    SqrtXxDag = "SQRT_XX_DAG", Exactly(0), PAIR_UNITARY;
    SqrtYy = "SQRT_YY", Exactly(0), PAIR_UNITARY;
    SqrtYyDag = "SQRT_YY_DAG", Exactly(0), PAIR_UNITARY;
    SqrtZz = "SQRT_ZZ", Exactly(0), PAIR_UNITARY;
    SqrtZzDag = "SQRT_ZZ_DAG", Exactly(0), PAIR_UNITARY;

    // Swaps.
    Swap = "SWAP", Exactly(0), PAIR_UNITARY;
    Iswap = "ISWAP", Exactly(0), PAIR_UNITARY;
    IswapDag = "ISWAP_DAG", Exactly(0), PAIR_UNITARY;
    Cxswap = "CXSWAP", Exactly(0), PAIR_UNITARY;
    Swapcx = "SWAPCX", Exactly(0), PAIR_UNITARY;
    Czswap = "CZSWAP", Exactly(0), PAIR_UNITARY;
}

/// Alternative names accepted by the parser (`gates.cc`, `add_gate_alias`).
pub const ALIASES: &[(&str, Gate)] = &[
    ("MZ", Gate::M),
    ("MRZ", Gate::Mr),
    ("RZ", Gate::R),
    ("ZCX", Gate::Cx),
    ("CNOT", Gate::Cx),
    ("ZCY", Gate::Cy),
    ("ZCZ", Gate::Cz),
    ("H_XZ", Gate::H),
    ("CORRELATED_ERROR", Gate::CorrelatedError),
    ("SQRT_Z", Gate::S),
    ("SQRT_Z_DAG", Gate::SDag),
    ("SWAPCZ", Gate::Czswap),
];

impl Gate {
    pub fn info(self) -> &'static GateInfo {
        &TABLE[self as usize]
    }

    pub fn name(self) -> &'static str {
        self.info().name
    }

    pub fn has(self, flag: u16) -> bool {
        self.info().flags & flag != 0
    }

    /// Looks up a gate by name or alias, ignoring ASCII case like Stim does.
    pub fn from_name(name: &str) -> Option<Gate> {
        ALL_GATES
            .iter()
            .copied()
            .find(|g| g.name().eq_ignore_ascii_case(name))
            .or_else(|| {
                ALIASES
                    .iter()
                    .find(|(alias, _)| alias.eq_ignore_ascii_case(name))
                    .map(|&(_, g)| g)
            })
    }
}

/// Images of the Pauli generators under conjugation by a unitary gate:
/// `[X0, Z0]` for one-qubit gates and `[X0, Z0, X1, Z1]` for two-qubit gates.
/// Strings list qubit 0 first; `_` is identity. Checked against Stim's tableaus
/// and Qiskit's `Clifford` in `tests/frame.rs`.
pub fn tableau(gate: Gate) -> Option<&'static [&'static str]> {
    use Gate::*;
    Some(match gate {
        I => &["+X", "+Z"],
        X => &["+X", "-Z"],
        Y => &["-X", "-Z"],
        Z => &["-X", "+Z"],
        H => &["+Z", "+X"],
        HXy => &["+Y", "-Z"],
        HYz => &["-X", "+Y"],
        HNxy => &["-Y", "-Z"],
        HNxz => &["-Z", "-X"],
        HNyz => &["-X", "-Y"],
        CXyz => &["+Y", "+X"],
        CNxyz => &["-Y", "-X"],
        CXnyz => &["-Y", "+X"],
        CXynz => &["+Y", "-X"],
        CZyx => &["+Z", "+Y"],
        CZynx => &["-Z", "+Y"],
        CZnyx => &["+Z", "-Y"],
        CNzyx => &["-Z", "-Y"],
        SqrtX => &["+X", "-Y"],
        SqrtXDag => &["+X", "+Y"],
        SqrtY => &["-Z", "+X"],
        SqrtYDag => &["+Z", "-X"],
        S => &["+Y", "+Z"],
        SDag => &["-Y", "+Z"],
        Cx => &["+XX", "+Z_", "+_X", "+ZZ"],
        Cy => &["+XY", "+Z_", "+ZX", "+ZZ"],
        Cz => &["+XZ", "+Z_", "+ZX", "+_Z"],
        Xcx => &["+X_", "+ZX", "+_X", "+XZ"],
        Xcy => &["+X_", "+ZY", "+XX", "+XZ"],
        Xcz => &["+X_", "+ZZ", "+XX", "+_Z"],
        Ycx => &["+XX", "+ZX", "+_X", "+YZ"],
        Ycy => &["+XY", "+ZY", "+YX", "+YZ"],
        Ycz => &["+XZ", "+ZZ", "+YX", "+_Z"],
        Ii => &["+X_", "+Z_", "+_X", "+_Z"],
        SqrtXx => &["+X_", "-YX", "+_X", "-XY"],
        SqrtXxDag => &["+X_", "+YX", "+_X", "+XY"],
        SqrtYy => &["-ZY", "+XY", "-YZ", "+YX"],
        SqrtYyDag => &["+ZY", "-XY", "+YZ", "-YX"],
        SqrtZz => &["+YZ", "+Z_", "+ZY", "+_Z"],
        SqrtZzDag => &["-YZ", "+Z_", "-ZY", "+_Z"],
        Swap => &["+_X", "+_Z", "+X_", "+Z_"],
        Iswap => &["+ZY", "+_Z", "+YZ", "+Z_"],
        IswapDag => &["-ZY", "+_Z", "-YZ", "+Z_"],
        Cxswap => &["+XX", "+_Z", "+X_", "+ZZ"],
        Swapcx => &["+_X", "+ZZ", "+XX", "+Z_"],
        Czswap => &["+ZX", "+_Z", "+XZ", "+Z_"],
        _ => return None,
    })
}

/// The sign-free action of a unitary gate on Pauli frames, as a binary matrix.
///
/// Inputs and outputs are ordered `[x0, z0, x1, z1]`. Output `j` is the XOR of the
/// inputs whose bit is set in `rows[j]`. Derived from [`tableau`].
pub fn frame_matrix(gate: Gate) -> Option<[u8; 4]> {
    let images = tableau(gate)?;
    let mut rows = [0u8; 4];
    for (input, image) in images.iter().enumerate() {
        for (q, p) in image.bytes().skip(1).enumerate() {
            if matches!(p, b'X' | b'Y') {
                rows[2 * q] |= 1 << input;
            }
            if matches!(p, b'Z' | b'Y') {
                rows[2 * q + 1] |= 1 << input;
            }
        }
    }
    Some(rows)
}
