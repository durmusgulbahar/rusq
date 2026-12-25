/// Central error type of the Rusq SDK.
#[derive(thiserror::Error, Debug)]
pub enum RusqError {
    #[error("Qubit index {0} out of bounds (circuit has {1} qubits)")]
    QubitOutOfBounds(usize, usize),

    #[error("Classical bit index {0} out of bounds (circuit has {1} bits)")]
    BitOutOfBounds(usize, usize),

    #[error("Qubit {0} is used more than once in a single gate")]
    DuplicateQubit(usize),

    #[error("Register '{0}' not found")]
    RegisterNotFound(String),

    #[error("Gate not supported by this backend: {0}")]
    UnsupportedGate(String),

    #[error("Circuit composition failed: qubit count mismatch ({0} vs {1})")]
    CompositionMismatch(usize, usize),

    #[error("Invalid noise probability {0}: must be in [0.0, 1.0]")]
    InvalidProbability(f64),

    #[error("Invalid angle {0}: must be a finite number")]
    InvalidAngle(f64),

    #[error("'{0}' is not a unitary gate")]
    NotUnitary(String),

    #[error("Unbound parameter '{0}': call circuit.bind() before simulation")]
    UnboundParameter(String),

    /// More memory than [`limits::max_memory`](crate::limits::max_memory).
    #[error("{0}")]
    TooLarge(String),

    #[error("The circuit needs {0} qubits, the device has {1}")]
    TooManyQubits(usize, usize),

    #[error("Qubits {0} and {1} of the device are not connected, not even through others")]
    NotConnected(usize, usize),

    /// Where the qubits of a circuit start on a device.
    #[error("Layout: {0}")]
    InvalidLayout(String),

    /// From reading or writing OpenQASM; when reading, it names the line.
    #[error("OpenQASM: {0}")]
    OpenQasm(String),
}
