//! Resource limits: a few bytes of circuit or model text can ask for terabytes of memory
//! or centuries of work. Requests past these limits are refused with an error, where Rust
//! would otherwise abort the process (and a Python interpreter with it).

pub use rusq_core::limits::{check_memory, max_memory};

/// The deepest nesting of `REPEAT` / `repeat` blocks. Walking a circuit or a model is
/// recursive, so deeper nesting would overflow the stack.
pub const MAX_BLOCK_DEPTH: usize = 256;

/// The most steps one shot (or batch of shots) of a circuit may take, counted by
/// [`Circuit::work`](crate::Circuit::work).
pub const MAX_WORK: u64 = 1 << 32;

/// The most steps the error analyzer may take: each costs more than a simulation step.
pub const MAX_ANALYSIS_WORK: u64 = 1 << 30;

/// Fails if `work` steps are more than `max`.
pub(crate) fn check_work(work: u128, max: u64) -> Result<(), String> {
    if work > max as u128 {
        return Err(format!(
            "the circuit takes {work} steps with its REPEAT blocks unrolled, more than the \
             {max} supported"
        ));
    }
    Ok(())
}
