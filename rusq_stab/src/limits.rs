//! Resource limits: a few bytes of circuit or model text can ask for terabytes of memory
//! or centuries of work. Requests past these limits are refused with an error, where Rust
//! would otherwise abort the process (and a Python interpreter with it).

use std::sync::OnceLock;

/// The deepest nesting of `REPEAT` / `repeat` blocks. Walking a circuit or a model is
/// recursive, so deeper nesting would overflow the stack.
pub const MAX_BLOCK_DEPTH: usize = 256;

/// The most steps one shot (or batch of shots) of a circuit may take, counted by
/// [`Circuit::work`](crate::Circuit::work).
pub const MAX_WORK: u64 = 1 << 32;

/// The most steps the error analyzer may take: each costs more than a simulation step.
pub const MAX_ANALYSIS_WORK: u64 = 1 << 30;

const DEFAULT_MAX_MEMORY_GIB: u64 = 4;

/// The most bytes one simulation, analysis or decoder may ask for: 4 GiB, or the
/// environment variable `RUSQ_MAX_MEMORY_GIB` (read once).
pub fn max_memory() -> u64 {
    static LIMIT: OnceLock<u64> = OnceLock::new();
    *LIMIT.get_or_init(|| {
        std::env::var("RUSQ_MAX_MEMORY_GIB")
            .ok()
            .and_then(|v| v.trim().parse::<u64>().ok())
            .unwrap_or(DEFAULT_MAX_MEMORY_GIB)
            .saturating_mul(1 << 30)
    })
}

/// Fails if `bytes` is over [`max_memory`], or if the allocator refuses that much now
/// (for example under `ulimit -v`). Call it before allocating `what`.
pub fn check_memory(bytes: u128, what: &str) -> Result<(), String> {
    if bytes > max_memory() as u128 {
        return Err(format!(
            "{what} would take {bytes} bytes of memory, more than the limit of {} \
             (set RUSQ_MAX_MEMORY_GIB to raise it)",
            max_memory()
        ));
    }
    // Reserved and freed again, never touched: this costs no memory.
    usize::try_from(bytes)
        .ok()
        .and_then(|n| Vec::<u8>::new().try_reserve_exact(n).ok())
        .ok_or_else(|| format!("{what} needs {bytes} bytes of memory, which are not available"))
}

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
