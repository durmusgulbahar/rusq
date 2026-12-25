//! The limit on memory: a circuit of one line can ask for terabytes. Requests past the limit
//! are refused with an error, where Rust would otherwise abort the process.

use std::sync::OnceLock;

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
