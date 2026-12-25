mod blocks;
mod device;
mod native;
mod sabre;

pub use device::{Device, ErrorRates};
pub use native::{NativeGates, TwoQubitGate, for_device};
pub use sabre::{Routed, SabreRouter};

use rusq_core::{QuantumCircuit, RusqError};
use std::collections::{BTreeSet, VecDeque};

// ─── CouplingMap ──────────────────────────────────────────────────────────

/// Describes which pairs of physical qubits can directly execute 2-qubit gates.
///
/// Edges are bidirectional: `add_edge(a, b)` makes both `(a,b)` and `(b,a)` valid.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CouplingMap {
    pub num_qubits: usize,
    adjacency: Vec<BTreeSet<usize>>,
}

impl CouplingMap {
    pub fn new(num_qubits: usize) -> Self {
        Self {
            num_qubits,
            adjacency: vec![BTreeSet::new(); num_qubits],
        }
    }

    /// # Panics
    /// If the device does not have one of the qubits.
    pub fn add_edge(&mut self, a: usize, b: usize) {
        assert!(
            a < self.num_qubits && b < self.num_qubits,
            "add_edge: qubit index out of bounds ({} or {} >= {})",
            a,
            b,
            self.num_qubits
        );
        self.adjacency[a].insert(b);
        self.adjacency[b].insert(a);
    }

    /// Returns true if a 2-qubit gate can run directly between `a` and `b`.
    pub fn is_connected(&self, a: usize, b: usize) -> bool {
        a < self.num_qubits && b < self.num_qubits && self.adjacency[a].contains(&b)
    }

    /// Sorted list of physical neighbors of `q`.
    pub fn neighbors(&self, q: usize) -> Vec<usize> {
        self.adjacency[q].iter().copied().collect()
    }

    /// BFS shortest path from `from` to `to`.
    /// Returns `None` if the graph is disconnected between the two qubits.
    pub fn shortest_path(&self, from: usize, to: usize) -> Option<Vec<usize>> {
        if from == to {
            return Some(vec![from]);
        }

        let mut visited = vec![false; self.num_qubits];
        let mut prev = vec![None::<usize>; self.num_qubits];
        let mut queue = VecDeque::new();

        visited[from] = true;
        queue.push_back(from);

        'bfs: while let Some(cur) = queue.pop_front() {
            for &nxt in &self.adjacency[cur] {
                if !visited[nxt] {
                    visited[nxt] = true;
                    prev[nxt] = Some(cur);
                    if nxt == to {
                        break 'bfs;
                    }
                    queue.push_back(nxt);
                }
            }
        }

        if !visited[to] {
            return None;
        }

        let mut path = vec![to];
        let mut cur = to;
        while let Some(p) = prev[cur] {
            path.push(p);
            cur = p;
        }
        path.reverse();
        Some(path)
    }

    // ── Common topology constructors ──────────────────────────────────────

    /// Linear chain: 0 — 1 — 2 — … — (n−1)
    pub fn linear(n: usize) -> Self {
        let mut cm = Self::new(n);
        for i in 0..n.saturating_sub(1) {
            cm.add_edge(i, i + 1);
        }
        cm
    }

    /// Ring: 0 — 1 — … — (n−1) — 0
    pub fn ring(n: usize) -> Self {
        let mut cm = Self::linear(n);
        if n > 2 {
            cm.add_edge(n - 1, 0);
        }
        cm
    }

    /// 2-D grid (rows × cols), each qubit connected to its 4 cardinal neighbors.
    pub fn grid(rows: usize, cols: usize) -> Self {
        let mut cm = Self::new(rows * cols);
        for r in 0..rows {
            for c in 0..cols {
                let i = r * cols + c;
                if c + 1 < cols {
                    cm.add_edge(i, i + 1);
                }
                if r + 1 < rows {
                    cm.add_edge(i, i + cols);
                }
            }
        }
        cm
    }

    /// Fully connected: every pair of qubits is adjacent (all-to-all).
    pub fn fully_connected(n: usize) -> Self {
        let mut cm = Self::new(n);
        for i in 0..n {
            for j in (i + 1)..n {
                cm.add_edge(i, j);
            }
        }
        cm
    }
}

// ─── TranspilerPass Trait ─────────────────────────────────────────────────

/// A single compilation step that transforms a `QuantumCircuit`.
pub trait TranspilerPass {
    fn name(&self) -> &str;
    fn run(&self, circuit: QuantumCircuit) -> Result<QuantumCircuit, RusqError>;
}

// ─── PassManager ─────────────────────────────────────────────────────────

/// Runs an ordered sequence of `TranspilerPass`es on a circuit.
#[derive(Default)]
pub struct PassManager {
    passes: Vec<Box<dyn TranspilerPass>>,
}

impl PassManager {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_pass(&mut self, pass: impl TranspilerPass + 'static) {
        self.passes.push(Box::new(pass));
    }

    /// Apply all passes in order and return the final circuit, or the first error.
    pub fn run(&self, circuit: QuantumCircuit) -> Result<QuantumCircuit, RusqError> {
        self.passes
            .iter()
            .try_fold(circuit, |qc, pass| pass.run(qc))
    }
}

/// Fails if the circuit has more qubits than the device.
fn check_size(circuit: &QuantumCircuit, device: &CouplingMap) -> Result<(), RusqError> {
    match circuit.num_qubits > device.num_qubits {
        true => Err(RusqError::TooManyQubits(
            circuit.num_qubits,
            device.num_qubits,
        )),
        false => Ok(()),
    }
}

// ─── TrivialLayout ────────────────────────────────────────────────────────

/// Assigns virtual qubit `i` to physical qubit `i` (identity mapping).
/// Validates that the circuit fits within the coupling map.
pub struct TrivialLayout {
    pub coupling_map: CouplingMap,
}

impl TranspilerPass for TrivialLayout {
    fn name(&self) -> &str {
        "TrivialLayout"
    }

    fn run(&self, circuit: QuantumCircuit) -> Result<QuantumCircuit, RusqError> {
        check_size(&circuit, &self.coupling_map)?;
        // Identity mapping — no transformation needed
        Ok(circuit)
    }
}

// ─── OptimizationPass ─────────────────────────────────────────────────────

/// Wraps `CircuitOptimizer` as a `TranspilerPass` (runs until convergence).
pub struct OptimizationPass;

impl TranspilerPass for OptimizationPass {
    fn name(&self) -> &str {
        "OptimizationPass"
    }

    fn run(&self, mut circuit: QuantumCircuit) -> Result<QuantumCircuit, RusqError> {
        rusq_core::optimization::CircuitOptimizer::optimize(&mut circuit);
        Ok(circuit)
    }
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use rusq_core::QuantumCircuit;

    // ── CouplingMap ──────────────────────────────────────────────────────

    #[test]
    fn test_linear_topology() {
        let cm = CouplingMap::linear(4);
        assert!(cm.is_connected(0, 1));
        assert!(cm.is_connected(1, 2));
        assert!(cm.is_connected(2, 3));
        assert!(!cm.is_connected(0, 2)); // not directly connected
        assert!(!cm.is_connected(0, 3));
    }

    #[test]
    fn test_ring_topology() {
        let cm = CouplingMap::ring(4);
        assert!(cm.is_connected(0, 1));
        assert!(cm.is_connected(3, 0)); // wraparound
        assert!(!cm.is_connected(0, 2));
    }

    #[test]
    fn test_grid_topology() {
        // 2×3 grid — indices: 0 1 2 / 3 4 5
        let cm = CouplingMap::grid(2, 3);
        assert!(cm.is_connected(0, 1));
        assert!(cm.is_connected(0, 3));
        assert!(!cm.is_connected(0, 4)); // diagonal not connected
        assert!(!cm.is_connected(0, 5));
    }

    #[test]
    fn test_fully_connected() {
        let cm = CouplingMap::fully_connected(4);
        for i in 0..4 {
            for j in 0..4 {
                if i != j {
                    assert!(cm.is_connected(i, j));
                }
            }
        }
    }

    #[test]
    fn test_shortest_path_linear() {
        let cm = CouplingMap::linear(5);
        let path = cm.shortest_path(0, 4).unwrap();
        assert_eq!(path, vec![0, 1, 2, 3, 4]);
    }

    #[test]
    fn test_shortest_path_adjacent() {
        let cm = CouplingMap::linear(4);
        let path = cm.shortest_path(1, 2).unwrap();
        assert_eq!(path, vec![1, 2]);
    }

    #[test]
    fn test_shortest_path_same_node() {
        let cm = CouplingMap::linear(3);
        assert_eq!(cm.shortest_path(1, 1).unwrap(), vec![1]);
    }

    #[test]
    fn test_shortest_path_disconnected() {
        let mut cm = CouplingMap::new(4);
        cm.add_edge(0, 1);
        cm.add_edge(2, 3); // two separate components
        assert!(cm.shortest_path(0, 3).is_none());
    }

    // ── TrivialLayout ────────────────────────────────────────────────────

    #[test]
    fn test_trivial_layout_passthrough() {
        let cm = CouplingMap::linear(3);
        let pass = TrivialLayout { coupling_map: cm };

        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.h(0);
        qc.cx(0, 1);

        let out = pass.run(qc.clone()).unwrap();
        assert_eq!(out.instructions.len(), qc.instructions.len());
    }

    #[test]
    fn test_trivial_layout_too_many_qubits() {
        let cm = CouplingMap::linear(2);
        let pass = TrivialLayout { coupling_map: cm };

        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 5); // more than 2 physical qubits
        assert!(matches!(pass.run(qc), Err(RusqError::TooManyQubits(5, 2))));
    }

    // ── OptimizationPass ─────────────────────────────────────────────────

    #[test]
    fn test_optimization_pass_cancels_inverse() {
        let pass = OptimizationPass;
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.h(0);
        qc.h(0); // H·H = I

        let out = pass.run(qc).unwrap();
        assert!(out.instructions.is_empty());
    }

    // ── PassManager ──────────────────────────────────────────────────────

    #[test]
    fn test_pass_manager_chains_passes() {
        let mut pm = PassManager::new();
        pm.add_pass(TrivialLayout {
            coupling_map: CouplingMap::fully_connected(4),
        });
        pm.add_pass(OptimizationPass);

        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.x(0);
        qc.x(0); // X·X cancels

        let out = pm.run(qc).unwrap();
        assert!(out.instructions.is_empty());
    }

    #[test]
    fn test_full_transpile_pipeline() {
        // Bell circuit on a 0—1—2 linear map — qubits 0 and 1 already adjacent
        let mut pm = PassManager::new();
        pm.add_pass(TrivialLayout {
            coupling_map: CouplingMap::linear(3),
        });
        pm.add_pass(SabreRouter::new(CouplingMap::linear(3)));
        pm.add_pass(OptimizationPass);

        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.h(0);
        qc.cx(0, 1);

        let out = pm.run(qc).unwrap();
        // H and CX are adjacent → no SWAPs; H·H cancellation doesn't apply here
        assert_eq!(out.instructions.len(), 2);
    }
}
