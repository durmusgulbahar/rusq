mod native;

pub use native::{NativeGates, TwoQubitGate, for_device};

use rusq_core::{Gate, ParameterExpr, QuantumCircuit, Register, RusqError, VirtualQubit};
use std::collections::{BTreeSet, VecDeque};
use std::convert::Infallible;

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

// ─── BasicSwapRouter ─────────────────────────────────────────────────────

/// Inserts `SWAP` gates so every 2-qubit gate runs on adjacent physical qubits.
///
/// Algorithm:
/// - Keeps a live layout (virtual → physical) that changes as routing SWAPs are inserted.
/// - For each 2-qubit gate whose qubits are not adjacent, moves the first qubit
///   along the shortest path, one SWAP per hop, until it sits next to the second.
/// - Inside an `if` body the routing SWAPs are undone at the end of the body, so the
///   layout after the `if` is the same whether or not the body ran.
///
/// The output is a physical circuit: one register `q` with one qubit per
/// coupling-map node, and measurements remapped to wherever each qubit ended up.
///
/// Gates on three or more qubits (`CCX`, `cswap`, …) are an error: translate them into gates
/// on two qubits first, with [`NativeGates`]. ([`for_device`] does all of it.)
pub struct BasicSwapRouter {
    pub coupling_map: CouplingMap,
}

impl TranspilerPass for BasicSwapRouter {
    fn name(&self) -> &str {
        "BasicSwapRouter"
    }

    fn run(&self, circuit: QuantumCircuit) -> Result<QuantumCircuit, RusqError> {
        circuit.validate()?;
        check_size(&circuit, &self.coupling_map)?;
        let n = self.coupling_map.num_qubits;

        let mut layout = Layout {
            v_to_p: (0..n).collect(),
            p_to_v: (0..n).collect(),
        };
        let mut routed = Vec::new();
        for gate in &circuit.instructions {
            self.route_gate(gate, &mut layout, &mut routed)?;
        }

        let mut result = circuit;
        result.instructions = routed;
        result.num_qubits = n;
        result.registers = vec![Register {
            name: "q".into(),
            size: n,
            offset: 0,
        }];
        Ok(result)
    }
}

/// Where each virtual qubit currently lives on the hardware, and vice versa.
struct Layout {
    v_to_p: Vec<usize>,
    p_to_v: Vec<usize>,
}

impl Layout {
    /// Record that the states on physical qubits `a` and `b` were swapped.
    fn swap_physical(&mut self, a: usize, b: usize) {
        let (va, vb) = (self.p_to_v[a], self.p_to_v[b]);
        self.p_to_v.swap(a, b);
        self.v_to_p[va] = b;
        self.v_to_p[vb] = a;
    }
}

impl BasicSwapRouter {
    /// Append the routed form of `gate` to `out`.
    /// Returns the routing SWAPs it inserted (physical pairs), in order.
    fn route_gate(
        &self,
        gate: &Gate,
        layout: &mut Layout,
        out: &mut Vec<Gate>,
    ) -> Result<Vec<(usize, usize)>, RusqError> {
        match gate {
            Gate::If {
                condition,
                then_branch,
            } => {
                let mut body = Vec::new();
                let mut inserted = Vec::new();
                for g in then_branch {
                    inserted.extend(self.route_gate(g, layout, &mut body)?);
                }
                // Undo the body's routing SWAPs so both branches end in the same layout
                for &(a, b) in inserted.iter().rev() {
                    body.push(Gate::SWAP(VirtualQubit(a), VirtualQubit(b)));
                    layout.swap_physical(a, b);
                }
                out.push(Gate::If {
                    condition: *condition,
                    then_branch: body,
                });
                Ok(Vec::new())
            }
            _ => {
                let swaps = match gate.qubits().as_slice() {
                    &[a, b] if gate.is_unitary() => self.make_adjacent(a, b, layout, out)?,
                    [_, _, _, ..] if gate.is_unitary() => {
                        let name = gate.name();
                        return Err(RusqError::UnsupportedGate(format!(
                            "{name} (route after NativeGates)"
                        )));
                    }
                    _ => Vec::new(),
                };
                let to_physical = |q: VirtualQubit| VirtualQubit(layout.v_to_p[q.0]);
                let same = |e: &ParameterExpr| Ok::<_, Infallible>(e.clone());
                let Ok(gate) = gate.map(&to_physical, &same);
                out.push(gate);
                Ok(swaps)
            }
        }
    }

    /// Move virtual qubit `va` next to `vb`, emitting SWAPs. Returns the SWAPs made.
    fn make_adjacent(
        &self,
        va: usize,
        vb: usize,
        layout: &mut Layout,
        out: &mut Vec<Gate>,
    ) -> Result<Vec<(usize, usize)>, RusqError> {
        let (pa, pb) = (layout.v_to_p[va], layout.v_to_p[vb]);
        if self.coupling_map.is_connected(pa, pb) {
            return Ok(Vec::new());
        }
        let path = self.coupling_map.shortest_path(pa, pb);
        let path = path.ok_or(RusqError::NotConnected(pa, pb))?;

        // path = [pa, …, pb]; walk pa forward until it is one hop from pb
        let mut swaps = Vec::new();
        for hop in path.windows(2).take(path.len() - 2) {
            let (cur, nxt) = (hop[0], hop[1]);
            out.push(Gate::SWAP(VirtualQubit(cur), VirtualQubit(nxt)));
            layout.swap_physical(cur, nxt);
            swaps.push((cur, nxt));
        }
        Ok(swaps)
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

    // ── BasicSwapRouter ──────────────────────────────────────────────────

    #[test]
    fn test_router_adjacent_no_swaps() {
        // 0—1—2 linear; CX(0,1) is already adjacent → no SWAPs needed
        let cm = CouplingMap::linear(3);
        let router = BasicSwapRouter { coupling_map: cm };

        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.cx(0, 1);

        let out = router.run(qc).unwrap();
        assert_eq!(out.instructions.len(), 1);
        assert!(matches!(out.instructions[0], Gate::CX(_, _)));
    }

    #[test]
    fn test_router_inserts_swaps_for_non_adjacent() {
        // 0—1—2—3 linear; CX(0,3) requires SWAPs
        let cm = CouplingMap::linear(4);
        let router = BasicSwapRouter { coupling_map: cm };

        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 4);
        qc.cx(0, 3);

        let out = router.run(qc).unwrap();
        // Expect 2 SWAPs + 1 CX = 3 gates
        assert_eq!(out.instructions.len(), 3);
        let swap_count = out
            .instructions
            .iter()
            .filter(|g| matches!(g, Gate::SWAP(_, _)))
            .count();
        assert_eq!(swap_count, 2);
        assert!(matches!(out.instructions[2], Gate::CX(_, _)));
    }

    #[test]
    fn test_router_single_qubit_remapped() {
        // After one SWAP, subsequent single-qubit gates must use updated layout
        let cm = CouplingMap::linear(3);
        let router = BasicSwapRouter { coupling_map: cm };

        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.cx(0, 2); // non-adjacent on 0—1—2 → inserts SWAP(0,1), then CX(1,2)
        qc.h(0); // virtual qubit 0 is now at physical 1

        let out = router.run(qc).unwrap();
        // SWAP(0,1) + CX(1,2) + H(1)  [virtual 0 moved to physical 1]
        assert_eq!(out.instructions.len(), 3);
        assert!(matches!(&out.instructions[2], Gate::H(q) if q.0 == 1));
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
        pm.add_pass(BasicSwapRouter {
            coupling_map: CouplingMap::linear(3),
        });
        pm.add_pass(OptimizationPass);

        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.h(0);
        qc.cx(0, 1);

        let out = pm.run(qc).unwrap();
        // H and CX are adjacent → no SWAPs; H·H cancellation doesn't apply here
        assert_eq!(out.instructions.len(), 2);
    }

    /// Gates of all kinds on qubits that are far apart, on a line: the same state after
    /// the final permutation, and every two-qubit gate on neighbors.
    #[test]
    fn test_router_routes_every_two_qubit_gate() {
        use rusq_sim::StatevectorSimulator;
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 4);
        qc.add_classical_register("c", 1);
        for q in 0..4 {
            qc.u(q, 0.4 + 0.3 * q as f64, 1.1 * q as f64, 0.2);
        }
        qc.crx(0, 3, 0.7);
        qc.rzz(3, 0, 0.5);
        qc.cu(2, 0, 0.1, 0.2, 0.3);
        qc.ecr(1, 3);
        qc.rxx(0, 2, 1.7);
        qc.csx(3, 1);
        qc.ch(0, 3);
        qc.p(2, 0.3);
        qc.cp(1, 0, 0.9);

        let coupling = CouplingMap::linear(4);
        let mut routed = BasicSwapRouter {
            coupling_map: CouplingMap::linear(4),
        }
        .run(qc.clone())
        .unwrap();
        let two = |g: &&Gate| g.qubits().len() == 2;
        for g in routed.instructions.iter().filter(two) {
            let on = g.qubits();
            assert!(coupling.is_connected(on[0], on[1]), "{g:?}");
        }
        // Undo the swaps of the router, the last one first.
        let swaps = routed.instructions.iter();
        let swaps: Vec<Gate> = swaps.filter(|g| g.name() == "swap").cloned().collect();
        assert!(!swaps.is_empty());
        routed.instructions.extend(swaps.into_iter().rev());
        let a = StatevectorSimulator.run_statevector(&qc).unwrap();
        let b = StatevectorSimulator.run_statevector(&routed).unwrap();
        assert!(a.iter().zip(&b).all(|(a, b)| (a - b).norm() < 1e-12));
    }

    #[test]
    fn test_router_keeps_parameters_and_refuses_larger_gates() {
        let theta = rusq_core::Parameter::new("theta");
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.barrier_qubits(vec![0, 2]);
        qc.rzz(0, 2, theta.clone() * 2.0);
        let routed = BasicSwapRouter {
            coupling_map: CouplingMap::linear(3),
        }
        .run(qc)
        .unwrap();
        let names: Vec<String> = routed.instructions.iter().map(|g| g.name()).collect();
        assert_eq!(names, ["barrier", "swap", "rzz"]);
        assert_eq!(routed.parameters(), [theta]);

        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.cswap(0, 1, 2);
        let router = BasicSwapRouter {
            coupling_map: CouplingMap::linear(3),
        };
        let error = router.run(qc).unwrap_err();
        assert!(matches!(error, RusqError::UnsupportedGate(_)), "{error}");
    }
}
