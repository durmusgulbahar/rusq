use rusq_core::{Gate, QuantumCircuit, Register, VirtualBit, VirtualQubit};
use std::collections::{HashSet, VecDeque};

// ─── CouplingMap ──────────────────────────────────────────────────────────

/// Describes which pairs of physical qubits can directly execute 2-qubit gates.
///
/// Edges are bidirectional: `add_edge(a, b)` makes both `(a,b)` and `(b,a)` valid.
pub struct CouplingMap {
    pub num_qubits: usize,
    adjacency: Vec<HashSet<usize>>,
}

impl CouplingMap {
    pub fn new(num_qubits: usize) -> Self {
        Self {
            num_qubits,
            adjacency: vec![HashSet::new(); num_qubits],
        }
    }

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
        let mut ns: Vec<usize> = self.adjacency[q].iter().copied().collect();
        ns.sort();
        ns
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
    fn run(&self, circuit: QuantumCircuit) -> QuantumCircuit;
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

    /// Apply all passes in order and return the final circuit.
    pub fn run(&self, circuit: QuantumCircuit) -> QuantumCircuit {
        self.passes.iter().fold(circuit, |qc, pass| pass.run(qc))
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

    fn run(&self, circuit: QuantumCircuit) -> QuantumCircuit {
        assert!(
            circuit.num_qubits <= self.coupling_map.num_qubits,
            "TrivialLayout: circuit needs {} qubits, coupling map only has {}",
            circuit.num_qubits,
            self.coupling_map.num_qubits,
        );
        // Identity mapping — no transformation needed
        circuit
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
/// Limitation: `CCX` (Toffoli) is remapped but not routed — decompose it first
/// if the hardware lacks a native 3-qubit interaction.
pub struct BasicSwapRouter {
    pub coupling_map: CouplingMap,
}

impl TranspilerPass for BasicSwapRouter {
    fn name(&self) -> &str {
        "BasicSwapRouter"
    }

    fn run(&self, circuit: QuantumCircuit) -> QuantumCircuit {
        if let Err(e) = circuit.validate() {
            panic!("BasicSwapRouter: invalid circuit: {e}");
        }
        let n = self.coupling_map.num_qubits;
        assert!(
            circuit.num_qubits <= n,
            "BasicSwapRouter: circuit needs {} qubits, coupling map only has {}",
            circuit.num_qubits,
            n
        );

        let mut layout = Layout {
            v_to_p: (0..n).collect(),
            p_to_v: (0..n).collect(),
        };
        let mut routed = Vec::new();
        for gate in &circuit.instructions {
            self.route_gate(gate, &mut layout, &mut routed);
        }

        let mut result = circuit;
        result.instructions = routed;
        result.num_qubits = n;
        result.registers = vec![Register {
            name: "q".into(),
            size: n,
            offset: 0,
        }];
        result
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
    ) -> Vec<(usize, usize)> {
        let pq = |layout: &Layout, v: &VirtualQubit| VirtualQubit(layout.v_to_p[v.0]);
        match gate {
            Gate::CX(a, b) | Gate::CZ(a, b) | Gate::SWAP(a, b) | Gate::CP(a, b, _) => {
                let swaps = self.make_adjacent(a.0, b.0, layout, out);
                let (pa, pb) = (pq(layout, a), pq(layout, b));
                out.push(match gate {
                    Gate::CX(..) => Gate::CX(pa, pb),
                    Gate::CZ(..) => Gate::CZ(pa, pb),
                    Gate::SWAP(..) => Gate::SWAP(pa, pb),
                    Gate::CP(_, _, e) => Gate::CP(pa, pb, e.clone()),
                    _ => unreachable!(),
                });
                swaps
            }
            Gate::If {
                condition,
                then_branch,
            } => {
                let mut body = Vec::new();
                let mut inserted = Vec::new();
                for g in then_branch {
                    inserted.extend(self.route_gate(g, layout, &mut body));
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
                Vec::new()
            }
            other => {
                out.push(remap_gate(other, &layout.v_to_p));
                Vec::new()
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
    ) -> Vec<(usize, usize)> {
        let (pa, pb) = (layout.v_to_p[va], layout.v_to_p[vb]);
        if self.coupling_map.is_connected(pa, pb) {
            return Vec::new();
        }
        let path = self
            .coupling_map
            .shortest_path(pa, pb)
            .expect("BasicSwapRouter: no path between qubits — coupling map must be connected");

        // path = [pa, …, pb]; walk pa forward until it is one hop from pb
        let mut swaps = Vec::new();
        for hop in path.windows(2).take(path.len() - 2) {
            let (cur, nxt) = (hop[0], hop[1]);
            out.push(Gate::SWAP(VirtualQubit(cur), VirtualQubit(nxt)));
            layout.swap_physical(cur, nxt);
            swaps.push((cur, nxt));
        }
        swaps
    }
}

// ─── OptimizationPass ─────────────────────────────────────────────────────

/// Wraps `CircuitOptimizer` as a `TranspilerPass` (runs until convergence).
pub struct OptimizationPass;

impl TranspilerPass for OptimizationPass {
    fn name(&self) -> &str {
        "OptimizationPass"
    }

    fn run(&self, mut circuit: QuantumCircuit) -> QuantumCircuit {
        rusq_core::optimization::CircuitOptimizer::optimize(&mut circuit);
        circuit
    }
}

// ─── Gate remapper ────────────────────────────────────────────────────────

/// Returns a copy of `gate` with every qubit index translated through `v_to_p`.
/// Classical bit indices are unchanged.
fn remap_gate(gate: &Gate, v_to_p: &[usize]) -> Gate {
    let p = |q: &VirtualQubit| VirtualQubit(v_to_p[q.0]);
    let id = |b: &VirtualBit| *b;

    match gate {
        Gate::H(q) => Gate::H(p(q)),
        Gate::X(q) => Gate::X(p(q)),
        Gate::Y(q) => Gate::Y(p(q)),
        Gate::Z(q) => Gate::Z(p(q)),
        Gate::S(q) => Gate::S(p(q)),
        Gate::Sdg(q) => Gate::Sdg(p(q)),
        Gate::T(q) => Gate::T(p(q)),
        Gate::Tdg(q) => Gate::Tdg(p(q)),
        Gate::RX(q, e) => Gate::RX(p(q), e.clone()),
        Gate::RY(q, e) => Gate::RY(p(q), e.clone()),
        Gate::RZ(q, e) => Gate::RZ(p(q), e.clone()),
        Gate::Measure(q, b) => Gate::Measure(p(q), id(b)),
        Gate::Reset(q) => Gate::Reset(p(q)),
        Gate::Barrier(qs) => Gate::Barrier(qs.iter().map(p).collect()),
        Gate::DepolarizingNoise(q, pr) => Gate::DepolarizingNoise(p(q), *pr),
        Gate::AmplitudeDamping(q, pr) => Gate::AmplitudeDamping(p(q), *pr),
        Gate::PhaseDamping(q, pr) => Gate::PhaseDamping(p(q), *pr),
        Gate::BitFlip(q, pr) => Gate::BitFlip(p(q), *pr),
        Gate::PhaseFlip(q, pr) => Gate::PhaseFlip(p(q), *pr),
        Gate::CX(c, t) => Gate::CX(p(c), p(t)),
        Gate::CZ(c, t) => Gate::CZ(p(c), p(t)),
        Gate::CP(c, t, e) => Gate::CP(p(c), p(t), e.clone()),
        Gate::SWAP(a, b) => Gate::SWAP(p(a), p(b)),
        Gate::CCX(c1, c2, t) => Gate::CCX(p(c1), p(c2), p(t)),
        Gate::If {
            condition,
            then_branch,
        } => Gate::If {
            condition: *condition,
            then_branch: then_branch.iter().map(|g| remap_gate(g, v_to_p)).collect(),
        },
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

        let out = pass.run(qc.clone());
        assert_eq!(out.instructions.len(), qc.instructions.len());
    }

    #[test]
    #[should_panic]
    fn test_trivial_layout_too_many_qubits() {
        let cm = CouplingMap::linear(2);
        let pass = TrivialLayout { coupling_map: cm };

        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 5); // more than 2 physical qubits
        pass.run(qc);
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

        let out = router.run(qc);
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

        let out = router.run(qc);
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

        let out = router.run(qc);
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

        let out = pass.run(qc);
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

        let out = pm.run(qc);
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

        let out = pm.run(qc);
        // H and CX are adjacent → no SWAPs; H·H cancellation doesn't apply here
        assert_eq!(out.instructions.len(), 2);
    }
}
