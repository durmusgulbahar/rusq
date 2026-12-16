use crate::{Gate, QuantumCircuit};

pub struct CircuitOptimizer;

impl CircuitOptimizer {
    /// Run peephole optimization until convergence (no more cancellations possible).
    pub fn optimize(circuit: &mut QuantumCircuit) {
        loop {
            let before = count_gates(&circuit.instructions);
            circuit.instructions = Self::run_pass(&circuit.instructions);
            if count_gates(&circuit.instructions) == before {
                break;
            }
        }
    }

    fn run_pass(instructions: &[Gate]) -> Vec<Gate> {
        let mut out = Vec::with_capacity(instructions.len());
        let mut skip_next = false;

        for i in 0..instructions.len() {
            if skip_next {
                skip_next = false;
                continue;
            }

            if i + 1 < instructions.len()
                && Self::are_inverse(&instructions[i], &instructions[i + 1])
            {
                skip_next = true;
                continue;
            }

            // Recurse into If blocks
            match &instructions[i] {
                Gate::If {
                    condition,
                    then_branch,
                } => {
                    out.push(Gate::If {
                        condition: *condition,
                        then_branch: Self::run_pass(then_branch),
                    });
                }
                _ => out.push(instructions[i].clone()),
            }
        }

        out
    }

    fn are_inverse(g1: &Gate, g2: &Gate) -> bool {
        match (g1, g2) {
            (Gate::H(q1), Gate::H(q2)) => q1 == q2,
            (Gate::X(q1), Gate::X(q2)) => q1 == q2,
            (Gate::Y(q1), Gate::Y(q2)) => q1 == q2,
            (Gate::Z(q1), Gate::Z(q2)) => q1 == q2,
            (Gate::CX(c1, t1), Gate::CX(c2, t2)) => c1 == c2 && t1 == t2,
            (Gate::CZ(c1, t1), Gate::CZ(c2, t2)) => c1 == c2 && t1 == t2,
            (Gate::S(q1), Gate::Sdg(q2)) => q1 == q2,
            (Gate::Sdg(q1), Gate::S(q2)) => q1 == q2,
            (Gate::T(q1), Gate::Tdg(q2)) => q1 == q2,
            (Gate::Tdg(q1), Gate::T(q2)) => q1 == q2,
            (Gate::SWAP(a1, b1), Gate::SWAP(a2, b2)) => a1 == a2 && b1 == b2,
            _ => false,
        }
    }
}

/// Number of gates, counting the bodies of `if` blocks too.
fn count_gates(gates: &[Gate]) -> usize {
    gates
        .iter()
        .map(|g| match g {
            Gate::If { then_branch, .. } => 1 + count_gates(then_branch),
            _ => 1,
        })
        .sum()
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use crate::QuantumCircuit;

    /// Cancellations inside an `if` body must also run until convergence.
    #[test]
    fn test_if_body_optimized_to_convergence() {
        let mut inner = QuantumCircuit::new();
        inner.h(0);
        inner.x(0);
        inner.x(0);
        inner.h(0);
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.add_classical_register("c", 1);
        qc.if_true(0, inner);
        CircuitOptimizer::optimize(&mut qc);
        match &qc.instructions[..] {
            [Gate::If { then_branch, .. }] => assert!(then_branch.is_empty(), "{then_branch:?}"),
            other => panic!("unexpected: {other:?}"),
        }
    }

    /// X·X = I — adjacent pair cancels
    #[test]
    fn test_xx_cancels() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(0);
        qc.x(0);
        CircuitOptimizer::optimize(&mut qc);
        assert!(qc.instructions.is_empty(), "X·X should cancel to identity");
    }

    /// H·H = I
    #[test]
    fn test_hh_cancels() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.h(0);
        qc.h(0);
        CircuitOptimizer::optimize(&mut qc);
        assert!(qc.instructions.is_empty());
    }

    /// Z·Z = I
    #[test]
    fn test_zz_cancels() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.z(0);
        qc.z(0);
        CircuitOptimizer::optimize(&mut qc);
        assert!(qc.instructions.is_empty());
    }

    /// S·Sdg = I
    #[test]
    fn test_s_sdg_cancels() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.s(0);
        qc.sdg(0);
        CircuitOptimizer::optimize(&mut qc);
        assert!(qc.instructions.is_empty());
    }

    /// T·Tdg = I
    #[test]
    fn test_t_tdg_cancels() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.t(0);
        qc.tdg(0);
        CircuitOptimizer::optimize(&mut qc);
        assert!(qc.instructions.is_empty());
    }

    /// CX·CX = I (same control/target)
    #[test]
    fn test_cx_cancels() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.cx(0, 1);
        qc.cx(0, 1);
        CircuitOptimizer::optimize(&mut qc);
        assert!(qc.instructions.is_empty());
    }

    /// Gates on different qubits should NOT cancel
    #[test]
    fn test_different_qubits_no_cancel() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.x(0);
        qc.x(1); // different qubit
        CircuitOptimizer::optimize(&mut qc);
        assert_eq!(qc.instructions.len(), 2);
    }

    /// Convergence: H·X·X·H → H·H → I (requires two passes)
    #[test]
    fn test_convergence_loop() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.h(0);
        qc.x(0);
        qc.x(0);
        qc.h(0);
        CircuitOptimizer::optimize(&mut qc);
        assert!(
            qc.instructions.is_empty(),
            "H·X·X·H should converge to identity"
        );
    }

    /// Barrier blocks cancellation of gates on either side
    #[test]
    fn test_barrier_blocks_cancellation() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(0);
        qc.barrier();
        qc.x(0);
        CircuitOptimizer::optimize(&mut qc);
        // Barrier is between them, so they cannot cancel
        assert_eq!(
            qc.instructions.len(),
            3,
            "Barrier should prevent cancellation"
        );
    }

    /// SWAP·SWAP = I
    #[test]
    fn test_swap_cancels() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.swap(0, 1);
        qc.swap(0, 1);
        CircuitOptimizer::optimize(&mut qc);
        assert!(qc.instructions.is_empty());
    }

    /// Nested If blocks are also optimized
    #[test]
    fn test_nested_if_optimized() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.add_classical_register("c", 1);

        let mut inner = QuantumCircuit::new();
        inner.x(0);
        inner.x(0); // should cancel

        qc.if_true(0, inner);
        CircuitOptimizer::optimize(&mut qc);

        // The If block should still exist but with empty then_branch
        assert_eq!(qc.instructions.len(), 1);
        if let Gate::If { then_branch, .. } = &qc.instructions[0] {
            assert!(then_branch.is_empty(), "Inner X·X should cancel");
        } else {
            panic!("Expected If gate");
        }
    }
}
