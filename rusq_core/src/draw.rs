use crate::{ClassicalRegister, Gate, ParameterExpr, QuantumCircuit, Register};

// ─── Public Entry Point ───────────────────────────────────────────────────

/// Render `qc` as an ASCII diagram and return the string.
///
/// Qubit wires are drawn with `─`, classical wires with `═`.
/// Multi-qubit gate spans are connected with `│`.
///
/// Each measurement gets its own column, with `│` running from `M` down to
/// the classical bit it writes (`╡`).
///
/// # Example output
/// ```text
/// q[0]: ─H──●──M─────
/// q[1]: ────⊕──│──M──
/// c[0]: ═══════╡══│══
/// c[1]: ══════════╡══
/// ```
pub fn draw(qc: &QuantumCircuit) -> String {
    if qc.num_qubits == 0 {
        return "(empty circuit)".to_string();
    }

    // ── 1. Assign instructions to columns ────────────────────────────────
    let col_of = assign_columns(&qc.instructions, qc.num_qubits, qc.num_bits);
    let num_cols = col_of.iter().copied().max().map(|m| m + 1).unwrap_or(0);

    // ── 2. Build symbol grids ─────────────────────────────────────────────
    let mut qg: Vec<Vec<String>> = vec![vec!["".to_string(); num_cols]; qc.num_qubits];
    let mut cg: Vec<Vec<String>> = vec![vec!["".to_string(); num_cols]; qc.num_bits];

    for (idx, gate) in qc.instructions.iter().enumerate() {
        if idx < col_of.len() {
            place_gate(&mut qg, &mut cg, gate, col_of[idx]);
        }
    }

    // ── 3. Per-column content width (max symbol display width) ────────────
    let col_w: Vec<usize> = (0..num_cols)
        .map(|c| {
            let qmax = (0..qc.num_qubits)
                .map(|q| dlen(&qg[q][c]))
                .max()
                .unwrap_or(0);
            let cmax = (0..qc.num_bits).map(|b| dlen(&cg[b][c])).max().unwrap_or(0);
            qmax.max(cmax).max(1)
        })
        .collect();

    // ── 4. Wire labels ────────────────────────────────────────────────────
    let qlabels: Vec<String> = (0..qc.num_qubits)
        .map(|q| qubit_label(q, &qc.registers))
        .collect();
    let clabels: Vec<String> = (0..qc.num_bits)
        .map(|b| bit_label(b, &qc.classical_registers))
        .collect();

    let label_w = qlabels
        .iter()
        .chain(clabels.iter())
        .map(|l| l.chars().count())
        .max()
        .unwrap_or(0);

    // ── 5. Render rows ────────────────────────────────────────────────────
    let mut lines: Vec<String> = Vec::new();

    for q in 0..qc.num_qubits {
        let mut row = format!("{:>w$} ", qlabels[q], w = label_w);
        for c in 0..num_cols {
            row.push_str(&render_cell(&qg[q][c], col_w[c], false));
        }
        row.push('─');
        lines.push(row);
    }

    for b in 0..qc.num_bits {
        let mut row = format!("{:>w$} ", clabels[b], w = label_w);
        for c in 0..num_cols {
            row.push_str(&render_cell(&cg[b][c], col_w[c], true));
        }
        row.push('═');
        lines.push(row);
    }

    lines.join("\n")
}

// ─── Column Assignment ────────────────────────────────────────────────────

fn assign_columns(instructions: &[Gate], num_qubits: usize, num_bits: usize) -> Vec<usize> {
    let mut next_q = vec![0usize; num_qubits];
    let mut next_b = vec![0usize; num_bits];
    let mut result = Vec::with_capacity(instructions.len());

    for gate in instructions {
        let (qs, bs) = wires(gate, num_qubits);
        let col = qs
            .iter()
            .map(|&q| next_q[q])
            .chain(bs.iter().map(|&b| next_b[b]))
            .max()
            .unwrap_or(0);
        result.push(col);
        for q in qs {
            next_q[q] = col + 1;
        }
        for b in bs {
            next_b[b] = col + 1;
        }
    }
    result
}

/// Qubit rows and bit rows a gate occupies in its column (including the
/// vertical line a measurement draws down to its classical bit).
fn wires(gate: &Gate, num_qubits: usize) -> (Vec<usize>, Vec<usize>) {
    match gate {
        Gate::Measure(q, b) => ((q.0..num_qubits).collect(), (0..=b.0).collect()),
        Gate::Barrier(qs) if qs.is_empty() => ((0..num_qubits).collect(), vec![]),
        Gate::If {
            condition: (b, _),
            then_branch,
        } => (
            then_branch.iter().flat_map(gate_qubits).collect(),
            (0..=b.0).collect(),
        ),
        _ => {
            // Block every row between the outermost qubits (the vertical line crosses them)
            let qs = gate_qubits(gate);
            match (qs.iter().min(), qs.iter().max()) {
                (Some(&lo), Some(&hi)) => ((lo..=hi).collect(), vec![]),
                _ => (vec![], vec![]),
            }
        }
    }
}

fn gate_qubits(gate: &Gate) -> Vec<usize> {
    match gate {
        Gate::If { then_branch, .. } => then_branch.iter().flat_map(gate_qubits).collect(),
        _ => gate.qubits(),
    }
}

// ─── Grid Population ──────────────────────────────────────────────────────

fn place_gate(qg: &mut [Vec<String>], cg: &mut [Vec<String>], gate: &Gate, col: usize) {
    match gate {
        Gate::H(t) => qg[t.0][col] = "H".into(),
        Gate::X(t) => qg[t.0][col] = "X".into(),
        Gate::Y(t) => qg[t.0][col] = "Y".into(),
        Gate::Z(t) => qg[t.0][col] = "Z".into(),
        Gate::S(t) => qg[t.0][col] = "S".into(),
        Gate::Sdg(t) => qg[t.0][col] = "S\u{2020}".into(), // S†
        Gate::T(t) => qg[t.0][col] = "T".into(),
        Gate::Tdg(t) => qg[t.0][col] = "T\u{2020}".into(), // T†

        Gate::RX(t, e) => qg[t.0][col] = format!("Rx({})", fmt_angle(e)),
        Gate::RY(t, e) => qg[t.0][col] = format!("Ry({})", fmt_angle(e)),
        Gate::RZ(t, e) => qg[t.0][col] = format!("Rz({})", fmt_angle(e)),

        Gate::CX(c, t) => {
            qg[c.0][col] = "\u{25cf}".into(); // ●
            qg[t.0][col] = "\u{2295}".into(); // ⊕
            fill_span(qg, col, c.0, t.0);
        }
        Gate::CZ(c, t) => {
            qg[c.0][col] = "\u{25cf}".into();
            qg[t.0][col] = "\u{25cf}".into();
            fill_span(qg, col, c.0, t.0);
        }
        Gate::CP(c, t, e) => {
            qg[c.0][col] = "\u{25cf}".into();
            qg[t.0][col] = format!("P({})", fmt_angle(e));
            fill_span(qg, col, c.0, t.0);
        }
        Gate::SWAP(a, b) => {
            qg[a.0][col] = "\u{00d7}".into(); // ×
            qg[b.0][col] = "\u{00d7}".into();
            fill_span(qg, col, a.0, b.0);
        }
        Gate::CCX(c1, c2, t) => {
            qg[c1.0][col] = "\u{25cf}".into();
            qg[c2.0][col] = "\u{25cf}".into();
            qg[t.0][col] = "\u{2295}".into();
            let lo = c1.0.min(c2.0).min(t.0);
            let hi = c1.0.max(c2.0).max(t.0);
            fill_span(qg, col, lo, hi);
        }
        Gate::Measure(q, b) => {
            qg[q.0][col] = "M".into();
            for row in qg.iter_mut().skip(q.0 + 1) {
                row[col] = "\u{2502}".into(); // │ down to the classical rows
            }
            for row in cg.iter_mut().take(b.0) {
                row[col] = "\u{2502}".into();
            }
            cg[b.0][col] = "\u{2561}".into(); // ╡
        }
        Gate::Reset(q) => qg[q.0][col] = "|0\u{27e9}".into(), // |0⟩

        Gate::Barrier(qs) if qs.is_empty() => {
            for row in qg.iter_mut() {
                row[col] = "\u{2591}".into(); // ░
            }
        }
        Gate::Barrier(qs) => {
            let lo = qs.iter().map(|q| q.0).min().unwrap_or(0);
            let hi = qs.iter().map(|q| q.0).max().unwrap_or(0);
            for q in qs {
                qg[q.0][col] = "\u{2591}".into();
            } // ░
            fill_span(qg, col, lo, hi);
        }

        Gate::DepolarizingNoise(t, _) => qg[t.0][col] = "Dep".into(),
        Gate::AmplitudeDamping(t, _) => qg[t.0][col] = "AD".into(),
        Gate::PhaseDamping(t, _) => qg[t.0][col] = "PD".into(),
        Gate::BitFlip(t, _) => qg[t.0][col] = "BF".into(),
        Gate::PhaseFlip(t, _) => qg[t.0][col] = "PF".into(),

        Gate::If {
            condition,
            then_branch,
        } => {
            if condition.0.0 < cg.len() {
                cg[condition.0.0][col] = "if".into();
            }
            for sub in then_branch {
                let sym = format!("if({})", gate_short_name(sub));
                for q in gate_qubits(sub) {
                    if q < qg.len() && qg[q][col].is_empty() {
                        qg[q][col] = sym.clone();
                    }
                }
            }
        }
    }
}

/// Fill intermediate qubits between lo..hi with │ if they are still empty.
fn fill_span(qg: &mut [Vec<String>], col: usize, qa: usize, qb: usize) {
    let lo = qa.min(qb);
    let hi = qa.max(qb);
    for q in (lo + 1)..hi {
        if q < qg.len() && qg[q][col].is_empty() {
            qg[q][col] = "\u{2502}".into(); // │
        }
    }
}

// ─── Cell Rendering ───────────────────────────────────────────────────────

/// Render one cell to a string of total display width `col_w + 2`.
///
/// Layout: one wire char on each side, symbol centered within `col_w`.
fn render_cell(sym: &str, col_w: usize, classical: bool) -> String {
    let wire = if classical { '═' } else { '─' };
    let total = col_w + 2; // 1 dash on each side

    if sym.is_empty() {
        return repeat_char(wire, total);
    }

    // Vertical connector │ and measurement target ╡ sit in the middle of the cell
    if sym == "\u{2502}" || sym == "\u{2561}" {
        let left = total / 2;
        let right = total - left - 1;
        return format!(
            "{}{}{}",
            repeat_char(wire, left),
            sym,
            repeat_char(wire, right)
        );
    }

    // Gate symbol, centered, padded with the row's wire character
    let pad = col_w.saturating_sub(dlen(sym));
    let lpad = pad / 2;
    let rpad = pad - lpad;
    format!(
        "{}{}{}",
        repeat_char(wire, lpad + 1),
        sym,
        repeat_char(wire, rpad + 1)
    )
}

fn repeat_char(c: char, n: usize) -> String {
    std::iter::repeat_n(c, n).collect()
}

// ─── Helpers ─────────────────────────────────────────────────────────────

/// Display-column width: counts Unicode scalar values (works for all our symbols).
fn dlen(s: &str) -> usize {
    s.chars().count()
}

fn fmt_angle(e: &ParameterExpr) -> String {
    match e {
        ParameterExpr::Literal(v) => {
            // Round to 2 decimal places for readability
            format!("{:.2}", v)
        }
        ParameterExpr::Param(p) => p.name.clone(),
    }
}

fn gate_short_name(gate: &Gate) -> &str {
    match gate {
        Gate::H(_) => "H",
        Gate::X(_) => "X",
        Gate::Y(_) => "Y",
        Gate::Z(_) => "Z",
        Gate::S(_) => "S",
        Gate::Sdg(_) => "Sdg",
        Gate::T(_) => "T",
        Gate::Tdg(_) => "Tdg",
        Gate::RX(..) => "Rx",
        Gate::RY(..) => "Ry",
        Gate::RZ(..) => "Rz",
        Gate::CX(..) => "CX",
        Gate::CZ(..) => "CZ",
        Gate::CP(..) => "CP",
        Gate::SWAP(..) => "SWAP",
        Gate::CCX(..) => "CCX",
        Gate::Measure(..) => "M",
        Gate::Reset(_) => "R",
        Gate::Barrier(_) => "|",
        Gate::DepolarizingNoise(..) => "Dep",
        Gate::AmplitudeDamping(..) => "AD",
        Gate::PhaseDamping(..) => "PD",
        Gate::BitFlip(..) => "BF",
        Gate::PhaseFlip(..) => "PF",
        Gate::If { .. } => "if",
    }
}

fn qubit_label(q: usize, regs: &[Register]) -> String {
    for r in regs {
        if q >= r.offset && q < r.offset + r.size {
            return if r.size == 1 {
                format!("{}:", r.name)
            } else {
                format!("{}[{}]:", r.name, q - r.offset)
            };
        }
    }
    format!("q[{}]:", q)
}

fn bit_label(b: usize, regs: &[ClassicalRegister]) -> String {
    for r in regs {
        if b >= r.offset && b < r.offset + r.size {
            return if r.size == 1 {
                format!("{}:", r.name)
            } else {
                format!("{}[{}]:", r.name, b - r.offset)
            };
        }
    }
    format!("c[{}]:", b)
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use crate::QuantumCircuit;

    #[test]
    fn test_draw_single_qubit() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.h(0);
        let out = draw(&qc);
        assert!(out.contains('H'), "H gate missing:\n{}", out);
        assert!(out.contains('q'), "qubit label missing");
    }

    #[test]
    fn test_draw_bell() {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 2);
        let c = qc.add_classical_register("c", 2);
        qc.h(q);
        qc.cx(q, q + 1);
        qc.measure(q, c);
        qc.measure(q + 1, c + 1);
        let out = draw(&qc);
        // H gate present
        assert!(out.contains('H'), "H missing:\n{}", out);
        // Control dot and CNOT target
        assert!(out.contains('\u{25cf}'), "● missing:\n{}", out);
        assert!(out.contains('\u{2295}'), "⊕ missing:\n{}", out);
        // Measurement
        assert!(out.contains('M'), "M missing:\n{}", out);
        assert!(out.contains('\u{2561}'), "╡ missing:\n{}", out);
    }

    #[test]
    fn test_draw_has_wire_char() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.h(0);
        let out = draw(&qc);
        // q[1] line should be all wire dashes (no gate)
        assert!(out.contains('─'), "wire char missing:\n{}", out);
    }

    #[test]
    fn test_draw_ccx() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.x(0);
        qc.x(1);
        qc.ccx(0, 1, 2);
        let out = draw(&qc);
        assert!(out.contains('\u{2295}'), "⊕ target missing:\n{}", out);
        // Vertical connector for non-adjacent span
        assert!(out.contains('\u{25cf}'), "● ctrl missing:\n{}", out);
    }

    #[test]
    fn test_draw_parameterized() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.rx(0, std::f64::consts::FRAC_PI_2);
        let out = draw(&qc);
        assert!(out.contains("Rx"), "Rx missing:\n{}", out);
    }

    #[test]
    fn test_draw_empty_circuit() {
        let qc = QuantumCircuit::new();
        let out = draw(&qc);
        assert_eq!(out, "(empty circuit)");
    }

    #[test]
    fn test_draw_register_labels() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("data", 2);
        qc.h(0);
        let out = draw(&qc);
        assert!(out.contains("data[0]"), "label missing:\n{}", out);
    }

    /// Display column (in chars) of the first occurrence of `sym` on `row`.
    fn col_of(out: &str, row: usize, sym: &str) -> usize {
        let line = out.lines().nth(row).unwrap();
        let byte = line
            .find(sym)
            .unwrap_or_else(|| panic!("`{sym}` not on row {row}:\n{out}"));
        line[..byte].chars().count()
    }

    #[test]
    fn test_full_barrier_is_drawn_and_separates_columns() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.h(0);
        qc.barrier();
        qc.h(1);
        let out = draw(&qc);
        assert!(col_of(&out, 0, "\u{2591}") > col_of(&out, 0, "H"), "{out}");
        assert!(col_of(&out, 1, "H") > col_of(&out, 1, "\u{2591}"), "{out}");
    }

    #[test]
    fn test_if_is_drawn_after_the_measurement_it_reads() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.add_classical_register("c", 1);
        qc.h(0);
        qc.h(0);
        qc.h(0);
        qc.measure(0, 0);
        let mut fix = QuantumCircuit::new();
        fix.x(1);
        qc.if_true(0, fix);
        let out = draw(&qc);
        assert!(col_of(&out, 2, "if") > col_of(&out, 2, "\u{2561}"), "{out}");
    }

    #[test]
    fn test_each_measurement_gets_its_own_column() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.add_classical_register("c", 2);
        qc.measure(0, 0);
        qc.measure(1, 1);
        let out = draw(&qc);
        assert_ne!(
            col_of(&out, 2, "\u{2561}"),
            col_of(&out, 3, "\u{2561}"),
            "{out}"
        );
        // The measured qubit is connected down to its bit
        let m0 = col_of(&out, 0, "M");
        assert_eq!(
            out.lines().nth(1).unwrap().chars().nth(m0),
            Some('\u{2502}'),
            "{out}"
        );
    }

    #[test]
    fn test_classical_rows_use_double_wires_only() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.add_classical_register("c", 1);
        qc.measure(0, 0);
        let mut fix = QuantumCircuit::new();
        fix.x(0);
        qc.if_true(0, fix);
        let out = draw(&qc);
        let classical = out.lines().nth(1).unwrap();
        assert!(
            !classical.contains('\u{2500}'),
            "single wire on classical row: {classical}"
        );
    }

    #[test]
    fn test_gate_span_blocks_the_rows_it_crosses() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.cx(0, 2);
        qc.h(1);
        let out = draw(&qc);
        let cx = col_of(&out, 0, "\u{25cf}");
        assert_eq!(
            out.lines().nth(1).unwrap().chars().nth(cx),
            Some('\u{2502}'),
            "{out}"
        );
        assert!(col_of(&out, 1, "H") > cx, "{out}");
    }
}
