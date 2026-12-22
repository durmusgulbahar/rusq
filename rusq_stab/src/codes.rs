//! Example QEC circuits: a port of Stim's generators (`src/stim/gen/`), giving the same
//! circuits as `stim.Circuit.generated`, character for character in Stim's text format.
//!
//! Codes and tasks: `repetition_code:memory`, `surface_code:rotated_memory_x`,
//! `surface_code:rotated_memory_z`, `surface_code:unrotated_memory_x`,
//! `surface_code:unrotated_memory_z` and `color_code:memory_xyz`.

use crate::circuit::TARGET_VALUE_MASK;
use crate::circuit::{Circuit, TARGET_RECORD_BIT, Target};
use crate::gates::Gate;
use std::collections::{BTreeMap, BTreeSet};

/// Noise of a generated circuit, as in `stim.Circuit.generated`. All default to 0.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Noise {
    /// `DEPOLARIZE1`/`DEPOLARIZE2` after every single- and two-qubit Clifford gate.
    pub after_clifford_depolarization: f64,
    /// `DEPOLARIZE1` on the data qubits at the start of each round.
    pub before_round_data_depolarization: f64,
    /// `X_ERROR` (`Z_ERROR` for X-basis) before every measurement.
    pub before_measure_flip_probability: f64,
    /// `X_ERROR` (`Z_ERROR` for X-basis) after every reset.
    pub after_reset_flip_probability: f64,
}

impl Noise {
    /// The same probability `p` for all four kinds of noise.
    pub fn uniform(p: f64) -> Noise {
        Noise {
            after_clifford_depolarization: p,
            before_round_data_depolarization: p,
            before_measure_flip_probability: p,
            after_reset_flip_probability: p,
        }
    }
}

/// Generates the circuit `code_task` (e.g. `"surface_code:rotated_memory_z"`), like
/// `stim.Circuit.generated(code_task, distance=, rounds=, ...)`, with Stim's error messages.
pub fn generate(
    code_task: &str,
    distance: u32,
    rounds: u64,
    noise: Noise,
) -> Result<Circuit, String> {
    let (code, task) = code_task.split_once(':').unwrap_or(("", code_task));
    let g = Gen {
        noise,
        rounds,
        distance,
    };
    g.validate()?;
    g.check_size(code)?;
    match code {
        "surface_code" => match task {
            "rotated_memory_x" => g.rotated_surface_code(true),
            "rotated_memory_z" => g.rotated_surface_code(false),
            "unrotated_memory_x" => g.unrotated_surface_code(true),
            "unrotated_memory_z" => g.unrotated_surface_code(false),
            _ => Err(format!(
                "Unrecognized task '{task}'. Known surface_code tasks:\n    \
                 'rotated_memory_x': Initialize logical |+> in rotated code, protect with parity measurements, measure logical X.\n    \
                 'rotated_memory_z': Initialize logical |0> in rotated code, protect with parity measurements, measure logical Z.\n    \
                 'unrotated_memory_x': Initialize logical |+> in unrotated code, protect with parity measurements, measure logical X.\n    \
                 'unrotated_memory_z': Initialize logical |0> in unrotated code, protect with parity measurements, measure logical Z.\n"
            )),
        },
        "repetition_code" => g.rep_code(task),
        "color_code" => g.color_code(task),
        _ => Err(
            "Unrecognized circuit type. Expected type to start with 'surface_code:', \
                  'repetition_code:', or 'color_code:'."
                .to_string(),
        ),
    }
}

/// Integer coordinates. Surface codes use Stim's coordinates as they are (all integers);
/// the color code doubles x so that half-integers become integers.
type Coord = (i64, i64);

fn add(a: Coord, b: Coord) -> Coord {
    (a.0 + b.0, a.1 + b.1)
}

fn rec(k: u32) -> u32 {
    k | TARGET_RECORD_BIT
}

/// Appends with Stim's fusion rules; targets are raw Stim target words.
fn push(c: &mut Circuit, gate: &str, targets: &[u32], args: &[f64]) {
    let gate = Gate::from_name(gate).expect("known gate");
    let targets: Vec<Target> = targets.iter().map(|&t| Target(t)).collect();
    c.append(gate, &targets, args, "")
        .expect("generated instructions are valid");
}

struct Gen {
    noise: Noise,
    rounds: u64,
    distance: u32,
}

impl Gen {
    fn validate(&self) -> Result<(), String> {
        let n = &self.noise;
        for (p, name) in [
            (
                n.before_measure_flip_probability,
                "before_measure_flip_probability",
            ),
            (
                n.before_round_data_depolarization,
                "before_round_data_depolarization",
            ),
            (
                n.after_clifford_depolarization,
                "after_clifford_depolarization",
            ),
            (
                n.after_reset_flip_probability,
                "after_reset_flip_probability",
            ),
        ] {
            if !(0.0..=1.0).contains(&p) {
                return Err(format!("not 0 <= {name} <= 1"));
            }
        }
        Ok(())
    }

    /// Fails if qubit indices or lookbacks would not fit in a target's 24 bits.
    fn check_size(&self, code: &str) -> Result<(), String> {
        let d = self.distance as u128;
        // At least the largest qubit index and the largest lookback of each code.
        let largest = match code {
            "repetition_code" => 2 * d,
            "surface_code" => (2 * d + 1).pow(2),
            "color_code" => 2 * (3 * d / 2).pow(2),
            _ => 0,
        };
        if largest > TARGET_VALUE_MASK as u128 {
            return Err(format!(
                "Distance {d} is too large: qubit indices are below 2^24."
            ));
        }
        Ok(())
    }

    // Stim's CircuitGenParameters::append_* helpers.

    fn anti_basis_error(&self, c: &mut Circuit, targets: &[u32], p: f64, basis: char) {
        if p > 0.0 {
            push(
                c,
                if basis == 'X' { "Z_ERROR" } else { "X_ERROR" },
                targets,
                &[p],
            );
        }
    }

    fn begin_round_tick(&self, c: &mut Circuit, data: &[u32]) {
        push(c, "TICK", &[], &[]);
        if self.noise.before_round_data_depolarization > 0.0 {
            push(
                c,
                "DEPOLARIZE1",
                data,
                &[self.noise.before_round_data_depolarization],
            );
        }
    }

    fn unitary_1(&self, c: &mut Circuit, gate: &str, targets: &[u32]) {
        push(c, gate, targets, &[]);
        if self.noise.after_clifford_depolarization > 0.0 {
            push(
                c,
                "DEPOLARIZE1",
                targets,
                &[self.noise.after_clifford_depolarization],
            );
        }
    }

    fn unitary_2(&self, c: &mut Circuit, gate: &str, targets: &[u32]) {
        push(c, gate, targets, &[]);
        if self.noise.after_clifford_depolarization > 0.0 {
            push(
                c,
                "DEPOLARIZE2",
                targets,
                &[self.noise.after_clifford_depolarization],
            );
        }
    }

    fn reset(&self, c: &mut Circuit, targets: &[u32], basis: char) {
        push(c, &format!("R{basis}"), targets, &[]);
        self.anti_basis_error(c, targets, self.noise.after_reset_flip_probability, basis);
    }

    fn measure(&self, c: &mut Circuit, targets: &[u32], basis: char) {
        self.anti_basis_error(
            c,
            targets,
            self.noise.before_measure_flip_probability,
            basis,
        );
        push(c, &format!("M{basis}"), targets, &[]);
    }

    fn measure_reset(&self, c: &mut Circuit, targets: &[u32], basis: char) {
        self.anti_basis_error(
            c,
            targets,
            self.noise.before_measure_flip_probability,
            basis,
        );
        push(c, &format!("MR{basis}"), targets, &[]);
        self.anti_basis_error(c, targets, self.noise.after_reset_flip_probability, basis);
    }

    /// `head + body * reps + tail`, as Stim combines them.
    fn combine(
        head: Circuit,
        body: &Circuit,
        reps: u64,
        tail: &Circuit,
    ) -> Result<Circuit, String> {
        let mut out = head;
        out.extend(&body.repeated(reps)?);
        out.extend(tail);
        Ok(out)
    }

    fn rep_code(&self, task: &str) -> Result<Circuit, String> {
        if task != "memory" {
            return Err(format!(
                "Unrecognized task '{task}'. Known repetition_code tasks:\n    \
                 'memory': Initialize |0>, protect with parity measurements, measure.\n"
            ));
        }
        if self.rounds < 1 {
            return Err("Need rounds >= 1.".to_string());
        }
        if self.distance < 2 {
            return Err("Need a distance >= 2.".to_string());
        }
        let m = self.distance - 1;
        let n = 2 * m + 1;
        let all: Vec<u32> = (0..n).collect();
        let data: Vec<u32> = (0..n).step_by(2).collect();
        let measure: Vec<u32> = (1..n).step_by(2).collect();
        let cnot1: Vec<u32> = measure.iter().flat_map(|&q| [q - 1, q]).collect();
        let cnot2: Vec<u32> = measure.iter().flat_map(|&q| [q + 1, q]).collect();

        let mut cycle = Circuit::new();
        self.begin_round_tick(&mut cycle, &data);
        self.unitary_2(&mut cycle, "CX", &cnot1);
        push(&mut cycle, "TICK", &[], &[]);
        self.unitary_2(&mut cycle, "CX", &cnot2);
        push(&mut cycle, "TICK", &[], &[]);
        self.measure_reset(&mut cycle, &measure, 'Z');

        let mut head = Circuit::new();
        self.reset(&mut head, &all, 'Z');
        head.extend(&cycle);
        for k in 0..m {
            push(
                &mut head,
                "DETECTOR",
                &[rec(m - k)],
                &[(2 * k + 1) as f64, 0.0],
            );
        }

        let mut body = cycle;
        push(&mut body, "SHIFT_COORDS", &[], &[0.0, 1.0]);
        for k in 0..m {
            push(
                &mut body,
                "DETECTOR",
                &[rec(m - k), rec(2 * m - k)],
                &[(2 * k + 1) as f64, 0.0],
            );
        }

        let mut tail = Circuit::new();
        self.measure(&mut tail, &data, 'Z');
        for k in 0..m {
            let targets = [rec(m - k), rec(m - k + 1), rec(2 * m - k + 1)];
            push(&mut tail, "DETECTOR", &targets, &[(2 * k + 1) as f64, 1.0]);
        }
        push(&mut tail, "OBSERVABLE_INCLUDE", &[rec(1)], &[0.0]);

        Gen::combine(head, &body, self.rounds - 1, &tail)
    }

    fn rotated_surface_code(&self, is_memory_x: bool) -> Result<Circuit, String> {
        let d = self.distance as i64;
        let mut data = BTreeSet::new();
        let (mut x_obs, mut z_obs) = (Vec::new(), Vec::new());
        // Stim's data qubits sit at (2x, 2y) for x, y = 0.5, 1.5, ..., i.e. odd coordinates.
        for x in (1..=2 * d).step_by(2) {
            for y in (1..=2 * d).step_by(2) {
                data.insert((x, y));
                if y == 1 {
                    z_obs.push((x, y));
                }
                if x == 1 {
                    x_obs.push((x, y));
                }
            }
        }
        let (mut xm, mut zm) = (BTreeSet::new(), BTreeSet::new());
        for x in 0..=d {
            for y in 0..=d {
                let on_boundary_1 = x == 0 || x == d;
                let on_boundary_2 = y == 0 || y == d;
                let parity = x % 2 != y % 2;
                if (on_boundary_1 && parity) || (on_boundary_2 && !parity) {
                    continue;
                }
                if parity { &mut xm } else { &mut zm }.insert((2 * x, 2 * y));
            }
        }
        let z_order = [(1, 1), (1, -1), (-1, 1), (-1, -1)];
        let x_order = [(1, 1), (-1, 1), (1, -1), (-1, -1)];
        // Stim: q.y -= fmod(q.x, 2); index = q.x + q.y * (d + 0.5). The adjusted y is
        // always even, so the product is an integer.
        let index = |(x, y): Coord| {
            let y = y - x % 2;
            (x + y * (2 * d + 1) / 2) as u32
        };
        let s = Surface {
            data,
            xm,
            zm,
            x_order,
            z_order,
            x_obs,
            z_obs,
        };
        self.finish_surface(&s, index, is_memory_x)
    }

    fn unrotated_surface_code(&self, is_memory_x: bool) -> Result<Circuit, String> {
        let d = self.distance as i64;
        let (mut data, mut xm, mut zm) = (BTreeSet::new(), BTreeSet::new(), BTreeSet::new());
        let (mut x_obs, mut z_obs) = (Vec::new(), Vec::new());
        for x in 0..2 * d - 1 {
            for y in 0..2 * d - 1 {
                if x % 2 != y % 2 {
                    if x % 2 == 0 { &mut zm } else { &mut xm }.insert((x, y));
                } else {
                    data.insert((x, y));
                    if x == 0 {
                        x_obs.push((x, y));
                    }
                    if y == 0 {
                        z_obs.push((x, y));
                    }
                }
            }
        }
        let order = [(1, 0), (0, 1), (0, -1), (-1, 0)];
        let index = |(x, y): Coord| (x + y * (2 * d - 1)) as u32;
        let s = Surface {
            data,
            xm,
            zm,
            x_order: order,
            z_order: order,
            x_obs,
            z_obs,
        };
        self.finish_surface(&s, index, is_memory_x)
    }

    /// Stim's `_finish_surface_code_circuit`.
    fn finish_surface(
        &self,
        s: &Surface,
        index: impl Fn(Coord) -> u32,
        is_memory_x: bool,
    ) -> Result<Circuit, String> {
        if self.rounds < 1 {
            return Err("Need rounds >= 1.".to_string());
        }
        if self.distance < 2 {
            return Err("Need a distance >= 2.".to_string());
        }
        let chosen_obs = if is_memory_x { &s.x_obs } else { &s.z_obs };
        let chosen_measure = if is_memory_x { &s.xm } else { &s.zm };
        let basis = if is_memory_x { 'X' } else { 'Z' };

        let p2q: BTreeMap<Coord, u32> = s
            .data
            .iter()
            .chain(&s.xm)
            .chain(&s.zm)
            .map(|&q| (q, index(q)))
            .collect();
        let q2p: BTreeMap<u32, Coord> = p2q.iter().map(|(&p, &q)| (q, p)).collect();
        let sorted = |set: &mut dyn Iterator<Item = &Coord>| {
            let mut v: Vec<u32> = set.map(|q| p2q[q]).collect();
            v.sort_unstable();
            v
        };
        let data_qubits = sorted(&mut s.data.iter());
        let measurement_qubits = sorted(&mut s.xm.iter().chain(&s.zm));
        let x_measurement_qubits = sorted(&mut s.xm.iter());
        let data_order: BTreeMap<Coord, u32> = data_qubits
            .iter()
            .enumerate()
            .map(|(i, q)| (q2p[q], i as u32))
            .collect();
        let measure_order: BTreeMap<Coord, u32> = measurement_qubits
            .iter()
            .enumerate()
            .map(|(i, q)| (q2p[q], i as u32))
            .collect();
        let (nd, nm) = (data_qubits.len() as u32, measurement_qubits.len() as u32);

        let mut cnot_targets: [Vec<u32>; 4] = Default::default();
        for (k, targets) in cnot_targets.iter_mut().enumerate() {
            for &m in &s.xm {
                if let Some(&dq) = p2q.get(&add(m, s.x_order[k])) {
                    targets.extend([p2q[&m], dq]);
                }
            }
            for &m in &s.zm {
                if let Some(&dq) = p2q.get(&add(m, s.z_order[k])) {
                    targets.extend([dq, p2q[&m]]);
                }
            }
        }

        let mut cycle = Circuit::new();
        self.begin_round_tick(&mut cycle, &data_qubits);
        self.unitary_1(&mut cycle, "H", &x_measurement_qubits);
        for targets in &cnot_targets {
            push(&mut cycle, "TICK", &[], &[]);
            self.unitary_2(&mut cycle, "CX", targets);
        }
        push(&mut cycle, "TICK", &[], &[]);
        self.unitary_1(&mut cycle, "H", &x_measurement_qubits);
        push(&mut cycle, "TICK", &[], &[]);
        self.measure_reset(&mut cycle, &measurement_qubits, 'Z');

        let mut head = Circuit::new();
        for (&q, &(x, y)) in &q2p {
            push(&mut head, "QUBIT_COORDS", &[q], &[x as f64, y as f64]);
        }
        self.reset(&mut head, &data_qubits, basis);
        self.reset(&mut head, &measurement_qubits, 'Z');
        head.extend(&cycle);
        for m in chosen_measure {
            push(
                &mut head,
                "DETECTOR",
                &[rec(nm - measure_order[m])],
                &[m.0 as f64, m.1 as f64, 0.0],
            );
        }

        let mut body = cycle;
        push(&mut body, "SHIFT_COORDS", &[], &[0.0, 0.0, 1.0]);
        for q in &measurement_qubits {
            let c = q2p[q];
            let k = nm - measure_order[&c] - 1;
            push(
                &mut body,
                "DETECTOR",
                &[rec(k + 1), rec(k + 1 + nm)],
                &[c.0 as f64, c.1 as f64, 0.0],
            );
        }

        let mut tail = Circuit::new();
        self.measure(&mut tail, &data_qubits, basis);
        for m in chosen_measure {
            let mut targets: Vec<u32> = s
                .z_order
                .iter()
                .map(|&delta| add(*m, delta))
                .filter(|dq| p2q.contains_key(dq))
                .map(|dq| rec(nd - data_order[&dq]))
                .collect();
            targets.push(rec(nd + nm - measure_order[m]));
            targets.sort_unstable();
            push(
                &mut tail,
                "DETECTOR",
                &targets,
                &[m.0 as f64, m.1 as f64, 1.0],
            );
        }
        let mut obs: Vec<u32> = chosen_obs.iter().map(|q| rec(nd - data_order[q])).collect();
        obs.sort_unstable();
        push(&mut tail, "OBSERVABLE_INCLUDE", &obs, &[0.0]);

        Gen::combine(head, &body, self.rounds - 1, &tail)
    }

    fn color_code(&self, task: &str) -> Result<Circuit, String> {
        if task != "memory_xyz" {
            return Err(format!(
                "Unrecognized task '{task}'. Known color_code tasks:\n    \
                 'memory_xyz': Initialize logical |0>, protect by cycling X then Y then Z stabilizer measurements, measure logical Z.\n"
            ));
        }
        if self.rounds < 2 {
            return Err("Need rounds >= 2.".to_string());
        }
        if self.distance < 2 || self.distance.is_multiple_of(2) {
            return Err("Need an odd distance >= 3.".to_string());
        }
        let d = self.distance as i64;
        let w = d + (d - 1) / 2;
        // Coordinates (2x, y): Stim's x = col + y/2 is a half-integer.
        let mut p2q: BTreeMap<Coord, u32> = BTreeMap::new();
        let (mut data_coords, mut measure_coords) = (BTreeSet::new(), BTreeSet::new());
        let (mut data_qubits, mut measurement_qubits) = (Vec::new(), Vec::new());
        for y in 0..w {
            for col in 0..w - y {
                let q = (2 * col + y, y);
                let i = p2q.len() as u32;
                p2q.insert(q, i);
                if (col + 2 * y) % 3 == 2 {
                    measure_coords.insert(q);
                    measurement_qubits.push(i);
                } else {
                    data_coords.insert(q);
                    data_qubits.push(i);
                }
            }
        }
        // Qubits are numbered in order, so these lists are already sorted.
        let mut all_qubits: Vec<u32> = data_qubits
            .iter()
            .chain(&measurement_qubits)
            .copied()
            .collect();
        all_qubits.sort_unstable();
        let q2p: BTreeMap<u32, Coord> = p2q.iter().map(|(&p, &q)| (q, p)).collect();
        let data_order: BTreeMap<Coord, u32> = data_qubits
            .iter()
            .enumerate()
            .map(|(i, q)| (q2p[q], i as u32))
            .collect();
        let measure_order: BTreeMap<Coord, u32> = measurement_qubits
            .iter()
            .enumerate()
            .map(|(i, q)| (q2p[q], i as u32))
            .collect();
        let (nd, m) = (data_qubits.len() as u32, measurement_qubits.len() as u32);
        let xy = |c: Coord| [c.0 as f64 / 2.0, c.1 as f64];

        let deltas = [(2, 0), (1, 1), (1, -1), (-2, 0), (-1, 1), (-1, -1)];
        let mut cnot_targets: [Vec<u32>; 6] = Default::default();
        for (k, targets) in cnot_targets.iter_mut().enumerate() {
            for &mq in &measure_coords {
                if let Some(&dq) = p2q.get(&add(mq, deltas[k])) {
                    targets.extend([dq, p2q[&mq]]);
                }
            }
        }

        let mut cycle = Circuit::new();
        self.begin_round_tick(&mut cycle, &data_qubits);
        self.unitary_1(&mut cycle, "C_XYZ", &data_qubits);
        for targets in &cnot_targets {
            push(&mut cycle, "TICK", &[], &[]);
            self.unitary_2(&mut cycle, "CX", targets);
        }
        push(&mut cycle, "TICK", &[], &[]);
        self.measure_reset(&mut cycle, &measurement_qubits, 'Z');

        let mut head = Circuit::new();
        for &q in &all_qubits {
            push(&mut head, "QUBIT_COORDS", &[q], &xy(q2p[&q]));
        }
        self.reset(&mut head, &all_qubits, 'Z');
        head.extend(&cycle.repeated(2)?);
        for k in (0..m).rev() {
            let [x, y] = xy(q2p[&measurement_qubits[(m - k - 1) as usize]]);
            push(
                &mut head,
                "DETECTOR",
                &[rec(k + 1), rec(k + 1 + m)],
                &[x, y, 0.0],
            );
        }

        let mut body = cycle;
        push(&mut body, "SHIFT_COORDS", &[], &[0.0, 0.0, 1.0]);
        for k in (0..m).rev() {
            let [x, y] = xy(q2p[&measurement_qubits[(m - k - 1) as usize]]);
            let targets = [rec(k + 1), rec(k + 1 + m), rec(k + 1 + 2 * m)];
            push(&mut body, "DETECTOR", &targets, &[x, y, 0.0]);
        }

        let mut tail = Circuit::new();
        let basis = ['Z', 'X', 'Y'][(self.rounds % 3) as usize];
        self.measure(&mut tail, &data_qubits, basis);
        for mq in &measurement_qubits {
            let c = q2p[mq];
            let mut targets: Vec<u32> = deltas
                .iter()
                .map(|&delta| add(c, delta))
                .filter(|dq| p2q.contains_key(dq))
                .map(|dq| rec(nd - data_order[&dq]))
                .collect();
            let p = rec(nd + m - measure_order[&c]);
            // Depending on whether the last two rounds were XY, YZ or ZX, different
            // combinations equal the data measurements.
            match self.rounds % 3 {
                0 => targets.push(p),
                1 => targets.push(p + m),
                _ => targets.extend([p, p + m]),
            }
            targets.sort_unstable();
            let [x, y] = xy(c);
            push(&mut tail, "DETECTOR", &targets, &[x, y, 1.0]);
        }
        let mut obs: Vec<u32> = data_coords
            .iter()
            .filter(|q| q.1 == 0)
            .map(|q| rec(nd - data_order[q]))
            .collect();
        obs.sort_unstable();
        push(&mut tail, "OBSERVABLE_INCLUDE", &obs, &[0.0]);

        Gen::combine(head, &body, self.rounds - 2, &tail)
    }
}

struct Surface {
    data: BTreeSet<Coord>,
    xm: BTreeSet<Coord>,
    zm: BTreeSet<Coord>,
    x_order: [Coord; 4],
    z_order: [Coord; 4],
    x_obs: Vec<Coord>,
    z_obs: Vec<Coord>,
}
