//! A device and how often its parts fail, and the places on it where a circuit fails least.

use crate::native::on_qubits;
use crate::{CouplingMap, Routed, TwoQubitGate};
use rusq_core::{Gate, QuantumCircuit};
use std::collections::{BTreeMap, BTreeSet};

/// What [`for_device`](crate::for_device) needs to know about a device.
#[derive(Debug, Clone, PartialEq)]
pub struct Device {
    pub coupling_map: CouplingMap,
    pub two_qubit: TwoQubitGate,
    /// If they are known, circuits get the qubits and connections with the fewest errors.
    pub errors: Option<ErrorRates>,
}

/// How often the parts of a device fail: probabilities, as a calibration gives them.
///
/// What is missing here, or fails always, counts as broken. Gates on two qubits do not use
/// broken connections and broken qubits.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ErrorRates {
    /// An SX or X on a qubit. (RZ has no errors.)
    pub one_qubit: BTreeMap<usize, f64>,
    /// The measurement of a qubit.
    pub readout: BTreeMap<usize, f64>,
    /// The two-qubit gate on a connection, the smaller qubit first.
    pub two_qubit: BTreeMap<(usize, usize), f64>,
}

impl Device {
    /// A device whose error rates are not known.
    pub fn new(coupling_map: CouplingMap, two_qubit: TwoQubitGate) -> Self {
        Self {
            coupling_map,
            two_qubit,
            errors: None,
        }
    }

    /// The connections that work, between qubits that work.
    pub(crate) fn working_connections(&self) -> CouplingMap {
        let Some(errors) = &self.errors else {
            return self.coupling_map.clone();
        };
        let works = |error: Option<&f64>| error.is_some_and(|e| *e < 1.0);
        let mut map = CouplingMap::new(self.coupling_map.num_qubits);
        for a in 0..map.num_qubits {
            for b in self.coupling_map.neighbors(a) {
                if a < b
                    && works(errors.two_qubit.get(&(a, b)))
                    && [a, b].iter().all(|q| works(errors.one_qubit.get(q)))
                {
                    map.add_edge(a, b);
                }
            }
        }
        map
    }
}

impl ErrorRates {
    /// The probability that no gate and no measurement of a circuit fails, if `if` blocks
    /// always run. The circuit has to be translated for the device already. Errors of idle
    /// qubits are not in it.
    pub fn success(&self, circuit: &QuantumCircuit) -> f64 {
        (-self.loss_of(circuit)).exp()
    }

    pub(crate) fn loss_of(&self, circuit: &QuantumCircuit) -> f64 {
        self.loss(&Usage::of(circuit))
    }

    fn loss(&self, usage: &Usage) -> f64 {
        let qubits = usage.qubits.iter().map(|(&q, u)| self.qubit_loss(u, q));
        let pairs = usage.pairs.iter().map(|(&(a, b), n)| n * self.pair(a, b));
        qubits.sum::<f64>() + pairs.sum::<f64>()
    }

    /// If what is done to a qubit of a circuit happens on this qubit of the device.
    fn qubit_loss(&self, usage: &QubitUsage, q: usize) -> f64 {
        let gates = usage.gates * loss(self.one_qubit.get(&q));
        gates + usage.measurements * loss(self.readout.get(&q))
    }

    fn pair(&self, a: usize, b: usize) -> f64 {
        loss(self.two_qubit.get(&(a.min(b), a.max(b))))
    }
}

/// -ln(1 - error), so that losses can be added. What is broken has a large one, not an
/// infinite one, so that a circuit with fewer broken parts is still better.
fn loss(error: Option<&f64>) -> f64 {
    let error = error.copied().filter(|e| (0.0..=1.0).contains(e));
    -(1.0 - error.unwrap_or(1.0)).max(1e-9).ln()
}

/// How often a circuit uses each qubit and each connection.
#[derive(Default)]
struct Usage {
    qubits: BTreeMap<usize, QubitUsage>,
    pairs: BTreeMap<(usize, usize), f64>,
}

#[derive(Default)]
struct QubitUsage {
    gates: f64,
    measurements: f64,
}

impl Usage {
    fn of(circuit: &QuantumCircuit) -> Self {
        let mut usage = Self::default();
        usage.add(&circuit.instructions);
        usage
    }

    fn add(&mut self, gates: &[Gate]) {
        for gate in gates {
            match (gate, &gate.qubits()[..]) {
                (Gate::If { then_branch, .. }, _) => self.add(then_branch),
                (Gate::Barrier(_), _) => {}
                (Gate::Measure(..), &[q]) => {
                    self.qubits.entry(q).or_default().measurements += 1.0;
                }
                (Gate::SX(_) | Gate::X(_), &[q]) => {
                    self.qubits.entry(q).or_default().gates += 1.0;
                }
                (_, &[a, b]) => {
                    *self.pairs.entry((a.min(b), a.max(b))).or_default() += 1.0;
                    self.qubits.entry(a).or_default();
                    self.qubits.entry(b).or_default();
                }
                (_, on) => on.iter().for_each(|&q| {
                    self.qubits.entry(q).or_default();
                }),
            }
        }
    }
}

/// Moves a translated circuit, as it is, to the qubits where it fails least. Returns what is
/// lost there.
pub(crate) fn move_to_best_qubits(
    routed: &mut Routed,
    errors: &ErrorRates,
    map: &CouplingMap,
) -> f64 {
    let usage = Usage::of(&routed.circuit);
    let mut search = Search::new(&usage, errors, map);
    let now = errors.loss(&usage);
    search.best = now;
    search.run();
    let Some(places) = search.best_places else {
        return now;
    };
    // Qubits that do nothing get what is left.
    let mut free: BTreeSet<usize> = (0..map.num_qubits).collect();
    search.order.iter().zip(&places).for_each(|(_, p)| {
        free.remove(p);
    });
    let used: BTreeMap<usize, usize> = search.order.iter().map(|s| s.qubit).zip(places).collect();
    let mut free = free.into_iter();
    let to: Vec<usize> = (0..map.num_qubits)
        .map(|q| used.get(&q).copied().or_else(|| free.next()))
        .map(|p| p.expect("as many places as qubits"))
        .collect();
    for gate in &mut routed.circuit.instructions {
        *gate = on_qubits(gate, &to);
    }
    for layout in [&mut routed.initial_layout, &mut routed.final_layout] {
        layout.iter_mut().for_each(|q| *q = to[*q]);
    }
    search.best
}

/// Looks for a place for each qubit so that all gates stay on connections, with the smallest
/// loss: depth first, and back as soon as it cannot get better than the best so far.
struct Search<'a> {
    errors: &'a ErrorRates,
    neighbors: Vec<Vec<usize>>,
    order: Vec<Stop<'a>>,
    /// At least this much is lost from each stop on.
    at_least: Vec<f64>,
    places: Vec<usize>,
    used: Vec<bool>,
    best: f64,
    best_places: Option<Vec<usize>>,
    steps_left: usize,
}

struct Stop<'a> {
    qubit: usize,
    usage: &'a QubitUsage,
    /// Earlier stops with gates to this qubit, and how many.
    partners: Vec<(usize, f64)>,
}

/// How many places the search tries for each place of the first qubit.
const STEPS: usize = 1000;

impl<'a> Search<'a> {
    fn new(usage: &'a Usage, errors: &'a ErrorRates, map: &CouplingMap) -> Self {
        // Always next the qubit with the most gates to those before it.
        let mut order: Vec<Stop> = Vec::new();
        let mut to_go: BTreeMap<usize, Vec<(usize, f64)>> =
            usage.qubits.keys().map(|&q| (q, Vec::new())).collect();
        let total = |q: usize| -> f64 {
            let on = usage.pairs.iter().filter(|((a, b), _)| *a == q || *b == q);
            on.map(|(_, n)| n).sum()
        };
        let totals: BTreeMap<usize, f64> = to_go.keys().map(|&q| (q, total(q))).collect();
        while let Some(q) = to_go
            .iter()
            .map(|(&q, partners)| (partners.iter().map(|p| p.1).sum::<f64>(), totals[&q], q))
            .max_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)))
            .map(|(_, _, q)| q)
        {
            let partners = to_go.remove(&q).unwrap_or_default();
            for (&(a, b), &n) in &usage.pairs {
                let other = if a == q { b } else { a };
                if (a == q || b == q)
                    && let Some(partners) = to_go.get_mut(&other)
                {
                    partners.push((order.len(), n));
                }
            }
            order.push(Stop {
                qubit: q,
                usage: &usage.qubits[&q],
                partners,
            });
        }

        let neighbors: Vec<Vec<usize>> = (0..map.num_qubits).map(|q| map.neighbors(q)).collect();
        let pairs = (0..map.num_qubits).flat_map(|a| neighbors[a].iter().map(move |&b| (a, b)));
        let best_pair = pairs
            .map(|(a, b)| errors.pair(a, b))
            .fold(f64::INFINITY, f64::min);
        let mut at_least = vec![0.0];
        for stop in order.iter().rev() {
            let places = (0..map.num_qubits).map(|p| errors.qubit_loss(stop.usage, p));
            let gates: f64 = stop.partners.iter().map(|(_, n)| n * best_pair).sum();
            let rest = at_least[at_least.len() - 1];
            at_least.push(rest + gates + places.fold(f64::INFINITY, f64::min));
        }
        at_least.reverse();
        Self {
            errors,
            neighbors,
            order,
            at_least,
            places: Vec::new(),
            used: vec![false; map.num_qubits],
            best: f64::INFINITY,
            best_places: None,
            steps_left: 0,
        }
    }

    fn run(&mut self) {
        if self.order.is_empty() {
            return;
        }
        for (loss, place) in self.candidates() {
            self.steps_left = STEPS;
            self.enter(place, loss);
        }
    }

    /// The places for the next qubit, the best first, with what is lost by them.
    fn candidates(&self) -> Vec<(f64, usize)> {
        let stop = &self.order[self.places.len()];
        let all: Vec<usize>;
        let near = match stop.partners.first() {
            Some(&(k, _)) => &self.neighbors[self.places[k]],
            None => {
                all = (0..self.used.len()).collect();
                &all
            }
        };
        let mut out = Vec::new();
        for &p in near.iter().filter(|p| !self.used[**p]) {
            let partners = stop.partners.iter().map(|&(k, n)| (self.places[k], n));
            if partners
                .clone()
                .all(|(o, _)| self.neighbors[o].contains(&p))
            {
                let gates: f64 = partners.map(|(o, n)| n * self.errors.pair(o, p)).sum();
                out.push((gates + self.errors.qubit_loss(stop.usage, p), p));
            }
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        out
    }

    /// Puts the next qubit here and looks for places for those after it.
    fn enter(&mut self, place: usize, loss: f64) {
        if self.steps_left == 0 || loss + self.at_least[self.places.len() + 1] >= self.best {
            return;
        }
        self.steps_left -= 1;
        self.places.push(place);
        self.used[place] = true;
        if self.places.len() == self.order.len() {
            self.best = loss;
            self.best_places = Some(self.places.clone());
        } else {
            for (more, next) in self.candidates() {
                self.enter(next, loss + more);
            }
        }
        self.used[place] = false;
        self.places.pop();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::seq::SliceRandom;
    use rand::{Rng, SeedableRng};

    /// All gates stay on connections, also if one gate without a connection would look better
    /// than many gates on bad connections.
    #[test]
    fn only_on_connections() {
        // A ring with many errors, and a line with few.
        let mut map = CouplingMap::new(8);
        let mut errors = ErrorRates::default();
        for (a, b, error) in [
            (0, 1, 0.5),
            (1, 2, 0.5),
            (2, 3, 0.5),
            (0, 3, 0.5),
            (4, 5, 0.001),
            (5, 6, 0.001),
            (6, 7, 0.001),
        ] {
            map.add_edge(a, b);
            errors.two_qubit.insert((a, b), error);
        }
        let mut circuit = QuantumCircuit::new();
        circuit.add_register("q", 8);
        for _ in 0..100 {
            circuit.cz(0, 1);
            circuit.cz(1, 2);
            circuit.cz(2, 3);
        }
        let mut routed = Routed {
            circuit: circuit.clone(),
            initial_layout: vec![0, 1, 2, 3],
            final_layout: vec![0, 1, 2, 3],
        };
        let mut ring = routed.clone();
        ring.circuit.cz(0, 3);
        move_to_best_qubits(&mut routed, &errors, &map);
        move_to_best_qubits(&mut ring, &errors, &map);
        assert!(routed.initial_layout.iter().all(|&q| q >= 4));
        assert!(ring.initial_layout.iter().all(|&q| q < 4));
    }

    /// For large circuits the search ends before it has seen everything. If the best it has
    /// found is worse than the places now, the circuit stays.
    #[test]
    fn never_worse_than_before() {
        let mut rng = StdRng::seed_from_u64(1);
        let map = CouplingMap::grid(7, 7);
        let neighbors = |a| map.neighbors(a).into_iter().map(move |b| (a, b));
        let mut edges: Vec<(usize, usize)> = (0..49).flat_map(neighbors).collect();
        edges.retain(|(a, b)| a < b);
        let here: Vec<usize> = (0..49).collect();
        let mut stayed = 0;
        for _ in 0..20 {
            // The connections of the circuit are the good ones.
            edges.shuffle(&mut rng);
            let mut errors = ErrorRates::default();
            errors.one_qubit.extend((0..49).map(|q| (q, 1e-4)));
            errors.readout.extend((0..49).map(|q| (q, 1e-2)));
            let mut circuit = QuantumCircuit::new();
            circuit.add_register("q", 49);
            for (k, &(a, b)) in edges.iter().enumerate() {
                let error = if k < 45 { 0.003 } else { 0.01 };
                errors
                    .two_qubit
                    .insert((a, b), error * rng.gen_range(0.5..2.0));
                if k < 45 {
                    circuit.cz(a, b);
                }
            }
            let mut routed = Routed {
                circuit: circuit.clone(),
                initial_layout: here.clone(),
                final_layout: here.clone(),
            };
            let before = errors.loss_of(&circuit);
            let after = move_to_best_qubits(&mut routed, &errors, &map);
            assert!((errors.loss_of(&routed.circuit) - after).abs() < 1e-9);
            assert!(after <= before + 1e-12, "{before} {after}");
            stayed += usize::from(routed.initial_layout == here);
            // The layout says where each gate went.
            for (old, new) in circuit
                .instructions
                .iter()
                .zip(&routed.circuit.instructions)
            {
                assert_eq!(on_qubits(old, &routed.initial_layout), *new);
            }
        }
        assert!(stayed > 0);
    }
}
