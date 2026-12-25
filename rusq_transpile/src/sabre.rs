//! Where the qubits of a circuit start on a device, and SWAPs that bring them together.
//!
//! The algorithm is SABRE (Li, Ding, Xie 2019, arXiv:1809.02573) with ideas of LightSABRE
//! (Zou et al. 2024, arXiv:2409.08368), which is what Qiskit uses: scores relative to no
//! swap, many trials of which the best counts, a way out of dead ends, and `if` blocks that
//! end as they began.

use crate::native::on_qubits;
use crate::{CouplingMap, TranspilerPass, check_size};
use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use rusq_core::{Gate, QuantumCircuit, Register, RusqError, VirtualQubit};
use std::collections::{BTreeSet, VecDeque};

/// Chooses where the qubits start and inserts `SWAP` gates, so that every two-qubit gate
/// acts on connected qubits.
///
/// The result is a circuit on the qubits of the device: one register `q` with all of them.
/// Measurements write into the same bits as before. Inside of an `if` the SWAPs are undone at
/// its end. The same circuit gives the same result every time.
///
/// Gates on three or more qubits (`CCX`, `cswap`, …) are an error: translate them into gates
/// on two qubits first, with [`NativeGates`](crate::NativeGates).
/// ([`for_device`](crate::for_device) does all of it.)
pub struct SabreRouter {
    pub coupling_map: CouplingMap,
    /// The qubit of the device on which each qubit of the circuit starts. `None`: as they
    /// are if all gates can run like that, else the router looks for good places.
    pub layout: Option<Vec<usize>>,
    /// More trials take longer and need fewer SWAPs.
    pub trials: usize,
    pub seed: u64,
}

/// A circuit on the qubits of a device.
#[derive(Debug, Clone)]
pub struct Routed {
    pub circuit: QuantumCircuit,
    /// The qubit of the device on which each qubit of the circuit starts.
    pub initial_layout: Vec<usize>,
    /// And where it is at the end.
    pub final_layout: Vec<usize>,
}

impl TranspilerPass for SabreRouter {
    fn name(&self) -> &str {
        "SabreRouter"
    }

    fn run(&self, circuit: QuantumCircuit) -> Result<QuantumCircuit, RusqError> {
        Ok(self.route(&circuit)?.circuit)
    }
}

impl SabreRouter {
    /// With 20 trials, and a layout of its own choice.
    pub fn new(coupling_map: CouplingMap) -> Self {
        Self {
            coupling_map,
            layout: None,
            trials: 20,
            seed: 0,
        }
    }

    /// Like `run`, and says where the qubits are.
    pub fn route(&self, circuit: &QuantumCircuit) -> Result<Routed, RusqError> {
        let best = self.routes(circuit, 1)?.pop();
        Ok(best.expect("there is at least one trial"))
    }

    /// The best results, at most `num` of them, the best first.
    pub(crate) fn routes(
        &self,
        circuit: &QuantumCircuit,
        num: usize,
    ) -> Result<Vec<Routed>, RusqError> {
        circuit.validate()?;
        check_size(circuit, &self.coupling_map)?;
        let device = Connections::new(&self.coupling_map);
        let (gates, measurements) = final_measurements(circuit);
        let graph = Graph::new(&gates, circuit.num_qubits, circuit.num_bits)?;

        let given = match &self.layout {
            Some(layout) => Some(Layout::given(layout, circuit.num_qubits, &device)?),
            None => {
                let as_it_is = Layout::new((0..device.size).collect());
                let fits = |&(a, b): &(usize, usize)| device.distance(a, b) == 1;
                let fits = graph.pairs.iter().all(fits);
                fits.then_some(as_it_is)
            }
        };
        let trials = self.trials.max(1);
        let starts = match given {
            Some(layout) => {
                let apart = |&&(a, b): &&(usize, usize)| {
                    device.distance(layout.v_to_p[a], layout.v_to_p[b]) == APART
                };
                if let Some(&(a, b)) = graph.pairs.iter().find(apart) {
                    return Err(RusqError::NotConnected(layout.v_to_p[a], layout.v_to_p[b]));
                }
                // Without swaps all trials are the same.
                let fits = |&(a, b): &(usize, usize)| {
                    device.distance(layout.v_to_p[a], layout.v_to_p[b]) == 1
                };
                let trials = if graph.pairs.iter().all(fits) {
                    1
                } else {
                    trials
                };
                vec![layout; trials]
            }
            None => self.layouts(&graph, &device, circuit.num_qubits, trials)?,
        };
        let results: Vec<Route> = starts
            .par_iter()
            .enumerate()
            .map(|(k, start)| {
                let seed = self.seed.wrapping_add(k as u64);
                route(&graph, &device, start.clone(), seed)
            })
            .collect();
        let mut best: Vec<usize> = (0..results.len()).collect();
        best.sort_by_key(|&k| results[k].cost);
        best.truncate(num);

        let places = |layout: &Layout| layout.v_to_p[..circuit.num_qubits].to_vec();
        let routed = best.into_iter().map(|k| {
            let mut out = Vec::with_capacity(circuit.instructions.len());
            let mut layout = starts[k].clone();
            write(&results[k].steps, &graph, &gates, &mut layout, &mut out);
            let last = measurements.iter();
            out.extend(last.map(|gate| on_qubits(gate, &layout.v_to_p)));
            let mut routed = circuit.clone();
            routed.instructions = out;
            routed.num_qubits = device.size;
            routed.registers = vec![Register {
                name: "q".into(),
                size: device.size,
                offset: 0,
            }];
            Routed {
                circuit: routed,
                initial_layout: places(&starts[k]),
                final_layout: places(&layout),
            }
        });
        Ok(routed.collect())
    }

    /// Good places to start from.
    fn layouts(
        &self,
        graph: &Graph,
        device: &Connections,
        num_qubits: usize,
        trials: usize,
    ) -> Result<Vec<Layout>, RusqError> {
        let groups = graph.groups(num_qubits);
        // If no swap is needed at all, there is nothing better.
        let perfect = (0..trials).into_par_iter().find_map_first(|k| {
            let mut rng = StdRng::seed_from_u64(self.seed.wrapping_add(k as u64));
            perfect_layout(graph, device, num_qubits, &mut rng)
        });
        if let Some(layout) = perfect {
            return Ok(vec![layout]);
        }
        let backwards = graph.backwards();
        (0..trials)
            .into_par_iter()
            .map(|k| {
                let seed = self.seed.wrapping_add(k as u64);
                let mut rng = StdRng::seed_from_u64(seed);
                let mut layout = random_layout(&groups, device, &mut rng)?;
                // The end of a route is a good start for the way back.
                for _ in 0..ITERATIONS {
                    layout = route(graph, device, layout, seed).end;
                    layout = route(&backwards, device, layout, seed).end;
                }
                Ok(layout)
            })
            .collect()
    }
}

/// How often the circuit is routed forwards and backwards to find a layout.
const ITERATIONS: usize = 16;

// ------------------------------------------------------------------- the device

/// The distance of qubits without a connection over any number of others.
const APART: u32 = u32::MAX;

struct Connections {
    size: usize,
    neighbors: Vec<Vec<usize>>,
    /// `size` rows of `size` distances.
    distances: Vec<u32>,
}

impl Connections {
    fn new(map: &CouplingMap) -> Self {
        let size = map.num_qubits;
        let neighbors: Vec<Vec<usize>> = (0..size).map(|q| map.neighbors(q)).collect();
        let mut distances = vec![APART; size * size];
        for (start, row) in distances.chunks_mut(size.max(1)).enumerate() {
            row[start] = 0;
            let mut queue = VecDeque::from([start]);
            while let Some(q) = queue.pop_front() {
                for &next in &neighbors[q] {
                    if row[next] == APART {
                        row[next] = row[q] + 1;
                        queue.push_back(next);
                    }
                }
            }
        }
        Self {
            size,
            neighbors,
            distances,
        }
    }

    fn distance(&self, a: usize, b: usize) -> u32 {
        self.distances[a * self.size + b]
    }
}

/// Where each qubit of the circuit is on the device, and the other way round. Both have the
/// size of the device: the numbers after the last qubit of the circuit stand for idle qubits.
#[derive(Clone, Debug, PartialEq)]
struct Layout {
    v_to_p: Vec<usize>,
    p_to_v: Vec<usize>,
}

impl Layout {
    fn new(v_to_p: Vec<usize>) -> Self {
        let mut p_to_v = vec![0; v_to_p.len()];
        for (v, &p) in v_to_p.iter().enumerate() {
            p_to_v[p] = v;
        }
        Self { v_to_p, p_to_v }
    }

    /// Fills up a layout from the user with the qubits that are left.
    fn given(places: &[usize], num_qubits: usize, device: &Connections) -> Result<Self, RusqError> {
        let mut free: BTreeSet<usize> = (0..device.size).collect();
        if places.len() != num_qubits || !places.iter().all(|p| free.remove(p)) {
            return Err(RusqError::InvalidLayout(format!(
                "{places:?} is not a different qubit of the device (it has {}) for each of the \
                 {num_qubits} qubits of the circuit",
                device.size
            )));
        }
        Ok(Self::new(places.iter().copied().chain(free).collect()))
    }

    fn swap(&mut self, [p, q]: [usize; 2]) {
        self.p_to_v.swap(p, q);
        self.v_to_p[self.p_to_v[p]] = p;
        self.v_to_p[self.p_to_v[q]] = q;
    }
}

// ------------------------------------------------------------------- the circuit

/// Measurements after which nothing happens to the qubit and the bit, apart from the rest.
/// They stay at the end: a swap of a measured qubit would only cost time.
fn final_measurements(circuit: &QuantumCircuit) -> (Vec<Gate>, Vec<Gate>) {
    let mut used = vec![false; circuit.num_qubits + circuit.num_bits];
    let (mut rest, mut last) = (Vec::new(), Vec::new());
    for gate in circuit.instructions.iter().rev() {
        let wires = wires(gate, circuit.num_qubits);
        if matches!(gate, Gate::Measure(..) | Gate::Barrier(_)) && wires.iter().all(|&w| !used[w]) {
            last.push(gate.clone());
        } else {
            wires.iter().for_each(|&w| used[w] = true);
            rest.push(gate.clone());
        }
    }
    rest.reverse();
    last.reverse();
    (rest, last)
}

/// The gates of a circuit and which of them have to wait for which others.
struct Graph {
    /// Gates (as numbers in the list of instructions) that wait for nothing.
    first: Vec<usize>,
    nodes: Vec<Node>,
    /// All pairs of qubits with a gate, also inside of `if` blocks.
    pairs: BTreeSet<(usize, usize)>,
}

struct Node {
    kind: Kind,
    /// These can run as soon as the node can.
    gates: Vec<usize>,
    next: Vec<usize>,
    /// For how many other nodes it waits.
    waits_for: usize,
}

enum Kind {
    /// Gates on two qubits, which have to be connected.
    Pair(usize, usize),
    /// An `if` with gates on several pairs of qubits.
    Block(Graph),
    /// Can run anywhere.
    Free,
}

impl Graph {
    fn new(gates: &[Gate], num_qubits: usize, num_bits: usize) -> Result<Self, RusqError> {
        let mut graph = Self {
            first: Vec::new(),
            nodes: Vec::new(),
            pairs: BTreeSet::new(),
        };
        // The last node on each qubit and each bit.
        let mut last: Vec<Option<usize>> = vec![None; num_qubits + num_bits];
        for (i, gate) in gates.iter().enumerate() {
            let kind = match gate {
                Gate::If { then_branch, .. } => {
                    let body = Self::new(then_branch, num_qubits, num_bits)?;
                    match (body.pairs.len(), body.pairs.first()) {
                        (0, _) => Kind::Free,
                        (1, Some(&(a, b))) => Kind::Pair(a, b),
                        _ => {
                            graph.pairs.extend(&body.pairs);
                            Kind::Block(body)
                        }
                    }
                }
                gate if gate.is_unitary() => match gate.qubits()[..] {
                    [_] => Kind::Free,
                    [a, b] => Kind::Pair(a.min(b), a.max(b)),
                    _ => {
                        let name = gate.name();
                        return Err(RusqError::UnsupportedGate(format!(
                            "{name} (route after NativeGates)"
                        )));
                    }
                },
                _ => Kind::Free,
            };
            if let Kind::Pair(a, b) = kind {
                graph.pairs.insert((a, b));
            }

            let wires = wires(gate, num_qubits);
            let before: BTreeSet<Option<usize>> = wires.iter().map(|&w| last[w]).collect();
            if before.len() <= 1 {
                // Nothing between this gate and the last node on all of its qubits.
                match (before.first().copied().flatten(), &kind) {
                    (None, Kind::Free) => {
                        graph.first.push(i);
                        continue;
                    }
                    (Some(k), Kind::Free) => {
                        graph.nodes[k].gates.push(i);
                        continue;
                    }
                    (Some(k), Kind::Pair(a, b)) => {
                        if matches!(graph.nodes[k].kind, Kind::Pair(c, d) if (c, d) == (*a, *b)) {
                            graph.nodes[k].gates.push(i);
                            continue;
                        }
                    }
                    _ => {}
                }
            }
            let new = graph.nodes.len();
            for &k in before.iter().flatten() {
                graph.nodes[k].next.push(new);
            }
            graph.nodes.push(Node {
                kind,
                gates: vec![i],
                next: Vec::new(),
                waits_for: before.iter().flatten().count(),
            });
            for w in wires {
                last[w] = Some(new);
            }
        }
        Ok(graph)
    }

    /// The nodes in the other direction, without their gates.
    fn backwards(&self) -> Self {
        let mut nodes: Vec<Node> = self
            .nodes
            .iter()
            .map(|node| Node {
                kind: match node.kind {
                    Kind::Pair(a, b) => Kind::Pair(a, b),
                    _ => Kind::Free,
                },
                gates: Vec::new(),
                next: Vec::new(),
                waits_for: node.next.len(),
            })
            .collect();
        for (k, node) in self.nodes.iter().enumerate() {
            for &next in &node.next {
                nodes[next].next.push(k);
            }
        }
        Self {
            first: Vec::new(),
            nodes,
            pairs: self.pairs.clone(),
        }
    }

    /// The qubits, in groups that have gates with each other.
    fn groups(&self, num_qubits: usize) -> Vec<Vec<usize>> {
        let mut map = CouplingMap::new(num_qubits);
        self.pairs.iter().for_each(|&(a, b)| map.add_edge(a, b));
        connected_groups(&Connections::new(&map))
    }
}

/// The qubits and bits of a gate, the bits after all qubits.
fn wires(gate: &Gate, num_qubits: usize) -> BTreeSet<usize> {
    match gate {
        Gate::If {
            condition,
            then_branch,
        } => {
            let body = then_branch.iter().flat_map(|g| wires(g, num_qubits));
            body.chain([num_qubits + condition.0.0]).collect()
        }
        Gate::Measure(q, bit) => BTreeSet::from([q.0, num_qubits + bit.0]),
        Gate::Barrier(qubits) if qubits.is_empty() => (0..num_qubits).collect(),
        gate => gate.qubits().into_iter().collect(),
    }
}

// ------------------------------------------------------------------- layouts

/// Groups of qubits that are connected, the largest first.
fn connected_groups(device: &Connections) -> Vec<Vec<usize>> {
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for q in 0..device.size {
        match groups
            .iter_mut()
            .find(|g| device.distance(g[0], q) != APART)
        {
            Some(group) => group.push(q),
            None => groups.push(vec![q]),
        }
    }
    groups.sort_by_key(|g| std::cmp::Reverse(g.len()));
    groups
}

/// Places at random, but each group of the circuit in one connected part of the device.
fn random_layout(
    groups: &[Vec<usize>],
    device: &Connections,
    rng: &mut StdRng,
) -> Result<Layout, RusqError> {
    let mut free = connected_groups(device);
    free.iter_mut().for_each(|part| part.shuffle(rng));
    let num_qubits = groups.iter().map(Vec::len).sum();
    let mut places = vec![0; num_qubits];
    for group in groups {
        let part = free.iter_mut().find(|part| part.len() >= group.len());
        let part = part.ok_or_else(|| {
            RusqError::InvalidLayout(format!(
                "{} qubits that have gates with each other need as many connected qubits of \
                 the device, which are not left",
                group.len()
            ))
        })?;
        for &v in group {
            places[v] = part.pop().expect("the part is large enough");
        }
    }
    places.extend(free.into_iter().flatten());
    Ok(Layout::new(places))
}

/// How many places `perfect_layout` tries before it gives up.
const MAX_PLACES: usize = 20_000;

/// Places where every gate can run without a swap, if the search finds them.
fn perfect_layout(
    graph: &Graph,
    device: &Connections,
    num_qubits: usize,
    rng: &mut StdRng,
) -> Option<Layout> {
    let mut partners = vec![Vec::new(); num_qubits];
    for &(a, b) in &graph.pairs {
        partners[a].push(b);
        partners[b].push(a);
    }
    // Every qubit after one of its partners, if it has any.
    let mut order: Vec<(usize, Option<usize>)> = Vec::new();
    let mut seen = vec![false; num_qubits];
    let mut starts: Vec<usize> = (0..num_qubits).collect();
    starts.shuffle(rng);
    starts.sort_by_key(|&v| std::cmp::Reverse(partners[v].len()));
    for start in starts {
        let mut stack = vec![(start, None)];
        while let Some((v, from)) = stack.pop() {
            if !std::mem::replace(&mut seen[v], true) {
                order.push((v, from));
                partners[v].shuffle(rng);
                stack.extend(partners[v].iter().map(|&next| (next, Some(v))));
            }
        }
    }

    let mut place = vec![APART as usize; num_qubits];
    let mut used = vec![false; device.size];
    let mut anywhere: Vec<usize> = (0..device.size).collect();
    anywhere.shuffle(rng);
    // For each qubit so far the places that are left to try.
    let mut left: Vec<Vec<usize>> = Vec::new();
    let mut tries = 0;
    loop {
        if left.len() == order.len() {
            let free = (0..device.size).filter(|p| !used[*p]);
            return Some(Layout::new(place.iter().copied().chain(free).collect()));
        }
        let (v, from) = order[left.len()];
        let fits = |p: usize| {
            let placed = partners[v].iter().map(|&w| place[w]);
            !used[p]
                && device.neighbors[p].len() >= partners[v].len()
                && placed
                    .filter(|&w| w != APART as usize)
                    .all(|w| device.distance(p, w) == 1)
        };
        let around = from.map_or(&anywhere, |w| &device.neighbors[place[w]]);
        let mut places: Vec<usize> = around.iter().copied().filter(|&p| fits(p)).collect();
        // The best last: places with few free neighbors, which are hard to reach later.
        let free = |p: usize| device.neighbors[p].iter().filter(|n| !used[**n]).count();
        places.shuffle(rng);
        places.sort_by_key(|&p| std::cmp::Reverse(free(p)));
        left.push(places);
        // The next place for the last qubit that has one left.
        loop {
            let (v, _) = order[left.len() - 1];
            if place[v] != APART as usize {
                used[place[v]] = false;
                place[v] = APART as usize;
            }
            tries += 1;
            if tries > MAX_PLACES {
                return None;
            }
            match left.last_mut().and_then(Vec::pop) {
                Some(p) => {
                    place[v] = p;
                    used[p] = true;
                    break;
                }
                None => {
                    left.pop();
                    if left.is_empty() {
                        return None;
                    }
                }
            }
        }
    }
}

// ------------------------------------------------------------------- the search

enum Step {
    Swap([usize; 2]),
    Node(usize),
    /// An `if` block and the way through it, at the end of which the layout is as before.
    Block(usize, Vec<Step>),
}

struct Route {
    steps: Vec<Step>,
    /// About how many CX the swaps need.
    cost: usize,
    end: Layout,
}

/// The number of CX of a swap on its own.
const SWAP: usize = 3;
/// How much better a swap is that needs only one CX more, in steps between qubits.
const CHEAP: f64 = 0.5;
/// The weight of later gates against those that wait for a swap now.
const LATER: f64 = 0.5;
/// How many later gates count.
const NUM_LATER: usize = 20;
/// Swaps with qubits that have just moved cost a little more. The number of gates is the same
/// without this, but the search takes a quarter longer.
const DECAY: f64 = 0.001;
const DECAY_RESET: usize = 5;

fn route(graph: &Graph, device: &Connections, layout: Layout, seed: u64) -> Route {
    let mut search = Search::new(graph, device, layout, seed);
    let start = (0..graph.nodes.len()).filter(|&k| graph.nodes[k].waits_for == 0);
    search.run_nodes(start.collect());
    while !search.front.is_empty() {
        search.look_ahead();
        search.bring_together();
    }
    Route {
        steps: search.steps,
        cost: search.cost,
        end: search.layout,
    }
}

struct Search<'a> {
    graph: &'a Graph,
    device: &'a Connections,
    layout: Layout,
    waits_for: Vec<usize>,
    /// Nodes that wait only for their qubits to be connected.
    front: Vec<usize>,
    /// The partner of each qubit in the front.
    now: Vec<Option<usize>>,
    /// The partners of each qubit in the gates after the front.
    later: Vec<Vec<usize>>,
    rng: StdRng,
    steps: Vec<Step>,
    cost: usize,
    /// The other qubit of the last gate or swap on each qubit, or the qubit itself.
    partner: Vec<usize>,
    seed: u64,
}

impl<'a> Search<'a> {
    fn new(graph: &'a Graph, device: &'a Connections, layout: Layout, seed: u64) -> Self {
        Self {
            graph,
            device,
            layout,
            waits_for: graph.nodes.iter().map(|n| n.waits_for).collect(),
            front: Vec::new(),
            now: vec![None; device.size],
            later: vec![Vec::new(); device.size],
            rng: StdRng::seed_from_u64(seed),
            steps: Vec::new(),
            cost: 0,
            partner: (0..device.size).collect(),
            seed,
        }
    }

    fn is_connected(&self, a: usize, b: usize) -> bool {
        self.distance(a, b) == 1
    }

    /// The distance of two qubits of the circuit.
    fn distance(&self, a: usize, b: usize) -> u32 {
        let places = &self.layout.v_to_p;
        self.device.distance(places[a], places[b])
    }

    /// Runs these nodes and all that can run after them.
    fn run_nodes(&mut self, mut ready: VecDeque<usize>) {
        while let Some(k) = ready.pop_front() {
            let step = match &self.graph.nodes[k].kind {
                &Kind::Pair(a, b) if !self.is_connected(a, b) => {
                    self.front.push(k);
                    self.now[a] = Some(b);
                    self.now[b] = Some(a);
                    continue;
                }
                Kind::Block(body) => {
                    let mut inner = route(body, self.device, self.layout.clone(), self.seed);
                    let swaps = inner.steps.iter().filter_map(|step| match step {
                        Step::Swap(swap) => Some(Step::Swap(*swap)),
                        _ => None,
                    });
                    let undo: Vec<Step> = swaps.collect();
                    self.cost += inner.cost + SWAP * undo.len();
                    inner.steps.extend(undo.into_iter().rev());
                    Step::Block(k, inner.steps)
                }
                &Kind::Pair(a, b) => {
                    self.partner[a] = b;
                    self.partner[b] = a;
                    Step::Node(k)
                }
                Kind::Free => Step::Node(k),
            };
            self.steps.push(step);
            for &next in &self.graph.nodes[k].next {
                self.waits_for[next] -= 1;
                if self.waits_for[next] == 0 {
                    ready.push_back(next);
                }
            }
        }
    }

    /// Finds the gates that come after the front.
    fn look_ahead(&mut self) {
        self.later.iter_mut().for_each(Vec::clear);
        let mut changed = Vec::new();
        let mut queue: VecDeque<usize> = self.front.iter().copied().collect();
        let mut found = 0;
        while let Some(k) = queue.pop_front() {
            for &next in &self.graph.nodes[k].next {
                self.waits_for[next] -= 1;
                changed.push(next);
                if self.waits_for[next] == 0 && found < NUM_LATER {
                    if let Kind::Pair(a, b) = self.graph.nodes[next].kind {
                        self.later[a].push(b);
                        self.later[b].push(a);
                        found += 1;
                    }
                    queue.push_back(next);
                }
            }
        }
        for k in changed {
            self.waits_for[k] += 1;
        }
    }

    /// Swaps until a gate of the front can run, and runs it.
    fn bring_together(&mut self) {
        let first_swap = self.steps.len();
        let mut decay = vec![1.0; self.device.size];
        let before = (self.cost, self.partner.clone());
        let mut ready = Vec::new();
        while ready.is_empty() {
            let num_swaps = self.steps.len() - first_swap;
            if num_swaps > 10 * self.device.size {
                self.shortest_way(first_swap, &before);
            } else {
                if num_swaps.is_multiple_of(DECAY_RESET) {
                    decay.fill(1.0);
                }
                let swap = self.best_swap(&decay);
                swap.iter().for_each(|p| decay[*p] += DECAY);
                self.swap(swap);
            }
            let nodes = &self.graph.nodes;
            let runs = |k: &usize| match nodes[*k].kind {
                Kind::Pair(a, b) => self.is_connected(a, b),
                _ => true,
            };
            ready = self.front.iter().copied().filter(runs).collect();
        }
        self.front.retain(|k| !ready.contains(k));
        for &k in &ready {
            if let Kind::Pair(a, b) = self.graph.nodes[k].kind {
                self.now[a] = None;
                self.now[b] = None;
            }
        }
        self.run_nodes(ready.into());
    }

    /// A swap right after a gate on the same qubits needs only one CX more than the gate.
    fn is_cheap(&self, v: usize, w: usize) -> bool {
        self.partner[v] == w && self.partner[w] == v
    }

    fn swap(&mut self, swap: [usize; 2]) {
        let [v, w] = swap.map(|p| self.layout.p_to_v[p]);
        self.cost += if self.is_cheap(v, w) { 1 } else { SWAP };
        (self.partner[v], self.partner[w]) = (w, v);
        self.layout.swap(swap);
        self.steps.push(Step::Swap(swap));
    }

    /// The swap after which the gates of the front, and those after it, are closest.
    fn best_swap(&mut self, decay: &[f64]) -> [usize; 2] {
        let mut total = 0.0;
        let mut num_later = 0;
        let mut later = 0.0;
        for (a, partners) in self.later.iter().enumerate() {
            num_later += partners.len();
            later += partners.iter().map(|b| self.distance(a, *b)).sum::<u32>() as f64;
        }
        let weight = LATER * self.front.len() as f64 / (num_later as f64 / 2.0).max(1.0);
        total += weight * later / 2.0;
        for &k in &self.front {
            if let Kind::Pair(a, b) = self.graph.nodes[k].kind {
                total += self.distance(a, b) as f64;
            }
        }

        let mut best = Vec::new();
        let mut best_score = f64::INFINITY;
        for (v, partner) in self.now.iter().enumerate() {
            if partner.is_none() {
                continue;
            }
            let p = self.layout.v_to_p[v];
            for &q in &self.device.neighbors[p] {
                let w = self.layout.p_to_v[q];
                if self.now[w].is_some() && w < v {
                    continue;
                }
                let gain = self.moved(v, w, q, weight) + self.moved(w, v, p, weight);
                let bonus = if self.is_cheap(v, w) { CHEAP } else { 0.0 };
                let score = (total + gain) * decay[p].max(decay[q]) - bonus;
                if score < best_score - 1e-10 {
                    best_score = score;
                    best.clear();
                }
                if score <= best_score + 1e-10 {
                    best.push([p, q]);
                }
            }
        }
        best[self.rng.gen_range(0..best.len())]
    }

    /// How much farther the partners of `v` are if it moves to `to`, in exchange with `other`.
    fn moved(&self, v: usize, other: usize, to: usize, weight: f64) -> f64 {
        let from = self.layout.v_to_p[v];
        let change = |partner: &usize| match *partner == other {
            true => 0.0,
            false => {
                let at = self.layout.v_to_p[*partner];
                self.device.distance(at, to) as f64 - self.device.distance(at, from) as f64
            }
        };
        let now: f64 = self.now[v].iter().map(change).sum();
        now + weight * self.later[v].iter().map(change).sum::<f64>()
    }

    /// The way out if the scores lead in circles: takes back all swaps since `first`, and
    /// brings the closest pair of the front together.
    fn shortest_way(&mut self, first: usize, before: &(usize, Vec<usize>)) {
        while self.steps.len() > first {
            if let Some(Step::Swap(swap)) = self.steps.pop() {
                self.layout.swap(swap);
            }
        }
        (self.cost, self.partner) = before.clone();
        let pairs = self.front.iter().map(|&k| match self.graph.nodes[k].kind {
            Kind::Pair(a, b) => (self.distance(a, b), a, b),
            _ => unreachable!("only pairs wait in the front"),
        });
        let (_, a, b) = pairs.min().expect("the front is not empty");
        while !self.is_connected(a, b) {
            let (p, goal) = (self.layout.v_to_p[a], self.layout.v_to_p[b]);
            let closer =
                |q: &&usize| self.device.distance(**q, goal) < self.device.distance(p, goal);
            let next = self.device.neighbors[p].iter().find(closer);
            let next = *next.expect("the qubits of a gate are in one part of the device");
            self.swap([p, next]);
        }
    }
}

/// Writes the gates and swaps on the qubits of the device.
fn write(steps: &[Step], graph: &Graph, gates: &[Gate], layout: &mut Layout, out: &mut Vec<Gate>) {
    out.extend(
        graph
            .first
            .iter()
            .map(|&i| on_qubits(&gates[i], &layout.v_to_p)),
    );
    for step in steps {
        let gates_of_node = match step {
            Step::Swap([p, q]) => {
                out.push(Gate::SWAP(VirtualQubit(*p), VirtualQubit(*q)));
                layout.swap([*p, *q]);
                continue;
            }
            Step::Node(k) => &graph.nodes[*k].gates[..],
            Step::Block(k, inner) => {
                let node = &graph.nodes[*k];
                if let (
                    Kind::Block(body),
                    Gate::If {
                        condition,
                        then_branch,
                    },
                ) = (&node.kind, &gates[node.gates[0]])
                {
                    let mut branch = Vec::new();
                    write(inner, body, then_branch, layout, &mut branch);
                    out.push(Gate::If {
                        condition: *condition,
                        then_branch: branch,
                    });
                }
                &node.gates[1..]
            }
        };
        out.extend(
            gates_of_node
                .iter()
                .map(|&i| on_qubits(&gates[i], &layout.v_to_p)),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_shortest_way_out() {
        let device = Connections::new(&CouplingMap::linear(8));
        let q = VirtualQubit;
        let gates = [Gate::CX(q(0), q(5)), Gate::CX(q(7), q(3))];
        let graph = Graph::new(&gates, 8, 0).unwrap();
        let layout = Layout::new((0..8).collect());
        let mut search = Search::new(&graph, &device, layout.clone(), 0);
        search.run_nodes(VecDeque::from([0, 1]));
        search.swap([6, 7]);
        let before = (search.cost, search.partner.clone());
        for swap in [[1, 2], [4, 5], [2, 3], [2, 3]] {
            search.swap(swap);
        }
        // The last swap is on the same qubits as the one before it.
        assert_eq!(search.cost, 4 * SWAP + 1);
        search.shortest_way(1, &before);
        // Qubits 3 and 7 are closer than 0 and 5; the first swap stays.
        assert!(search.is_connected(3, 7) && !search.is_connected(0, 5));
        assert_eq!((search.steps.len(), search.cost), (3, 3 * SWAP));
        let mut expected = layout;
        for step in &search.steps {
            if let Step::Swap(swap) = step {
                expected.swap(*swap);
            }
        }
        assert_eq!(search.layout, expected);
        assert!((0..8).all(|v| expected.p_to_v[expected.v_to_p[v]] == v));
    }

    /// A swap in an `if` is undone at its end, and both count.
    #[test]
    fn cost_of_blocks() {
        let device = Connections::new(&CouplingMap::linear(3));
        let q = VirtualQubit;
        let cx = |a, b| Gate::CX(q(a), q(b));
        let block = Gate::If {
            condition: (rusq_core::VirtualBit(0), true),
            then_branch: vec![cx(0, 1), cx(1, 2), cx(2, 0)],
        };
        let graph = Graph::new(&[block], 3, 1).unwrap();
        let layout = Layout::new(vec![0, 1, 2]);
        let route = route(&graph, &device, layout.clone(), 0);
        // The swap is on the same qubits as a gate before it.
        assert_eq!(route.cost, 1 + SWAP);
        assert_eq!(route.end, layout);
    }
}
