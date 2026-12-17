//! Minimum-weight perfect matching decoder: a Rust port of PyMatching 2 (sparse blossom).
//!
//! [`Matching`] is PyMatching's `Matching`/`UserGraph`: a graph built edge by edge or
//! from a detector error model. Decoding gives the same predictions and weights as
//! PyMatching 2.4, bit for bit (see `tests/matching.rs`). Weights are discretized the
//! same way (integers up to 2^24), so ties are broken the same way too.
//!
//! Derived from PyMatching (<https://github.com/oscarhiggott/PyMatching>),
//! Copyright 2022 PyMatching Contributors, licensed under the Apache License 2.0.
//! Changes: translated from C++ to Rust; pointers replaced by arena indices; the graph
//! stored in compressed rows; observables added by edge merges are counted.
//!
//! Correlated matching (PyMatching's `enable_correlations`, two-pass matching) and
//! decoding to edges are ported too (`search.rs`).
//!
//! Not ported yet: more than 64 observables (PyMatching's search-graph path), decoding
//! to matched pairs.

mod flooder;
mod mwpm;
mod search;

use flooder::{NONE, Solver};
use rusq_stab::Dem;
use rusq_stab::dem::{DemInstruction, OBSERVABLE_BIT, SEPARATOR};
use search::ImpliedWeight;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;

/// The largest absolute edge weight (PyMatching's `MAX_USER_EDGE_WEIGHT`).
pub const MAX_EDGE_WEIGHT: f64 = ((1u32 << 24) - 1) as f64;

/// Node index standing for the virtual boundary.
const BOUNDARY: usize = usize::MAX;

/// What to do when an edge is added between two nodes that already have one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MergeStrategy {
    /// Fail.
    Disallow,
    /// Both edges are independent errors: combine weights (and probabilities); keep the
    /// existing observables.
    Independent,
    /// Keep the new edge only if its weight is smaller.
    SmallestWeight,
    /// Keep the existing edge.
    KeepOriginal,
    /// Keep the new edge.
    Replace,
}

#[derive(Clone, Debug)]
struct UserEdge {
    u: usize,
    v: usize,
    observables: Vec<usize>,
    weight: f64,
    probability: f64,
    /// Correlated matching: weights `(node1, node2, weight)` implied for other edges
    /// when this one is in the first-pass solution (`node2` may be the boundary).
    implied: Vec<(usize, usize, f64)>,
}

/// Probability that both edges flip, by pair of edges (PyMatching's `joint_probabilites`).
type JointProbabilities = BTreeMap<(usize, usize), BTreeMap<(usize, usize), f64>>;

fn bernoulli_xor(p1: f64, p2: f64) -> f64 {
    p1 * (1.0 - p2) + p2 * (1.0 - p1)
}

/// Weight of two independent parallel edges with weights `a` and `b`
/// (log-likelihood ratios), as PyMatching computes it.
pub fn merge_weights(a: f64, b: f64) -> f64 {
    let sign = 1f64.copysign(a) * 1f64.copysign(b);
    let signed_min = sign * a.abs().min(b.abs());
    signed_min + (1.0 + (-(a + b).abs()).exp()).ln() - (1.0 + (-(a - b).abs()).exp()).ln()
}

fn valid_probability(p: f64) -> bool {
    (0.0..=1.0).contains(&p)
}

/// A matching graph and its decoder.
///
/// Cloning is cheap in memory: clones share the graph (copied only when a clone changes
/// it) and each gets its own decoder state, so one clone per thread is the way to decode
/// in parallel.
#[derive(Clone, Default)]
pub struct Matching {
    graph: Arc<Graph>,
    solver: Option<Solver>,
}

/// The graph as the user built it (PyMatching's `UserGraph`).
#[derive(Clone, Default)]
struct Graph {
    num_nodes: usize,
    num_observables: usize,
    edges: Vec<UserEdge>,
    index: HashMap<(usize, usize), usize>,
    boundary: BTreeSet<usize>,
    ignored_hyperedges: usize,
    /// Loaded from a detector error model with correlations.
    correlations: bool,
    /// Loaded from a detector error model without correlations: correlated decoding is
    /// refused (PyMatching's `loaded_from_dem_without_correlations`).
    loaded_without_correlations: bool,
}

impl Matching {
    pub fn new() -> Matching {
        Matching::default()
    }

    /// The graph of a detector error model, as `pymatching.Matching.from_detector_error_model`
    /// builds it: an error with one detector is a boundary edge, one with two an edge,
    /// weight `ln((1-p)/p)`; parallel edges are merged as independent errors. Errors with
    /// more than two detectors in a part are ignored, as PyMatching does
    /// ([`Matching::ignored_hyperedges`] counts them): decompose them first.
    pub fn from_dem(dem: &Dem) -> Result<Matching, String> {
        Matching::load_dem(dem, false)
    }

    /// The graph of a detector error model for correlated matching, as
    /// `pymatching.Matching.from_detector_error_model(dem, enable_correlations=True)`
    /// builds it. Errors must be decomposed into parts of at most two detectors (Stim's
    /// `decompose_errors`); each part is an edge as in [`Matching::from_dem`], and parts of
    /// one error are recorded as correlated: when the first pass of
    /// [`Matching::decode_correlated`] uses an edge, the edges correlated with it get
    /// weight `ln((1-q)/q)`, `q` the probability that they flip given that it did (at most
    /// 0.5). Errors with probability above 0.5, undecomposed hyperedges and parts without
    /// detectors are refused, as PyMatching does.
    pub fn from_dem_with_correlations(dem: &Dem) -> Result<Matching, String> {
        Matching::load_dem(dem, true)
    }

    fn load_dem(dem: &Dem, correlations: bool) -> Result<Matching, String> {
        let mut m = Graph::default();
        let mut joint = JointProbabilities::new();
        let (mut num_detectors, mut num_observables, mut shift) = (0u64, 0u64, 0u64);
        let mut dets = Vec::new();
        let mut obs = Vec::new();
        // `repeat` blocks are expanded in order, as Stim's `flattened` does.
        let flat;
        let dem = if dem.has_repeats() {
            flat = dem.flattened();
            &flat
        } else {
            dem
        };
        for inst in &dem.instructions {
            match inst {
                DemInstruction::Error {
                    probability: p,
                    targets,
                    ..
                } => {
                    let p = *p;
                    if correlations {
                        for &t in targets {
                            if t != SEPARATOR && t & OBSERVABLE_BIT == 0 {
                                num_detectors = num_detectors.max(t + shift + 1);
                            } else if t != SEPARATOR {
                                let k = t & !OBSERVABLE_BIT;
                                num_observables = num_observables.max(k + 1);
                            }
                        }
                        m.add_correlated_dem_error(p, targets, shift, &mut joint)?;
                        continue;
                    }
                    for &t in targets {
                        if t == SEPARATOR {
                            if p > 0.0 {
                                m.add_dem_error(p, &dets, &obs)?;
                                dets.clear();
                                obs.clear();
                            }
                        } else if t & OBSERVABLE_BIT != 0 {
                            let k = t & !OBSERVABLE_BIT;
                            num_observables = num_observables.max(k + 1);
                            obs.push(k as usize);
                        } else {
                            num_detectors = num_detectors.max(t + shift + 1);
                            dets.push((t + shift) as usize);
                        }
                    }
                    if p > 0.0 {
                        m.add_dem_error(p, &dets, &obs)?;
                    }
                    dets.clear();
                    obs.clear();
                }
                DemInstruction::Detector { target, .. } => {
                    num_detectors = num_detectors.max(target + shift + 1);
                }
                DemInstruction::LogicalObservable { target, .. } => {
                    num_observables = num_observables.max((target & !OBSERVABLE_BIT) + 1);
                }
                DemInstruction::ShiftDetectors { shift: s, .. } => shift += s,
                DemInstruction::Repeat { .. } => unreachable!("flattened above"),
            }
        }
        m.num_nodes = m.num_nodes.max(num_detectors as usize);
        m.num_observables = m.num_observables.max(num_observables as usize);
        if correlations {
            m.populate_implied_weights(&joint);
            m.correlations = true;
        } else {
            m.loaded_without_correlations = true;
        }
        Ok(Matching {
            graph: Arc::new(m),
            solver: None,
        })
    }

    /// Adds the edge `(u, v)`. `observables` are the observables it flips; `probability`
    /// is optional, as in PyMatching. Weights may be negative; above
    /// [`MAX_EDGE_WEIGHT`] in absolute value the edge is refused (PyMatching warns and skips it).
    pub fn add_edge(
        &mut self,
        u: usize,
        v: usize,
        observables: &[usize],
        weight: f64,
        probability: Option<f64>,
        merge: MergeStrategy,
    ) -> Result<(), String> {
        self.solver = None;
        Arc::make_mut(&mut self.graph).add(u, v, observables, weight, probability, merge)
    }

    /// Adds an edge from `u` to the boundary.
    pub fn add_boundary_edge(
        &mut self,
        u: usize,
        observables: &[usize],
        weight: f64,
        probability: Option<f64>,
        merge: MergeStrategy,
    ) -> Result<(), String> {
        self.solver = None;
        Arc::make_mut(&mut self.graph).add(u, BOUNDARY, observables, weight, probability, merge)
    }

    /// Marks nodes as boundary nodes: detection events on them are ignored, and edges
    /// to them become boundary edges.
    pub fn set_boundary_nodes(&mut self, nodes: &[usize]) {
        let g = Arc::make_mut(&mut self.graph);
        g.boundary = nodes.iter().copied().collect();
        if let Some(&max) = g.boundary.iter().next_back() {
            g.num_nodes = g.num_nodes.max(max + 1);
        }
        self.solver = None;
    }

    pub fn num_nodes(&self) -> usize {
        self.graph.num_nodes
    }
    pub fn num_detectors(&self) -> usize {
        self.graph.num_nodes - self.graph.boundary.len()
    }
    pub fn num_observables(&self) -> usize {
        self.graph.num_observables
    }
    pub fn num_edges(&self) -> usize {
        self.graph.edges.len()
    }
    /// The edge `(u, v)`, or `(u, boundary)` if `v` is `None`: its weight, error
    /// probability (`None` if not given) and observables.
    pub fn edge(&self, u: usize, v: Option<usize>) -> Option<(f64, Option<f64>, &[usize])> {
        let key = v.map_or((u, BOUNDARY), |v| (u.min(v), u.max(v)));
        let e = &self.graph.edges[*self.graph.index.get(&key)?];
        let p = valid_probability(e.probability).then_some(e.probability);
        Some((e.weight, p, &e.observables))
    }

    /// Error parts with more than two detectors left out by [`Matching::from_dem`].
    pub fn ignored_hyperedges(&self) -> usize {
        self.graph.ignored_hyperedges
    }

    fn is_boundary(&self, n: usize) -> bool {
        n == BOUNDARY || self.graph.boundary.contains(&n)
    }

    /// PyMatching's `get_edge_weight_normalising_constant`.
    fn normalising_constant(&self) -> Result<f64, String> {
        let mut max_abs: f64 = 0.0;
        let mut all_integral = true;
        for e in &self.graph.edges {
            max_abs = max_abs.max(e.weight.abs());
            all_integral &= e.weight.round() == e.weight;
            for &(i, j, w) in &e.implied {
                max_abs = max_abs.max(w.abs());
                all_integral &= w.round() == w;
                let Some(&k) = self.graph.index.get(&(i, j)) else {
                    let j = if j == BOUNDARY { -1 } else { j as i64 };
                    return Err(format!(
                        "Edge rewrite rule refers to non-existent edge ({i}, {j})"
                    ));
                };
                if self.graph.edges[k].weight * w < 0.0 {
                    return Err(
                        "Edge weight rewrite rules that change the sign of an edge weight \
                         are not currently supported."
                            .to_string(),
                    );
                }
            }
        }
        if max_abs > MAX_EDGE_WEIGHT {
            return Err(format!(
                "maximum absolute edge weight of {MAX_EDGE_WEIGHT} exceeded."
            ));
        }
        Ok(if all_integral {
            1.0
        } else {
            MAX_EDGE_WEIGHT / max_abs
        })
    }

    /// Builds the decoder (PyMatching's `to_matching_graph` + `Mwpm`).
    fn build(&self) -> Result<Solver, String> {
        if self.graph.num_observables > 64 {
            return Err(format!(
                "{} observables: more than 64 is not supported yet",
                self.graph.num_observables
            ));
        }
        let n = self.graph.num_nodes;
        let nc = self.normalising_constant()?;
        let mut adjacency: Vec<Vec<(u32, u32, u64)>> = vec![Vec::new(); n];
        let mut negative_events = BTreeSet::new();
        let mut negative_obs = BTreeSet::new();
        let mut negative_sum: i64 = 0;
        let toggle = |set: &mut BTreeSet<usize>, x: usize| {
            if !set.remove(&x) {
                set.insert(x);
            }
        };
        let mask = |obs: &[usize]| obs.iter().fold(0u64, |m, &k| m ^ (1u64 << k));
        let mut boundary_edges: Vec<Option<(i32, &UserEdge)>> = vec![None; n];
        let mut negative_edges = Vec::new();
        for e in &self.graph.edges {
            let w = (e.weight * nc).round() as i32 * 2;
            let (b1, b2) = (self.is_boundary(e.u), self.is_boundary(e.v));
            let single = match (b1, b2) {
                (false, true) => Some(e.u),
                (true, false) => Some(e.v),
                (false, false) => None,
                (true, true) => continue,
            };
            if let Some(u) = single {
                if boundary_edges[u].is_none_or(|(old, _)| old > w) {
                    boundary_edges[u] = Some((w, e));
                }
                continue;
            }
            if w < 0 {
                e.observables
                    .iter()
                    .for_each(|&k| toggle(&mut negative_obs, k));
                toggle(&mut negative_events, e.u);
                toggle(&mut negative_events, e.v);
                negative_sum += w as i64;
            }
            if e.u == e.v {
                continue;
            }
            if w < 0 {
                negative_edges.push((e.u as u32, e.v as u32));
            }
            let obs = mask(&e.observables);
            adjacency[e.u].push((e.v as u32, w.unsigned_abs(), obs));
            adjacency[e.v].push((e.u as u32, w.unsigned_abs(), obs));
        }
        for (u, b) in boundary_edges.iter().enumerate() {
            let Some((w, e)) = *b else { continue };
            let obs = &e.observables;
            if w < 0 {
                obs.iter().for_each(|&k| toggle(&mut negative_obs, k));
                toggle(&mut negative_events, u);
                negative_sum += w as i64;
                negative_edges.push((u as u32, NONE));
            }
            adjacency[u].insert(0, (NONE, w.unsigned_abs(), mask(obs)));
        }
        let mut s = Solver::new(adjacency);
        s.search.negative_edges = negative_edges;
        s.search.loaded_without_correlations = self.graph.loaded_without_correlations;
        self.convert_implied_weights(&mut s, &boundary_edges, nc)?;
        s.normalising_constant = nc * 2.0;
        if !self.graph.boundary.is_empty() {
            s.is_boundary_node = (0..n).map(|i| self.graph.boundary.contains(&i)).collect();
        }
        s.negative_events = negative_events.iter().map(|&d| d as u32).collect();
        s.negative_obs_mask = negative_obs.iter().fold(0, |m, &k| m ^ (1u64 << k));
        s.negative_weight_sum = negative_sum;
        Ok(s)
    }

    /// Gives every adjacency slot the rules of its edge, as weight slots and discretized
    /// weights (PyMatching's `convert_implied_weights`).
    fn convert_implied_weights(
        &self,
        s: &mut Solver,
        boundary_edges: &[Option<(i32, &UserEdge)>],
        nc: f64,
    ) -> Result<(), String> {
        if self.graph.edges.iter().all(|e| e.implied.is_empty()) {
            return Ok(());
        }
        let slot = |s: &Solver, u: usize, v: u32| -> Option<u32> {
            let (a, b) = (s.adj_start[u] as usize, s.adj_start[u + 1] as usize);
            (a..b).find(|&i| s.adj_node[i] == v).map(|i| i as u32)
        };
        let node = |v: usize| if v == BOUNDARY { NONE } else { v as u32 };
        let mut rules: Vec<Vec<ImpliedWeight>> = vec![Vec::new(); s.adj_node.len()];
        let mut add_rules = |s: &Solver, at: u32, e: &UserEdge| -> Result<(), String> {
            for &(i, j, w) in &e.implied {
                let a = slot(s, i, node(j));
                let b = if j == BOUNDARY {
                    Some(NONE)
                } else {
                    slot(s, j, i as u32)
                };
                let (Some(a), Some(b)) = (a, b) else {
                    return Err(format!(
                        "Edge rewrite rule refers to edge ({i}, {j}), which is not in the matching graph"
                    ));
                };
                let weight = ((w * nc).round() as i32 * 2).unsigned_abs();
                rules[at as usize].push(ImpliedWeight { a, b, weight });
            }
            Ok(())
        };
        for e in &self.graph.edges {
            if e.implied.is_empty() || self.is_boundary(e.u) || self.is_boundary(e.v) || e.u == e.v
            {
                continue;
            }
            let (Some(uv), Some(vu)) = (slot(s, e.u, e.v as u32), slot(s, e.v, e.u as u32)) else {
                continue;
            };
            add_rules(s, uv, e)?;
            add_rules(s, vu, e)?;
        }
        for (u, b) in boundary_edges.iter().enumerate() {
            if let Some((_, e)) = b
                && let Some(at) = slot(s, u, NONE)
            {
                add_rules(s, at, e)?;
            }
        }
        let mut start = Vec::with_capacity(rules.len() + 1);
        start.push(0u32);
        let mut all = Vec::new();
        for r in rules {
            all.extend(r);
            start.push(all.len() as u32);
        }
        s.search.implied_start = start;
        s.search.implied = all;
        Ok(())
    }

    /// Builds the decoder now rather than at the first decode (useful before cloning).
    pub fn prepare(&mut self) -> Result<(), String> {
        self.solver().map(|_| ())
    }

    fn solver(&mut self) -> Result<&mut Solver, String> {
        if self.solver.is_none() {
            self.solver = Some(self.build()?);
        }
        Ok(self.solver.as_mut().unwrap())
    }

    /// Decodes one shot given the indices of the detectors that fired (distinct, any
    /// order): the observables flipped by a minimum-weight correction (bit `k` = observable
    /// `k`) and its weight.
    pub fn decode_with_weight(&mut self, detection_events: &[usize]) -> Result<(u64, f64), String> {
        let s = self.solver()?;
        let res = s.decode(detection_events)?;
        Ok((res.obs, res.weight as f64 / s.normalising_constant))
    }

    /// Decodes one shot: the predicted observable flips, bit `k` = observable `k`.
    pub fn decode(&mut self, detection_events: &[usize]) -> Result<u64, String> {
        Ok(self.decode_with_weight(detection_events)?.0)
    }

    /// Whether the graph was loaded with [`Matching::from_dem_with_correlations`].
    pub fn has_correlations(&self) -> bool {
        self.graph.correlations
    }

    /// Two-pass correlated matching (PyMatching's `decode(..., enable_correlations=True)`):
    /// decode, lower the weights of the edges correlated with the solution's edges, decode
    /// again. Returns the predicted flips and the weight of the second solution, under
    /// the lowered weights. Refused for graphs from [`Matching::from_dem`]; on a graph
    /// built edge by edge there are no correlations and it equals [`Matching::decode_with_weight`].
    pub fn decode_correlated_with_weight(
        &mut self,
        detection_events: &[usize],
    ) -> Result<(u64, f64), String> {
        let s = self.solver()?;
        let res = s.decode_correlated(detection_events)?;
        Ok((res.obs, res.weight as f64 / s.normalising_constant))
    }

    /// [`Matching::decode_correlated_with_weight`] without the weight.
    pub fn decode_correlated(&mut self, detection_events: &[usize]) -> Result<u64, String> {
        Ok(self.decode_correlated_with_weight(detection_events)?.0)
    }

    /// The edges of a minimum-weight solution, as `(node, neighbor)` with `None` for the
    /// boundary, in PyMatching's `decode_to_edges_array` order.
    pub fn decode_to_edges(
        &mut self,
        detection_events: &[usize],
    ) -> Result<Vec<(usize, Option<usize>)>, String> {
        let edges = self.solver()?.decode_to_edges(detection_events)?;
        Ok(edges_out(edges))
    }

    /// [`Matching::decode_to_edges`] with two-pass correlated matching.
    pub fn decode_to_edges_correlated(
        &mut self,
        detection_events: &[usize],
    ) -> Result<Vec<(usize, Option<usize>)>, String> {
        let edges = self
            .solver()?
            .decode_to_edges_correlated(detection_events)?;
        Ok(edges_out(edges))
    }
}

impl Graph {
    /// PyMatching's `iter_dem_instructions_include_correlations` for one error.
    fn add_correlated_dem_error(
        &mut self,
        p: f64,
        targets: &[u64],
        shift: u64,
        joint: &mut JointProbabilities,
    ) -> Result<(), String> {
        const UNDETECTABLE: &str = "Encountered a decomposed error instruction with an \
             undetectable component (0 detectors). This is not supported.";
        if p > 0.5 {
            return Err(
                "Errors with probability greater than 0.5 are not supported with \
                 correlations enabled"
                    .to_string(),
            );
        }
        if p == 0.0 {
            return Ok(());
        }
        // Parts as (node1, node2, observables), node1 <= node2, node2 = BOUNDARY if alone.
        let mut parts: Vec<(usize, usize, Vec<usize>)> = vec![(BOUNDARY, BOUNDARY, Vec::new())];
        let mut count = 0;
        let mut has_separator = false;
        for &t in targets {
            let part = parts.last_mut().unwrap();
            if t == SEPARATOR {
                has_separator = true;
                if count == 0 {
                    return Err(UNDETECTABLE.to_string());
                }
                parts.push((BOUNDARY, BOUNDARY, Vec::new()));
                count = 0;
            } else if t & OBSERVABLE_BIT != 0 {
                part.2.push((t & !OBSERVABLE_BIT) as usize);
            } else {
                let d = (t + shift) as usize;
                count += 1;
                match count {
                    1 => part.0 = d,
                    2 if part.0 <= d => part.1 = d,
                    2 => {
                        part.1 = part.0;
                        part.0 = d;
                    }
                    _ => {
                        return Err("Encountered an undecomposed error instruction with 3 or mode \
                             detectors. This is not supported when using `enable_correlations=True`. \
                             Did you forget to set `decompose_errors=True` when converting the stim \
                             circuit to a detector error model?"
                            .to_string());
                    }
                }
            }
        }
        if count == 0 {
            if has_separator {
                return Err(UNDETECTABLE.to_string());
            }
            return Ok(()); // undetectable error
        }
        for (u, v, obs) in &parts {
            if *v == BOUNDARY {
                self.add_dem_error(p, &[*u], obs)?;
            } else {
                self.add_dem_error(p, &[*u, *v], obs)?;
            }
        }
        if parts.len() > 1 {
            for k0 in 0..parts.len() {
                for k1 in k0 + 1..parts.len() {
                    let e0 = (parts[k0].0, parts[k0].1);
                    let e1 = (parts[k1].0, parts[k1].1);
                    let p01 = joint.entry(e0).or_default().entry(e1).or_insert(0.0);
                    *p01 = bernoulli_xor(*p01, p);
                    let p10 = joint.entry(e1).or_default().entry(e0).or_insert(0.0);
                    *p10 = bernoulli_xor(*p10, p);
                }
            }
        }
        for (u, v, _) in &parts {
            let q = joint
                .entry((*u, *v))
                .or_default()
                .entry((*u, *v))
                .or_insert(0.0);
            *q = bernoulli_xor(*q, p);
        }
        Ok(())
    }

    /// PyMatching's `populate_implied_edge_weights`.
    fn populate_implied_weights(&mut self, joint: &JointProbabilities) {
        for e in &mut self.edges {
            let key = (e.u.min(e.v), e.u.max(e.v));
            let Some(row) = joint.get(&key) else { continue };
            let marginal = row[&key];
            if marginal == 0.0 {
                continue;
            }
            for (&other, &pj) in row {
                if other != key {
                    // A weight is never made negative: at most probability 0.5.
                    let ratio = pj / marginal;
                    let q = if ratio < 0.5 { ratio } else { 0.5 };
                    e.implied.push((other.0, other.1, ((1.0 - q) / q).ln()));
                }
            }
        }
    }

    fn add_dem_error(&mut self, p: f64, dets: &[usize], obs: &[usize]) -> Result<(), String> {
        let w = ((1.0 - p) / p).ln();
        match dets.len() {
            1 => self.add(
                dets[0],
                BOUNDARY,
                obs,
                w,
                Some(p),
                MergeStrategy::Independent,
            ),
            2 => self.add(
                dets[0],
                dets[1],
                obs,
                w,
                Some(p),
                MergeStrategy::Independent,
            ),
            0 => Ok(()),
            _ => {
                self.ignored_hyperedges += 1;
                Ok(())
            }
        }
    }

    fn add(
        &mut self,
        u: usize,
        v: usize,
        observables: &[usize],
        weight: f64,
        probability: Option<f64>,
        merge: MergeStrategy,
    ) -> Result<(), String> {
        if weight.abs() > MAX_EDGE_WEIGHT {
            return Err(format!(
                "Weight {weight} of edge ({u}, {v}) exceeds maximum edge weight {MAX_EDGE_WEIGHT} \
                 and has not been added to the matching graph."
            ));
        }
        let p = probability.unwrap_or(-1.0);
        let top = if v == BOUNDARY { u } else { u.max(v) };
        self.num_nodes = self.num_nodes.max(top + 1);
        let key = if v == BOUNDARY {
            (u, v)
        } else {
            (u.min(v), u.max(v))
        };
        let Some(&i) = self.index.get(&key) else {
            self.index.insert(key, self.edges.len());
            self.edges.push(UserEdge {
                u,
                v,
                observables: observables.to_vec(),
                weight,
                probability: p,
                implied: Vec::new(),
            });
            self.count_observables(observables);
            return Ok(());
        };
        let e = &mut self.edges[i];
        match merge {
            MergeStrategy::Disallow => Err(format!(
                "Edge ({}, {}) already exists in the graph. Parallel edges not permitted with the \
                 provided `disallow` `merge_strategy`. Please provide a different `merge_strategy`.",
                e.u, e.v
            )),
            MergeStrategy::KeepOriginal => Ok(()),
            MergeStrategy::SmallestWeight if weight >= e.weight => Ok(()),
            MergeStrategy::SmallestWeight | MergeStrategy::Replace => {
                e.weight = weight;
                e.probability = p;
                e.observables = observables.to_vec();
                // PyMatching forgets this, and then drops the new observables from
                // its predictions.
                self.count_observables(observables);
                Ok(())
            }
            MergeStrategy::Independent => {
                e.weight = merge_weights(weight, e.weight);
                e.probability = if valid_probability(e.probability) && valid_probability(p) {
                    p * (1.0 - e.probability) + e.probability * (1.0 - p)
                } else {
                    -1.0
                };
                Ok(())
            }
        }
    }

    fn count_observables(&mut self, observables: &[usize]) {
        if let Some(&k) = observables.iter().max() {
            self.num_observables = self.num_observables.max(k + 1);
        }
    }
}

fn edges_out(edges: Vec<(u32, u32)>) -> Vec<(usize, Option<usize>)> {
    edges
        .into_iter()
        .map(|(u, v)| (u as usize, (v != NONE).then_some(v as usize)))
        .collect()
}

/// Graphs loaded with correlations decode with two-pass correlated matching.
impl crate::Decoder for Matching {
    fn decode(&mut self, detection_events: &[usize]) -> Result<u64, String> {
        if self.graph.correlations {
            Matching::decode_correlated(self, detection_events)
        } else {
            Matching::decode(self, detection_events)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rusq_stab::DemInstruction::{Error, ShiftDetectors};

    fn err(p: f64, targets: &[u64]) -> DemInstruction {
        Error {
            probability: p,
            targets: targets.to_vec(),
            tag: String::new(),
        }
    }

    #[test]
    fn repetition_line_matches_to_the_nearer_side() {
        // B -1- 0 -1- 1 -1- 2 -1- 3 -1- B, observable on the left boundary edge.
        let mut m = Matching::new();
        m.add_boundary_edge(0, &[0], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        for i in 0..3 {
            m.add_edge(i, i + 1, &[], 1.0, None, MergeStrategy::Disallow)
                .unwrap();
        }
        m.add_boundary_edge(3, &[], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        assert_eq!(m.decode_with_weight(&[]).unwrap(), (0, 0.0));
        assert_eq!(m.decode_with_weight(&[0]).unwrap(), (1, 1.0));
        assert_eq!(m.decode_with_weight(&[3]).unwrap(), (0, 1.0));
        assert_eq!(m.decode_with_weight(&[1, 2]).unwrap(), (0, 1.0));
        assert_eq!(m.decode_with_weight(&[0, 3]).unwrap(), (1, 2.0));
        assert_eq!(m.decode_with_weight(&[1]).unwrap(), (1, 2.0));
        assert_eq!(m.decode_with_weight(&[0, 1, 2, 3]).unwrap(), (0, 2.0)); // 0-1 and 2-3
    }

    #[test]
    fn errors_leave_the_decoder_usable() {
        let mut m = Matching::new();
        m.add_edge(0, 1, &[0], 2.0, None, MergeStrategy::Disallow)
            .unwrap();
        m.add_edge(1, 2, &[], 3.0, None, MergeStrategy::Disallow)
            .unwrap();
        assert!(m.decode(&[0]).unwrap_err().contains("No perfect matching"));
        assert!(m.decode(&[5]).unwrap_err().contains("does not correspond"));
        assert!(m.decode(&[1, 1]).unwrap_err().contains("more than once"));
        assert_eq!(m.decode_with_weight(&[0, 2]).unwrap(), (1, 5.0));
        assert!(
            m.add_edge(1, 0, &[], 1.0, None, MergeStrategy::Disallow)
                .unwrap_err()
                .contains("already exists")
        );
        assert!(
            m.add_edge(0, 2, &[], 2e7, None, MergeStrategy::Disallow)
                .is_err()
        );
        assert_eq!(m.num_edges(), 2);
    }

    #[test]
    fn dem_shifts_and_hyperedges() {
        let dem = Dem {
            instructions: vec![
                err(0.1, &[0, 1]),
                ShiftDetectors {
                    coords: vec![],
                    shift: 1,
                    tag: String::new(),
                },
                err(0.1, &[0, 1 | OBSERVABLE_BIT]), // D1 L1
                err(0.1, &[0, 1, 2]),               // D1 D2 D3: ignored
                err(0.2, &[1, SEPARATOR, 0, 2]),    // D2 ^ D1 D3
                err(0.0, &[1]),                     // p = 0: ignored
            ],
        };
        let m = Matching::from_dem(&dem).unwrap();
        assert_eq!((m.num_nodes(), m.num_observables()), (4, 2));
        assert_eq!(m.ignored_hyperedges(), 1);
        assert_eq!(m.num_edges(), 4); // (0,1), (1,B), (2,B), (1,3)
        let w = |p: f64| ((1.0 - p) / p).ln();
        assert_eq!(m.edge(0, Some(1)), Some((w(0.1), Some(0.1), &[][..])));
        assert_eq!(m.edge(1, None), Some((w(0.1), Some(0.1), &[1][..])));
        assert_eq!(m.edge(2, None), Some((w(0.2), Some(0.2), &[][..])));
        assert_eq!(m.edge(3, Some(1)), Some((w(0.2), Some(0.2), &[][..])));
        assert_eq!(m.edge(0, None), None);
    }

    #[test]
    fn replaced_edges_keep_their_new_observables() {
        // PyMatching 2.4 reports num_fault_ids = 1 here and drops L1 from the prediction.
        let mut m = Matching::new();
        m.add_edge(0, 1, &[0], 4.0, None, MergeStrategy::Disallow)
            .unwrap();
        m.add_edge(1, 0, &[1], 2.0, None, MergeStrategy::SmallestWeight)
            .unwrap();
        assert_eq!(m.num_observables(), 2);
        assert_eq!(m.decode_with_weight(&[0, 1]).unwrap(), (0b10, 2.0));
    }

    #[test]
    fn clones_share_the_graph_until_one_changes_it() {
        let mut a = Matching::new();
        a.add_boundary_edge(0, &[0], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        a.add_edge(0, 1, &[], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        a.prepare().unwrap();
        let mut b = a.clone();
        assert!(Arc::ptr_eq(&a.graph, &b.graph));
        let mut c = a.clone();
        c.add_edge(1, 2, &[], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        assert_eq!((c.num_edges(), a.num_edges()), (3, 2));
        // A clone decodes on its own state.
        assert_eq!(b.decode_with_weight(&[1]).unwrap(), (1, 2.0));
        assert_eq!(a.decode_with_weight(&[0]).unwrap(), (1, 1.0));
        // Changing the clone copies the graph and leaves the original as it was.
        b.add_boundary_edge(1, &[], 1.0, None, MergeStrategy::Disallow)
            .unwrap();
        b.set_boundary_nodes(&[5]);
        assert!(!Arc::ptr_eq(&a.graph, &b.graph));
        assert_eq!(b.decode_with_weight(&[1]).unwrap(), (0, 1.0));
        assert_eq!(a.decode_with_weight(&[1]).unwrap(), (1, 2.0));
        assert_eq!((a.num_edges(), a.num_nodes()), (2, 2));
        assert_eq!((b.num_edges(), b.num_nodes()), (3, 6));
    }

    #[test]
    fn merge_weights_of_independent_errors() {
        let w = |p: f64| ((1.0 - p) / p).ln();
        let (p, q) = (0.1, 0.2);
        let merged = merge_weights(w(p), w(q));
        let pq = p * (1.0 - q) + q * (1.0 - p);
        assert!((merged - w(pq)).abs() < 1e-12);
        let mut m = Matching::new();
        m.add_edge(0, 1, &[0], w(p), Some(p), MergeStrategy::Independent)
            .unwrap();
        m.add_edge(1, 0, &[1], w(q), Some(q), MergeStrategy::Independent)
            .unwrap();
        assert_eq!(
            m.edge(1, Some(0)),
            Some((merge_weights(w(q), w(p)), Some(pq), &[0][..]))
        );
        m.add_edge(0, 1, &[], 1.0, None, MergeStrategy::Independent)
            .unwrap();
        assert_eq!(m.edge(0, Some(1)).unwrap().1, None); // unknown once one side is unknown
        assert!((merge_weights(2.0, -2.0) + merge_weights(2.0, 2.0)).abs() < 1e-12);
    }
}
