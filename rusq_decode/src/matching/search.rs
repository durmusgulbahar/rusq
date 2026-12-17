//! Decoding to edges and correlated (two-pass) matching.
//!
//! A line-by-line port of PyMatching 2's `SearchFlooder` (a bidirectional Dijkstra
//! search on the same graph), `decode_detection_events_to_edges` and the edge
//! reweighting of `enable_correlations`. PyMatching keeps a second copy of the graph
//! for the search; here both share the solver's adjacency arrays: the copies have the
//! same edges in the same order and are always reweighted together, so one copy gives
//! the same weights.

use super::flooder::{Event, EventKind, NONE, Queue, Solver, Tracker};
use super::mwpm::MatchingResult;

const FLIPPED: u8 = 1;

/// Search state of a node (PyMatching's `SearchDetectorNode`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct SearchNode {
    reached_from_source: u32,
    /// Index (relative to the node's row) of the neighbor it was reached from.
    index_of_predecessor: usize,
    distance_from_source: i64,
    tracker: Tracker,
}

impl SearchNode {
    const EMPTY: SearchNode = SearchNode {
        reached_from_source: NONE,
        index_of_predecessor: usize::MAX,
        distance_from_source: 0,
        tracker: Tracker::EMPTY,
    };
}

/// One rule of correlated matching: if the edge holding it is in the first-pass
/// solution, the edge at adjacency slots `a` (and `b`, its other direction, unless the
/// edge goes to the boundary) gets weight `weight` if that is lower.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ImpliedWeight {
    pub a: u32,
    pub b: u32,
    pub weight: u32,
}

#[derive(Clone)]
pub(crate) struct Search {
    nodes: Vec<SearchNode>,
    queue: Queue,
    reached: Vec<u32>,
    target_is_boundary: bool,
    /// One per adjacency slot: marks edges flipped while decoding to edges.
    markers: Vec<u8>,
    /// Edges with negative weight, as (node, neighbor or `NONE`), in PyMatching's order.
    pub negative_edges: Vec<(u32, u32)>,
    /// Rules of adjacency slot `s`: `implied[implied_start[s]..implied_start[s + 1]]`.
    pub implied_start: Vec<u32>,
    pub implied: Vec<ImpliedWeight>,
    previous_weights: Vec<(u32, u32)>,
    /// PyMatching's `loaded_from_dem_without_correlations`.
    pub loaded_without_correlations: bool,
}

impl Search {
    pub fn new(num_nodes: usize, num_slots: usize) -> Search {
        Search {
            nodes: vec![SearchNode::EMPTY; num_nodes],
            queue: Queue::new(),
            reached: Vec::new(),
            target_is_boundary: false,
            markers: vec![0; num_slots],
            negative_edges: Vec::new(),
            implied_start: vec![0; num_slots + 1],
            implied: Vec::new(),
            previous_weights: Vec::new(),
            loaded_without_correlations: false,
        }
    }
}

impl Solver {
    fn search_range(&self, n: u32) -> (usize, usize) {
        (
            self.adj_start[n as usize] as usize,
            self.adj_start[n as usize + 1] as usize,
        )
    }

    /// Next event of a reached node: (neighbor index relative to its row, time).
    fn search_next_event(&self, n: u32) -> (usize, i64) {
        let (s, e) = self.search_range(n);
        let node = &self.search.nodes[n as usize];
        let cur = self.search.queue.cur_time;
        let mut best_time = i64::MAX;
        let mut best = usize::MAX;
        let mut start = s;
        if s < e && self.adj_node[s] == NONE {
            if self.search.target_is_boundary {
                let t = cur + self.adj_weight[s] as i64 - (cur - node.distance_from_source);
                if t < best_time {
                    best_time = t;
                    best = 0;
                }
            }
            start += 1;
        }
        for i in start..e {
            let w = self.adj_weight[i] as i64;
            let nb = &self.search.nodes[self.adj_node[i] as usize];
            let t = if nb.reached_from_source == node.reached_from_source {
                continue;
            } else if nb.reached_from_source == NONE {
                cur + w - (cur - node.distance_from_source)
            } else {
                let covered_here = cur - node.distance_from_source;
                let covered_there = cur - nb.distance_from_source;
                cur + (w - covered_here - covered_there) / 2
            };
            if t < best_time {
                best_time = t;
                best = i - s;
            }
        }
        (best, best_time)
    }

    fn search_set_desired(&mut self, n: u32, time: i64) {
        let ev = Event {
            kind: EventKind::Node,
            target: n,
            time: time as u32,
        };
        let s = &mut self.search;
        s.nodes[n as usize].tracker.set_desired(ev, &mut s.queue);
    }

    fn search_reschedule(&mut self, n: u32) {
        let (k, t) = self.search_next_event(n);
        if k == usize::MAX {
            self.search.nodes[n as usize].tracker.set_none();
        } else {
            self.search_set_desired(n, t);
        }
    }

    fn search_start_at(&mut self, src: u32) {
        let node = &mut self.search.nodes[src as usize];
        node.reached_from_source = src;
        node.index_of_predecessor = usize::MAX;
        node.distance_from_source = 0;
        self.search.reached.push(src);
        self.search_reschedule(src);
    }

    fn search_explore(&mut self, empty: u32, k: usize) {
        let slot = self.search_range(empty).0 + k;
        let from = self.search.nodes[self.adj_node[slot] as usize];
        let node = &mut self.search.nodes[empty as usize];
        node.reached_from_source = from.reached_from_source;
        node.index_of_predecessor = k;
        node.distance_from_source = self.adj_weight[slot] as i64 + from.distance_from_source;
        self.search.reached.push(empty);
        self.search_reschedule(empty);
    }

    /// The collision edge (node, neighbor index) if the search ends here.
    fn search_look_at_node(&mut self, n: u32) -> Option<(u32, usize)> {
        let (k, t) = self.search_next_event(n);
        let cur = self.search.queue.cur_time;
        if t == cur {
            let dst = self.adj_node[self.search_range(n).0 + k];
            if dst == NONE {
                return Some((n, k));
            }
            if self.search.nodes[n as usize].reached_from_source != NONE
                && self.search.nodes[dst as usize].reached_from_source == NONE
            {
                let back = self.index_of_neighbor(dst, n);
                self.search_explore(dst, back);
                // Look at this node again now: other edges may still have events.
                self.search_set_desired(n, cur);
                return None;
            }
            return Some((n, k));
        } else if k != usize::MAX {
            self.search_set_desired(n, t);
        }
        None
    }

    fn search_run_until_collision(&mut self, src: u32, dst: u32) -> Option<(u32, usize)> {
        if dst == NONE {
            self.search.target_is_boundary = true;
        } else {
            self.search.target_is_boundary = false;
            self.search_start_at(dst);
        }
        self.search_start_at(src);
        while !self.search.queue.is_empty() {
            let ev = self.search.queue.dequeue();
            let s = &mut self.search;
            if s.nodes[ev.target as usize]
                .tracker
                .dequeue_decision(ev, &mut s.queue)
                && let Some(c) = self.search_look_at_node(ev.target)
            {
                return Some(c);
            }
        }
        None
    }

    fn search_reset(&mut self) {
        for i in 0..self.search.reached.len() {
            let n = self.search.reached[i] as usize;
            let node = &mut self.search.nodes[n];
            node.reached_from_source = NONE;
            node.index_of_predecessor = usize::MAX;
            node.tracker = Tracker::EMPTY;
        }
        self.search.reached.clear();
        self.search.queue.clear();
        self.search.queue.cur_time = 0;
    }

    fn trace_back(&self, mut n: u32, out: &mut Vec<(u32, usize)>) {
        loop {
            let k = self.search.nodes[n as usize].index_of_predecessor;
            if k == usize::MAX {
                return;
            }
            out.push((n, k));
            n = self.adj_node[self.search_range(n).0 + k];
        }
    }

    /// Edges of a shortest path between `src` and `dst` (`NONE`: the boundary), in
    /// PyMatching's `iter_edges_on_shortest_path_from_middle` order.
    fn shortest_path_from_middle(
        &mut self,
        src: u32,
        dst: u32,
    ) -> Result<Vec<(u32, usize)>, String> {
        let Some((n, k)) = self.search_run_until_collision(src, dst) else {
            self.search_reset();
            return Err(format!("No path between nodes {src} and {dst}."));
        };
        let mut path = Vec::new();
        self.trace_back(n, &mut path);
        let other = self.adj_node[self.search_range(n).0 + k];
        if other != NONE {
            self.trace_back(other, &mut path);
        }
        path.push((n, k));
        self.search_reset();
        Ok(path)
    }

    /// Toggles the flipped marker of edge (node, neighbor index) on both of its slots.
    fn flip_edge(&mut self, n: u32, k: usize) -> (u32, u32) {
        let slot = self.search_range(n).0 + k;
        self.search.markers[slot] ^= FLIPPED;
        let nb = self.adj_node[slot];
        if nb != NONE {
            let back = self.search_range(nb).0 + self.index_of_neighbor(nb, n);
            self.search.markers[back] ^= FLIPPED;
        }
        (n, nb)
    }

    /// PyMatching's `decode_detection_events_to_edges`: the edges of a minimum-weight
    /// solution as (node, neighbor or `NONE`), each once.
    pub fn decode_to_edges(&mut self, events: &[usize]) -> Result<Vec<(u32, u32)>, String> {
        self.match_edges.clear();
        self.collect_match_edges = true;
        let res = self.decode(events);
        self.collect_match_edges = false;
        res?;
        let mut edges = Vec::new();
        for i in 0..self.search.negative_edges.len() {
            let (u, v) = self.search.negative_edges[i];
            let k = self.index_of_neighbor(u, v);
            edges.push(self.flip_edge(u, k));
        }
        let matches = std::mem::take(&mut self.match_edges);
        for m in &matches {
            match self.shortest_path_from_middle(m.from, m.to) {
                Ok(path) => edges.extend(path.into_iter().map(|(n, k)| self.flip_edge(n, k))),
                Err(e) => {
                    self.search.markers.fill(0);
                    return Err(e);
                }
            }
        }
        self.match_edges = matches;
        // Keep the edges flipped an odd number of times, once each; unflip them all.
        let mut i = 0;
        while i < edges.len() {
            let (u, v) = edges[i];
            let k = if v == NONE {
                0
            } else {
                self.index_of_neighbor(u, v)
            };
            if self.search.markers[self.search_range(u).0 + k] & FLIPPED == 0 {
                edges.swap_remove(i);
            } else {
                self.flip_edge(u, k);
                i += 1;
            }
        }
        Ok(edges)
    }

    /// Lowers the weights implied by a first-pass solution (PyMatching's
    /// `reweight_for_edges` + `apply_reweights`).
    fn reweight_for_edges(&mut self, edges: &[(u32, u32)]) {
        for &(u, v) in edges {
            let slot = self.search_range(u).0 + self.index_of_neighbor(u, v);
            let (s, e) = (
                self.search.implied_start[slot] as usize,
                self.search.implied_start[slot + 1] as usize,
            );
            for r in s..e {
                let rule = self.search.implied[r];
                if rule.weight < self.adj_weight[rule.a as usize] {
                    let pw = &mut self.search.previous_weights;
                    pw.push((rule.a, self.adj_weight[rule.a as usize]));
                    self.adj_weight[rule.a as usize] = rule.weight;
                    if rule.b != NONE {
                        pw.push((rule.b, self.adj_weight[rule.b as usize]));
                        self.adj_weight[rule.b as usize] = rule.weight;
                    }
                }
            }
        }
    }

    fn undo_reweights(&mut self) {
        while let Some((slot, w)) = self.search.previous_weights.pop() {
            self.adj_weight[slot as usize] = w;
        }
    }

    fn check_correlations_loaded(&self) -> Result<(), String> {
        if self.search.loaded_without_correlations {
            return Err(
                "Attempting to decode with `enable_correlations=True`, however the decoder has \
                 not been configured to decode using correlations. Ensure that you also set \
                 `enable_correlations=True` when loading the stim circuit or detector error model."
                    .to_string(),
            );
        }
        Ok(())
    }

    /// Two-pass correlated matching: decode to edges, lower the weights of edges
    /// correlated with them, decode again.
    pub fn decode_correlated(&mut self, events: &[usize]) -> Result<MatchingResult, String> {
        self.check_correlations_loaded()?;
        let edges = self.decode_to_edges(events)?;
        self.reweight_for_edges(&edges);
        let res = self.decode(events);
        self.undo_reweights();
        res
    }

    /// PyMatching's `decode_detection_events_to_edges_with_edge_correlations`.
    pub fn decode_to_edges_correlated(
        &mut self,
        events: &[usize],
    ) -> Result<Vec<(u32, u32)>, String> {
        self.check_correlations_loaded()?;
        let edges = self.decode_to_edges(events)?;
        self.reweight_for_edges(&edges);
        let res = self.decode_to_edges(events);
        self.undo_reweights();
        res
    }
}
