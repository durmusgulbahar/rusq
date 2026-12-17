//! The flooder: regions growing, freezing and shrinking over the detector graph.
//!
//! A line-by-line port of PyMatching 2's `GraphFlooder` (sparse blossom). Pointers
//! become `u32` indices into arenas, and [`NONE`] stands for a null pointer (or, as a
//! neighbor, the boundary). The order of every queue push and pop is the same as
//! PyMatching's, because ties between equally good matchings are broken by that order:
//! keeping it makes the predictions bit-identical, not only equal in weight.

use std::mem;

pub(crate) const NONE: u32 = u32::MAX;

// ------------------------------------------------------------------ time

/// A value that changes linearly in time: `y + t`, `y - t` or `y`.
///
/// Packed as PyMatching does: `y << 2 | 1` growing, `y << 2 | 2` shrinking, `y << 2` frozen.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Varying(pub i64);

impl Varying {
    pub fn y(self) -> i64 {
        self.0 >> 2
    }
    pub fn is_growing(self) -> bool {
        self.0 & 1 != 0
    }
    pub fn is_shrinking(self) -> bool {
        self.0 & 2 != 0
    }
    pub fn at(self, t: i64) -> i64 {
        if self.is_growing() {
            self.y() + t
        } else if self.is_shrinking() {
            self.y() - t
        } else {
            self.y()
        }
    }
    pub fn then_growing(self, t: i64) -> Varying {
        Varying(((self.at(t) - t) << 2) + 1)
    }
    pub fn then_shrinking(self, t: i64) -> Varying {
        Varying(((self.at(t) + t) << 2) + 2)
    }
    pub fn then_frozen(self, t: i64) -> Varying {
        Varying(self.at(t) << 2)
    }
    pub fn growing_from_zero_at(t: i64) -> Varying {
        Varying(((-t) << 2) + 1)
    }
    pub fn plus(self, offset: i64) -> Varying {
        Varying(self.0 + (offset << 2))
    }
}

const HALF: u32 = 1 << 31;

/// `a > b` on the 32-bit time circle (PyMatching's `cyclic<uint32_t>`).
fn cyclic_gt(a: u32, b: u32) -> bool {
    a.wrapping_sub(b).wrapping_sub(1) < HALF - 1
}

/// The 64-bit time nearest to `reference` whose low 32 bits are `value`, never after it
/// by half a cycle or more (PyMatching's `widen_from_nearby_reference`).
pub(crate) fn widen(value: u32, reference: i64) -> i64 {
    let r = reference as u32;
    let mut result = reference + value.wrapping_sub(r) as i64;
    if cyclic_gt(r, value) {
        result -= 1 << 32;
    }
    result
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum EventKind {
    None,
    Node,
    Region,
}

/// A tentative event: look at a node or at a shrinking region at a time.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Event {
    pub kind: EventKind,
    pub target: u32,
    pub time: u32,
}

/// Radix heap over 32-bit cyclic times (PyMatching's `radix_heap_queue`).
#[derive(Clone)]
pub(crate) struct Queue {
    buckets: [Vec<Event>; 33],
    pub cur_time: i64,
    len: usize,
}

impl Queue {
    pub fn new() -> Queue {
        Queue {
            buckets: std::array::from_fn(|_| Vec::new()),
            cur_time: 0,
            len: 0,
        }
    }
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
    fn bucket_for(&self, time: u32) -> usize {
        (32 - (time ^ self.cur_time as u32).leading_zeros()) as usize
    }
    pub fn enqueue(&mut self, ev: Event) {
        let b = self.bucket_for(ev.time);
        self.buckets[b].push(ev);
        self.len += 1;
    }
    pub fn dequeue(&mut self) -> Event {
        if self.len == 0 {
            return Event {
                kind: EventKind::None,
                target: NONE,
                time: 0,
            };
        }
        if self.buckets[0].is_empty() {
            let mut b = 1;
            while self.buckets[b].is_empty() {
                b += 1;
            }
            if b == 1 {
                self.buckets.swap(0, 1);
                self.cur_time += 1;
            } else {
                let mut source = mem::take(&mut self.buckets[b]);
                let min_time = source.iter().map(|e| e.time).min().unwrap();
                self.cur_time = widen(min_time, self.cur_time);
                for &e in &source {
                    let t = self.bucket_for(e.time);
                    self.buckets[t].push(e);
                }
                source.clear();
                self.buckets[b] = source;
            }
        }
        self.len -= 1;
        self.buckets[0].pop().unwrap()
    }
    pub fn clear(&mut self) {
        for b in &mut self.buckets {
            b.clear();
        }
        self.len = 0;
    }
}

/// Keeps at most one queued event per node or region (PyMatching's `QueuedEventTracker`).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Tracker {
    desired_time: u32,
    queued_time: u32,
    has_desired: bool,
    has_queued: bool,
}

impl Tracker {
    pub const EMPTY: Tracker = Tracker {
        desired_time: 0,
        queued_time: 0,
        has_desired: false,
        has_queued: false,
    };
    pub fn set_desired(&mut self, ev: Event, queue: &mut Queue) {
        self.has_desired = true;
        self.desired_time = ev.time;
        if !self.has_queued || cyclic_gt(self.queued_time, ev.time) {
            self.queued_time = ev.time;
            self.has_queued = true;
            queue.enqueue(ev);
        }
    }
    pub fn set_none(&mut self) {
        self.has_desired = false;
    }
    /// Whether a dequeued event is still wanted; re-queues it if it was postponed.
    pub fn dequeue_decision(&mut self, mut ev: Event, queue: &mut Queue) -> bool {
        if !self.has_queued || ev.time != self.queued_time {
            return false;
        }
        self.has_queued = false;
        if !self.has_desired {
            return false;
        }
        if ev.time != self.desired_time {
            self.has_queued = true;
            self.queued_time = self.desired_time;
            ev.time = self.desired_time;
            queue.enqueue(ev);
            return false;
        }
        self.has_desired = false;
        true
    }
}

// ------------------------------------------------------------------ graph state

/// Path between two detection events (or one and the boundary, `to == NONE`),
/// with the observables it crosses.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct CEdge {
    pub from: u32,
    pub to: u32,
    pub obs: u64,
}

impl CEdge {
    pub const EMPTY: CEdge = CEdge {
        from: NONE,
        to: NONE,
        obs: 0,
    };
    pub fn reversed(self) -> CEdge {
        CEdge {
            from: self.to,
            to: self.from,
            obs: self.obs,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct RegionEdge {
    pub region: u32,
    pub edge: CEdge,
}

/// Flooding state of a detector node; the edges live in the solver's adjacency arrays.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Node {
    pub region_that_arrived: u32,
    pub region_that_arrived_top: u32,
    pub wrapped_radius_cached: i32,
    pub reached_from_source: u32,
    pub observables_crossed: u64,
    pub radius_of_arrival: i64,
    pub tracker: Tracker,
}

impl Node {
    pub const EMPTY: Node = Node {
        region_that_arrived: NONE,
        region_that_arrived_top: NONE,
        wrapped_radius_cached: 0,
        reached_from_source: NONE,
        observables_crossed: 0,
        radius_of_arrival: 0,
        tracker: Tracker::EMPTY,
    };
}

/// A region (a detection event's ball, or a blossom of regions).
#[derive(Clone, Debug)]
pub(crate) struct Region {
    pub blossom_parent: u32,
    pub blossom_parent_top: u32,
    pub alt_tree_node: u32,
    pub radius: Varying,
    pub tracker: Tracker,
    pub match_region: u32,
    pub match_edge: CEdge,
    pub blossom_children: Vec<RegionEdge>,
    pub shell_area: Vec<u32>,
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum MwpmEvent {
    None,
    RegionHitRegion {
        r1: u32,
        r2: u32,
        edge: CEdge,
    },
    RegionHitBoundary {
        region: u32,
        edge: CEdge,
    },
    BlossomShatter {
        blossom: u32,
        in_parent: u32,
        in_child: u32,
    },
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct AltEdge {
    pub node: u32,
    pub edge: CEdge,
}

impl AltEdge {
    pub const EMPTY: AltEdge = AltEdge {
        node: NONE,
        edge: CEdge::EMPTY,
    };
}

/// Node of an alternating tree: an inner (shrinking) region matched to an outer
/// (growing) one; the root has only an outer region.
#[derive(Clone, Debug)]
pub(crate) struct AltNode {
    pub inner: u32,
    pub outer: u32,
    pub inner_to_outer: CEdge,
    pub parent: AltEdge,
    pub children: Vec<AltEdge>,
    pub visited: bool,
}

/// The whole decoder state: graph, flooder and matcher (PyMatching's `Mwpm`).
#[derive(Clone)]
pub(crate) struct Solver {
    // Graph, in compressed rows: the neighbors of node `n` are
    // `adj_start[n]..adj_start[n + 1]`; a boundary edge, if any, comes first (`NONE`).
    pub adj_start: Vec<u32>,
    pub adj_node: Vec<u32>,
    pub adj_weight: Vec<u32>,
    pub adj_obs: Vec<u64>,
    /// Nodes marked as boundary by the user: their detection events are ignored.
    pub is_boundary_node: Vec<bool>,
    pub negative_events: Vec<u32>,
    pub negative_obs_mask: u64,
    pub negative_weight_sum: i64,
    /// Integer weights divided by this give the user's weights.
    pub normalising_constant: f64,

    pub nodes: Vec<Node>,
    pub regions: Vec<Region>,
    pub free_regions: Vec<u32>,
    pub alts: Vec<AltNode>,
    pub free_alts: Vec<u32>,
    pub queue: Queue,
    scratch_nodes: Vec<u32>,
    scratch_regions: Vec<u32>,
    pub scratch_path: Vec<u32>,
    pub seen: Vec<bool>,
    /// Search state for decoding to edges and correlated matching.
    pub search: super::search::Search,
    /// When set, the matched pairs are collected in `match_edges` while reading out.
    pub collect_match_edges: bool,
    pub match_edges: Vec<CEdge>,
}

impl Solver {
    pub fn new(adjacency: Vec<Vec<(u32, u32, u64)>>) -> Solver {
        let n = adjacency.len();
        let mut s = Solver {
            adj_start: Vec::with_capacity(n + 1),
            adj_node: Vec::new(),
            adj_weight: Vec::new(),
            adj_obs: Vec::new(),
            is_boundary_node: Vec::new(),
            negative_events: Vec::new(),
            negative_obs_mask: 0,
            negative_weight_sum: 0,
            normalising_constant: 1.0,
            nodes: vec![Node::EMPTY; n],
            regions: Vec::new(),
            free_regions: Vec::new(),
            alts: Vec::new(),
            free_alts: Vec::new(),
            queue: Queue::new(),
            scratch_nodes: Vec::new(),
            scratch_regions: Vec::new(),
            scratch_path: Vec::new(),
            seen: vec![false; n],
            search: super::search::Search::new(0, 0),
            collect_match_edges: false,
            match_edges: Vec::new(),
        };
        s.adj_start.push(0);
        for row in adjacency {
            for (node, weight, obs) in row {
                s.adj_node.push(node);
                s.adj_weight.push(weight);
                s.adj_obs.push(obs);
            }
            s.adj_start.push(s.adj_node.len() as u32);
        }
        s.search = super::search::Search::new(n, s.adj_node.len());
        s
    }

    fn range(&self, n: u32) -> (usize, usize) {
        (
            self.adj_start[n as usize] as usize,
            self.adj_start[n as usize + 1] as usize,
        )
    }

    /// Index of `target` among `n`'s neighbors (relative to `n`'s row).
    pub fn index_of_neighbor(&self, n: u32, target: u32) -> usize {
        let (s, e) = self.range(n);
        (s..e)
            .position(|i| self.adj_node[i] == target)
            .expect("neighbor not found")
    }

    // -------------------------------------------------------------- arenas

    pub fn alloc_region(&mut self) -> u32 {
        let r = match self.free_regions.pop() {
            Some(r) => r,
            None => {
                self.regions.push(Region {
                    blossom_parent: NONE,
                    blossom_parent_top: NONE,
                    alt_tree_node: NONE,
                    radius: Varying(1),
                    tracker: Tracker::default(),
                    match_region: NONE,
                    match_edge: CEdge::EMPTY,
                    blossom_children: Vec::new(),
                    shell_area: Vec::new(),
                });
                (self.regions.len() - 1) as u32
            }
        };
        let reg = &mut self.regions[r as usize];
        reg.blossom_parent = NONE;
        reg.blossom_parent_top = r;
        reg.alt_tree_node = NONE;
        reg.radius = Varying(1);
        reg.tracker = Tracker::default();
        reg.match_region = NONE;
        reg.match_edge = CEdge::EMPTY;
        reg.blossom_children.clear();
        reg.shell_area.clear();
        r
    }

    pub fn free_region(&mut self, r: u32) {
        self.free_regions.push(r);
    }

    pub fn alloc_alt(&mut self, inner: u32, outer: u32, inner_to_outer: CEdge) -> u32 {
        let a = match self.free_alts.pop() {
            Some(a) => a,
            None => {
                self.alts.push(AltNode {
                    inner: NONE,
                    outer: NONE,
                    inner_to_outer: CEdge::EMPTY,
                    parent: AltEdge::EMPTY,
                    children: Vec::new(),
                    visited: false,
                });
                (self.alts.len() - 1) as u32
            }
        };
        let node = &mut self.alts[a as usize];
        node.inner = inner;
        node.outer = outer;
        node.inner_to_outer = inner_to_outer;
        node.parent = AltEdge::EMPTY;
        node.children.clear();
        node.visited = false;
        if inner != NONE {
            self.regions[inner as usize].alt_tree_node = a;
        }
        self.regions[outer as usize].alt_tree_node = a;
        a
    }

    pub fn free_alt(&mut self, a: u32) {
        self.free_alts.push(a);
    }

    pub fn live_alts(&self) -> usize {
        self.alts.len() - self.free_alts.len()
    }

    pub fn live_regions(&self) -> usize {
        self.regions.len() - self.free_regions.len()
    }

    // -------------------------------------------------------------- nodes

    pub fn reset_node(&mut self, n: u32) {
        self.nodes[n as usize] = Node::EMPTY;
    }

    fn local_radius(&self, n: u32) -> Varying {
        let node = &self.nodes[n as usize];
        if node.region_that_arrived_top == NONE {
            return Varying(0);
        }
        self.regions[node.region_that_arrived_top as usize]
            .radius
            .plus(node.wrapped_radius_cached as i64)
    }

    fn compute_wrapped_radius(&self, n: u32) -> i32 {
        let node = &self.nodes[n as usize];
        if node.reached_from_source == NONE {
            return 0;
        }
        let mut total: i64 = 0;
        let mut r = node.region_that_arrived;
        while r != node.region_that_arrived_top {
            total += self.regions[r as usize].radius.y();
            r = self.regions[r as usize].blossom_parent;
        }
        (total - node.radius_of_arrival) as i32
    }

    pub fn heir_region_on_shatter(&self, n: u32) -> u32 {
        let node = &self.nodes[n as usize];
        let mut r = node.region_that_arrived;
        loop {
            let p = self.regions[r as usize].blossom_parent;
            if p == node.region_that_arrived_top {
                return r;
            }
            r = p;
        }
    }

    /// Next collision of the node: (neighbor index relative to the node's row, time).
    fn find_next_event(&self, n: u32) -> (usize, i64) {
        let rad1 = self.local_radius(n);
        let (s, e) = self.range(n);
        let mut best_time = i64::MAX;
        let mut best = usize::MAX;
        let mut start = s;
        let has_boundary = s < e && self.adj_node[s] == NONE;
        if rad1.is_growing() {
            if has_boundary {
                let t = self.adj_weight[s] as i64 - rad1.y();
                if t < best_time {
                    best_time = t;
                    best = 0;
                }
                start += 1;
            }
            let top = self.nodes[n as usize].region_that_arrived_top;
            let edges = self.adj_node[start..e]
                .iter()
                .zip(&self.adj_weight[start..e]);
            for (i, (&nb, &w)) in edges.enumerate() {
                if self.nodes[nb as usize].region_that_arrived_top == top {
                    continue;
                }
                let rad2 = self.local_radius(nb);
                if rad2.is_shrinking() {
                    continue;
                }
                let mut t = w as i64 - rad1.y() - rad2.y();
                if rad2.is_growing() {
                    t >>= 1;
                }
                if t < best_time {
                    best_time = t;
                    best = start + i - s;
                }
            }
        } else {
            if has_boundary {
                start += 1;
            }
            let edges = self.adj_node[start..e]
                .iter()
                .zip(&self.adj_weight[start..e]);
            for (i, (&nb, &w)) in edges.enumerate() {
                let rad2 = self.local_radius(nb);
                if rad2.is_growing() {
                    let t = w as i64 - rad1.y() - rad2.y();
                    if t < best_time {
                        best_time = t;
                        best = start + i - s;
                    }
                }
            }
        }
        (best, best_time)
    }

    pub fn reschedule_node(&mut self, n: u32) {
        let (i, t) = self.find_next_event(n);
        let node = &mut self.nodes[n as usize];
        if i == usize::MAX {
            node.tracker.set_none();
        } else {
            let ev = Event {
                kind: EventKind::Node,
                target: n,
                time: t as u32,
            };
            node.tracker.set_desired(ev, &mut self.queue);
        }
    }

    fn schedule_tentative_shrink(&mut self, r: u32) {
        let reg = &self.regions[r as usize];
        let t = match reg.shell_area.last() {
            None => reg.radius.y(),
            Some(&n) => self.local_radius(n).y(),
        };
        let ev = Event {
            kind: EventKind::Region,
            target: r,
            time: t as u32,
        };
        self.regions[r as usize]
            .tracker
            .set_desired(ev, &mut self.queue);
    }

    pub fn region_created_at_empty_node(&mut self, r: u32, n: u32) {
        let node = &mut self.nodes[n as usize];
        node.reached_from_source = n;
        node.radius_of_arrival = 0;
        node.region_that_arrived = r;
        node.region_that_arrived_top = r;
        node.wrapped_radius_cached = 0;
        self.regions[r as usize].shell_area.push(n);
        self.reschedule_node(n);
    }

    /// `region` reaches `empty` from `from` along `from`'s neighbor `k` (relative index).
    fn region_arriving_at_empty_node(&mut self, region: u32, empty: u32, from: u32, k: usize) {
        let edge_obs = self.adj_obs[self.range(from).0 + k];
        let f = self.nodes[from as usize];
        let reg = &self.regions[region as usize];
        let radius = reg.radius.at(self.queue.cur_time);
        let top = reg.blossom_parent_top;
        let node = &mut self.nodes[empty as usize];
        node.observables_crossed = f.observables_crossed ^ edge_obs;
        node.reached_from_source = f.reached_from_source;
        node.radius_of_arrival = radius;
        node.region_that_arrived = region;
        node.region_that_arrived_top = top;
        self.nodes[empty as usize].wrapped_radius_cached = self.compute_wrapped_radius(empty);
        self.regions[region as usize].shell_area.push(empty);
        self.reschedule_node(empty);
    }

    fn region_shrinking(&mut self, r: u32) -> MwpmEvent {
        let reg = &self.regions[r as usize];
        if reg.shell_area.is_empty() {
            self.blossom_shattering(r)
        } else if reg.shell_area.len() == 1 && reg.blossom_children.is_empty() {
            self.degenerate_implosion(r)
        } else {
            let leaving = self.regions[r as usize].shell_area.pop().unwrap();
            let tracker = self.nodes[leaving as usize].tracker;
            self.nodes[leaving as usize] = Node {
                tracker,
                ..Node::EMPTY
            };
            self.reschedule_node(leaving);
            self.schedule_tentative_shrink(r);
            MwpmEvent::None
        }
    }

    fn neighbor_interaction(&mut self, src: u32, k: usize, dst: u32) -> MwpmEvent {
        let (s, d) = (self.nodes[src as usize], self.nodes[dst as usize]);
        if s.region_that_arrived != NONE && d.region_that_arrived == NONE {
            self.region_arriving_at_empty_node(s.region_that_arrived_top, dst, src, k);
            MwpmEvent::None
        } else if d.region_that_arrived != NONE && s.region_that_arrived == NONE {
            let back = self.index_of_neighbor(dst, src);
            self.region_arriving_at_empty_node(d.region_that_arrived_top, src, dst, back);
            MwpmEvent::None
        } else {
            MwpmEvent::RegionHitRegion {
                r1: s.region_that_arrived_top,
                r2: d.region_that_arrived_top,
                edge: CEdge {
                    from: s.reached_from_source,
                    to: d.reached_from_source,
                    obs: s.observables_crossed
                        ^ d.observables_crossed
                        ^ self.adj_obs[self.range(src).0 + k],
                },
            }
        }
    }

    fn region_hit_boundary(&self, n: u32) -> MwpmEvent {
        let node = &self.nodes[n as usize];
        MwpmEvent::RegionHitBoundary {
            region: node.region_that_arrived_top,
            edge: CEdge {
                from: node.reached_from_source,
                to: NONE,
                obs: node.observables_crossed ^ self.adj_obs[self.range(n).0],
            },
        }
    }

    fn degenerate_implosion(&self, r: u32) -> MwpmEvent {
        let a = &self.alts[self.regions[r as usize].alt_tree_node as usize];
        let parent = a.parent;
        MwpmEvent::RegionHitRegion {
            r1: self.alts[parent.node as usize].outer,
            r2: a.outer,
            edge: CEdge {
                from: parent.edge.to,
                to: a.inner_to_outer.to,
                obs: a.inner_to_outer.obs ^ parent.edge.obs,
            },
        }
    }

    fn blossom_shattering(&self, r: u32) -> MwpmEvent {
        let a = &self.alts[self.regions[r as usize].alt_tree_node as usize];
        MwpmEvent::BlossomShatter {
            blossom: r,
            in_parent: self.heir_region_on_shatter(a.parent.edge.from),
            in_child: self.heir_region_on_shatter(a.inner_to_outer.from),
        }
    }

    // -------------------------------------------------------------- region trees

    /// Nodes of the region and all its blossom descendants, in PyMatching's order
    /// (own shell newest first, then each child).
    fn collect_area(&self, r: u32, out: &mut Vec<u32>) {
        let reg = &self.regions[r as usize];
        out.extend(reg.shell_area.iter().rev());
        for c in &reg.blossom_children {
            self.collect_area(c.region, out);
        }
    }

    fn collect_descendants(&self, r: u32, out: &mut Vec<u32>) {
        out.push(r);
        for c in &self.regions[r as usize].blossom_children {
            self.collect_descendants(c.region, out);
        }
    }

    pub fn reschedule_area(&mut self, r: u32) {
        let mut buf = mem::take(&mut self.scratch_nodes);
        buf.clear();
        self.collect_area(r, &mut buf);
        for &n in &buf {
            self.reschedule_node(n);
        }
        self.scratch_nodes = buf;
    }

    /// Sets the region's top to `top` in every descendant and node; recomputes the
    /// nodes' wrapped radii if asked.
    fn retop(&mut self, r: u32, top: u32, rewrap: bool) {
        let mut regions = mem::take(&mut self.scratch_regions);
        regions.clear();
        self.collect_descendants(r, &mut regions);
        for &d in &regions {
            self.regions[d as usize].blossom_parent_top = top;
            for i in 0..self.regions[d as usize].shell_area.len() {
                let n = self.regions[d as usize].shell_area[i];
                self.nodes[n as usize].region_that_arrived_top = top;
                if rewrap {
                    self.nodes[n as usize].wrapped_radius_cached = self.compute_wrapped_radius(n);
                }
            }
        }
        self.scratch_regions = regions;
    }

    pub fn clear_blossom_parent(&mut self, r: u32) {
        self.regions[r as usize].blossom_parent = NONE;
        self.retop(r, r, true);
    }

    pub fn clear_blossom_parent_ignoring_wrapped_radius(&mut self, r: u32) {
        self.regions[r as usize].blossom_parent = NONE;
        self.retop(r, r, false);
    }

    fn wrap_into_blossom(&mut self, r: u32, blossom: u32) {
        self.regions[r as usize].blossom_parent = blossom;
        self.retop(r, blossom, true);
    }

    pub fn create_blossom(&mut self, children: Vec<RegionEdge>) -> u32 {
        let b = self.alloc_region();
        let t = self.queue.cur_time;
        self.regions[b as usize].radius = Varying::growing_from_zero_at(t);
        for c in &children {
            let reg = &mut self.regions[c.region as usize];
            reg.radius = reg.radius.then_frozen(t);
            self.wrap_into_blossom(c.region, b);
            self.regions[c.region as usize].tracker.set_none();
        }
        self.regions[b as usize].blossom_children = children;
        self.reschedule_area(b);
        b
    }

    pub fn set_region_growing(&mut self, r: u32) {
        let reg = &mut self.regions[r as usize];
        reg.radius = reg.radius.then_growing(self.queue.cur_time);
        reg.tracker.set_none();
        self.reschedule_area(r);
    }

    pub fn set_region_frozen(&mut self, r: u32) {
        let reg = &mut self.regions[r as usize];
        let was_shrinking = reg.radius.is_shrinking();
        reg.radius = reg.radius.then_frozen(self.queue.cur_time);
        reg.tracker.set_none();
        if was_shrinking {
            self.reschedule_area(r);
        }
    }

    pub fn set_region_shrinking(&mut self, r: u32) {
        let reg = &mut self.regions[r as usize];
        reg.radius = reg.radius.then_shrinking(self.queue.cur_time);
        self.schedule_tentative_shrink(r);
        let mut buf = mem::take(&mut self.scratch_nodes);
        buf.clear();
        self.collect_area(r, &mut buf);
        for &n in &buf {
            self.nodes[n as usize].tracker.set_none();
        }
        self.scratch_nodes = buf;
    }

    // -------------------------------------------------------------- event loop

    fn dequeue_decision(&mut self, ev: Event) -> bool {
        match ev.kind {
            EventKind::Node => self.nodes[ev.target as usize]
                .tracker
                .dequeue_decision(ev, &mut self.queue),
            EventKind::Region => self.regions[ev.target as usize]
                .tracker
                .dequeue_decision(ev, &mut self.queue),
            EventKind::None => true,
        }
    }

    fn look_at_node(&mut self, n: u32) -> MwpmEvent {
        let (i, t) = self.find_next_event(n);
        let ev = |time| Event {
            kind: EventKind::Node,
            target: n,
            time,
        };
        if t == self.queue.cur_time {
            let now = ev(self.queue.cur_time as u32);
            self.nodes[n as usize]
                .tracker
                .set_desired(now, &mut self.queue);
            let nb = self.adj_node[self.range(n).0 + i];
            if nb == NONE {
                return self.region_hit_boundary(n);
            }
            return self.neighbor_interaction(n, i, nb);
        } else if i != usize::MAX {
            self.nodes[n as usize]
                .tracker
                .set_desired(ev(t as u32), &mut self.queue);
        }
        MwpmEvent::None
    }

    /// Runs the flooding until something needs the matcher's attention.
    pub fn run_until_next_mwpm_notification(&mut self) -> MwpmEvent {
        loop {
            let ev = loop {
                let ev = self.queue.dequeue();
                if self.dequeue_decision(ev) {
                    break ev;
                }
            };
            let out = match ev.kind {
                EventKind::None => return MwpmEvent::None,
                EventKind::Node => self.look_at_node(ev.target),
                EventKind::Region => self.region_shrinking(ev.target),
            };
            if !matches!(out, MwpmEvent::None) {
                return out;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn varying_matches_pymatching_encoding() {
        let v = Varying::growing_from_zero_at(5);
        assert_eq!(v.at(5), 0);
        assert_eq!(v.at(9), 4);
        let f = v.then_frozen(9);
        assert_eq!((f.y(), f.at(100)), (4, 4));
        let s = f.then_shrinking(10);
        assert!(s.is_shrinking());
        assert_eq!(s.at(12), 2);
        let g = s.then_growing(12);
        assert_eq!(g.at(15), 5);
        assert_eq!(Varying(1).plus(3).at(2), 5);
        assert_eq!(Varying(-7 << 2).y(), -7);
    }

    #[test]
    fn widen_picks_the_nearby_time() {
        assert_eq!(widen(5, 3), 5);
        assert_eq!(widen(3, 5), 3);
        assert_eq!(widen(2, (1 << 32) - 1), (1 << 32) + 2);
        assert_eq!(widen(u32::MAX, 1 << 32), (1 << 32) - 1);
        assert_eq!(widen(7, 10 << 32), (10 << 32) + 7);
    }

    #[test]
    fn queue_pops_in_time_order() {
        let mut q = Queue::new();
        let times = [40u32, 3, 3, 17, 1 << 20, 5, 0, 17, 64, 63];
        for (k, &t) in times.iter().enumerate() {
            q.enqueue(Event {
                kind: EventKind::Node,
                target: k as u32,
                time: t,
            });
        }
        let mut out = Vec::new();
        while !q.is_empty() {
            let e = q.dequeue();
            assert_eq!(q.cur_time, e.time as i64);
            out.push(e.time);
        }
        let mut sorted = times.to_vec();
        sorted.sort();
        assert_eq!(out, sorted);
        assert_eq!(q.dequeue().kind, EventKind::None);
    }

    #[test]
    fn tracker_drops_stale_and_postpones_late_events() {
        let mut q = Queue::new();
        let mut t = Tracker::default();
        let ev = |time| Event {
            kind: EventKind::Node,
            target: 0,
            time,
        };
        t.set_desired(ev(10), &mut q);
        t.set_desired(ev(4), &mut q); // earlier: queued again
        t.set_desired(ev(12), &mut q); // later: not queued, desired moves to 12
        let e = q.dequeue();
        assert_eq!(e.time, 4);
        assert!(!t.dequeue_decision(e, &mut q)); // postponed to 12
        let e = q.dequeue();
        assert_eq!(e.time, 10);
        assert!(!t.dequeue_decision(e, &mut q)); // stale
        let e = q.dequeue();
        assert_eq!(e.time, 12);
        assert!(t.dequeue_decision(e, &mut q));
        assert!(q.is_empty());
    }
}
