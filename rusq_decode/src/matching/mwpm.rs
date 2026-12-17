//! The matcher: alternating trees, blossoms, and reading the matching out.
//!
//! A line-by-line port of PyMatching 2's `Mwpm`, `AltTreeNode` and the decoding driver
//! (`process_timeline_until_completion`, `shatter_blossom_and_extract_matches`).

use super::flooder::{AltEdge, CEdge, MwpmEvent, NONE, RegionEdge, Solver};
use std::mem;

pub(crate) const NO_PERFECT_MATCHING: &str = "No perfect matching could be found. This likely means that the \
     syndrome has odd parity in the support of a connected component without a boundary.";

/// Observables flipped and total integer weight of (part of) a matching.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct MatchingResult {
    pub obs: u64,
    pub weight: i64,
}

impl std::ops::AddAssign for MatchingResult {
    fn add_assign(&mut self, rhs: MatchingResult) {
        self.obs ^= rhs.obs;
        self.weight += rhs.weight;
    }
}

/// Removes the first element matching `pred` by moving the last element into its place.
fn unstable_erase(v: &mut Vec<AltEdge>, pred: impl Fn(&AltEdge) -> bool) {
    if let Some(i) = v.iter().position(pred) {
        v.swap_remove(i);
    }
}

impl Solver {
    fn add_match(&mut self, r: u32, other: u32, edge: CEdge) {
        let a = &mut self.regions[r as usize];
        a.match_region = other;
        a.match_edge = edge;
        let b = &mut self.regions[other as usize];
        b.match_region = r;
        b.match_edge = edge.reversed();
    }

    fn add_child(&mut self, parent: u32, child: AltEdge) {
        self.alts[parent as usize].children.push(child);
        self.alts[child.node as usize].parent = AltEdge {
            node: parent,
            edge: child.edge.reversed(),
        };
    }

    fn make_child(
        &mut self,
        parent: u32,
        inner: u32,
        outer: u32,
        inner_to_outer: CEdge,
        edge: CEdge,
    ) -> u32 {
        let child = self.alloc_alt(inner, outer, inner_to_outer);
        self.add_child(parent, AltEdge { node: child, edge });
        child
    }

    /// Re-roots the alternating tree at `a`. PyMatching recurses up the parent chain;
    /// this walks it and applies the same steps root-side first.
    fn become_root(&mut self, a: u32) {
        let mut path = mem::take(&mut self.scratch_path);
        path.clear();
        path.push(a);
        while self.alts[*path.last().unwrap() as usize].parent.node != NONE {
            let p = self.alts[*path.last().unwrap() as usize].parent.node;
            path.push(p);
        }
        for k in (0..path.len() - 1).rev() {
            let node = path[k];
            let old_parent = self.alts[node as usize].parent.node;
            let (inner, parent_edge, i2o) = {
                let n = &self.alts[node as usize];
                (n.inner, n.parent.edge, n.inner_to_outer)
            };
            self.alts[old_parent as usize].inner = inner;
            self.alts[old_parent as usize].inner_to_outer = parent_edge;
            self.alts[node as usize].inner = NONE;
            unstable_erase(&mut self.alts[old_parent as usize].children, |x| {
                x.node == node
            });
            self.alts[node as usize].parent = AltEdge::EMPTY;
            self.add_child(
                node,
                AltEdge {
                    node: old_parent,
                    edge: i2o.reversed(),
                },
            );
            self.alts[node as usize].inner_to_outer = CEdge::EMPTY;
        }
        self.scratch_path = path;
    }

    fn most_recent_common_ancestor(&mut self, a: u32, b: u32) -> u32 {
        let (mut this, mut other) = (a, b);
        self.alts[this as usize].visited = true;
        self.alts[other as usize].visited = true;
        let common = loop {
            let this_parent = self.alts[this as usize].parent.node;
            let other_parent = self.alts[other as usize].parent.node;
            if this_parent == NONE && other_parent == NONE {
                return NONE;
            }
            if this_parent != NONE {
                this = this_parent;
                if self.alts[this as usize].visited {
                    break this;
                }
                self.alts[this as usize].visited = true;
            }
            if other_parent != NONE {
                other = other_parent;
                if self.alts[other as usize].visited {
                    break other;
                }
                self.alts[other as usize].visited = true;
            }
        };
        self.alts[common as usize].visited = false;
        let mut p = self.alts[common as usize].parent.node;
        while p != NONE && self.alts[p as usize].visited {
            self.alts[p as usize].visited = false;
            p = self.alts[p as usize].parent.node;
        }
        common
    }

    /// Removes the path from `a` up to (not including) `stop`; returns the orphaned
    /// children and the regions along the path.
    fn prune_upward_path(
        &mut self,
        a: u32,
        stop: u32,
        back: bool,
    ) -> (Vec<AltEdge>, Vec<RegionEdge>) {
        let mut orphans = Vec::new();
        let mut path = Vec::new();
        let mut current = a;
        while current != stop {
            let children = mem::take(&mut self.alts[current as usize].children);
            orphans.extend(children);
            let n = &self.alts[current as usize];
            let parent = n.parent;
            let parent_outer = self.alts[parent.node as usize].outer;
            if back {
                path.push(RegionEdge {
                    region: n.inner,
                    edge: n.inner_to_outer,
                });
                path.push(RegionEdge {
                    region: parent_outer,
                    edge: parent.edge.reversed(),
                });
            } else {
                path.push(RegionEdge {
                    region: n.outer,
                    edge: n.inner_to_outer.reversed(),
                });
                path.push(RegionEdge {
                    region: n.inner,
                    edge: parent.edge,
                });
            }
            let (outer, inner) = (n.outer, n.inner);
            unstable_erase(&mut self.alts[parent.node as usize].children, |x| {
                x.node == current
            });
            self.regions[outer as usize].alt_tree_node = NONE;
            self.regions[inner as usize].alt_tree_node = NONE;
            self.free_alt(current);
            current = parent.node;
        }
        (orphans, path)
    }

    fn shatter_descendants_into_matches_and_freeze(&mut self, a: u32) {
        let children = mem::take(&mut self.alts[a as usize].children);
        for c in &children {
            self.shatter_descendants_into_matches_and_freeze(c.node);
        }
        let (inner, outer, i2o) = {
            let n = &self.alts[a as usize];
            (n.inner, n.outer, n.inner_to_outer)
        };
        if inner != NONE {
            self.alts[a as usize].parent = AltEdge::EMPTY;
            self.add_match(inner, outer, i2o);
            self.set_region_frozen(inner);
            self.set_region_frozen(outer);
            self.regions[inner as usize].alt_tree_node = NONE;
            self.regions[outer as usize].alt_tree_node = NONE;
        }
        if outer != NONE {
            self.regions[outer as usize].alt_tree_node = NONE;
        }
        self.free_alt(a);
    }

    fn handle_tree_hitting_boundary(&mut self, region: u32, edge: CEdge) {
        let a = self.regions[region as usize].alt_tree_node;
        self.become_root(a);
        self.shatter_descendants_into_matches_and_freeze(a);
        self.regions[region as usize].match_region = NONE;
        self.regions[region as usize].match_edge = edge;
        self.set_region_frozen(region);
    }

    fn handle_tree_hitting_boundary_match(&mut self, unmatched: u32, matched: u32, edge: CEdge) {
        let a = self.regions[unmatched as usize].alt_tree_node;
        self.add_match(unmatched, matched, edge);
        self.set_region_frozen(unmatched);
        self.become_root(a);
        self.shatter_descendants_into_matches_and_freeze(a);
    }

    fn handle_tree_hitting_other_tree(&mut self, r1: u32, r2: u32, edge: CEdge) {
        let a1 = self.regions[r1 as usize].alt_tree_node;
        let a2 = self.regions[r2 as usize].alt_tree_node;
        self.become_root(a1);
        self.become_root(a2);
        self.shatter_descendants_into_matches_and_freeze(a1);
        self.shatter_descendants_into_matches_and_freeze(a2);
        self.add_match(r1, r2, edge);
        self.set_region_frozen(r1);
        self.set_region_frozen(r2);
    }

    fn handle_tree_hitting_match(&mut self, unmatched: u32, matched: u32, edge: CEdge) {
        let a = self.regions[unmatched as usize].alt_tree_node;
        let (other, other_edge) = {
            let m = &self.regions[matched as usize];
            (m.match_region, m.match_edge)
        };
        self.make_child(a, matched, other, other_edge, edge);
        for r in [other, matched] {
            self.regions[r as usize].match_region = NONE;
            self.regions[r as usize].match_edge = CEdge::EMPTY;
        }
        self.set_region_shrinking(matched);
        self.set_region_growing(other);
    }

    fn handle_tree_hitting_self(&mut self, r1: u32, r2: u32, edge: CEdge, common: u32) {
        let a1 = self.regions[r1 as usize].alt_tree_node;
        let a2 = self.regions[r2 as usize].alt_tree_node;
        let (orphans1, path1) = self.prune_upward_path(a1, common, true);
        let (orphans2, mut cycle) = self.prune_upward_path(a2, common, false);
        cycle.extend(path1.iter().rev());
        cycle.push(RegionEdge { region: r1, edge });
        let outer = self.alts[common as usize].outer;
        self.regions[outer as usize].alt_tree_node = NONE;
        let blossom = self.create_blossom(cycle);
        self.alts[common as usize].outer = blossom;
        self.regions[blossom as usize].alt_tree_node = common;
        for c in orphans1.into_iter().chain(orphans2) {
            self.add_child(common, c);
        }
    }

    fn handle_blossom_shattering(&mut self, blossom: u32, in_parent: u32, in_child: u32) {
        let cycle = mem::take(&mut self.regions[blossom as usize].blossom_children);
        for c in &cycle {
            self.clear_blossom_parent(c.region);
        }
        let blossom_alt = self.regions[blossom as usize].alt_tree_node;
        let n = cycle.len();
        let mut parent_idx = 0;
        let mut child_idx = 0;
        for (i, c) in cycle.iter().enumerate() {
            if c.region == in_parent {
                parent_idx = i;
            }
            if c.region == in_child {
                child_idx = i;
            }
        }
        let gap = (child_idx + n - parent_idx) % n;
        let mut current = self.alts[blossom_alt as usize].parent.node;
        unstable_erase(&mut self.alts[current as usize].children, |x| {
            x.node == blossom_alt
        });
        let mut child_edge = self.alts[blossom_alt as usize].parent.edge.reversed();
        let (evens_start, evens_end);
        if gap.is_multiple_of(2) {
            evens_start = child_idx + 1;
            evens_end = child_idx + n - gap;
            for i in (parent_idx..parent_idx + gap).step_by(2) {
                let (a, b) = (cycle[i % n], cycle[(i + 1) % n]);
                current = self.make_child(current, a.region, b.region, a.edge, child_edge);
                child_edge = b.edge;
                self.set_region_shrinking(a.region);
                self.set_region_growing(b.region);
            }
        } else {
            evens_start = parent_idx + 1;
            evens_end = parent_idx + gap;
            for i in (0..n - gap).step_by(2) {
                let k1 = (parent_idx + n - i) % n;
                let k2 = (parent_idx + n - i - 1) % n;
                let k3 = (parent_idx + n - i - 2) % n;
                let (a, b) = (cycle[k1], cycle[k2]);
                current =
                    self.make_child(current, a.region, b.region, b.edge.reversed(), child_edge);
                child_edge = cycle[k3].edge.reversed();
                self.set_region_shrinking(a.region);
                self.set_region_growing(b.region);
            }
        }
        for j in (evens_start..evens_end).step_by(2) {
            let (a, b) = (cycle[j % n], cycle[(j + 1) % n]);
            self.add_match(a.region, b.region, a.edge);
            self.reschedule_area(a.region);
            self.reschedule_area(b.region);
        }
        let inner = cycle[child_idx].region;
        self.alts[blossom_alt as usize].inner = inner;
        self.set_region_shrinking(inner);
        self.regions[inner as usize].alt_tree_node = blossom_alt;
        self.add_child(
            current,
            AltEdge {
                node: blossom_alt,
                edge: child_edge,
            },
        );
        self.free_region(blossom);
    }

    fn handle_region_hit_region(&mut self, r1: u32, r2: u32, edge: CEdge) {
        let a1 = self.regions[r1 as usize].alt_tree_node;
        let a2 = self.regions[r2 as usize].alt_tree_node;
        if a1 != NONE && a2 != NONE {
            let common = self.most_recent_common_ancestor(a1, a2);
            if common == NONE {
                self.handle_tree_hitting_other_tree(r1, r2, edge);
            } else {
                self.handle_tree_hitting_self(r1, r2, edge, common);
            }
        } else if a1 != NONE {
            if self.regions[r2 as usize].match_region != NONE {
                self.handle_tree_hitting_match(r1, r2, edge);
            } else {
                self.handle_tree_hitting_boundary_match(r1, r2, edge);
            }
        } else if self.regions[r1 as usize].match_region != NONE {
            self.handle_tree_hitting_match(r2, r1, edge.reversed());
        } else {
            self.handle_tree_hitting_boundary_match(r2, r1, edge.reversed());
        }
    }

    fn process_event(&mut self, ev: MwpmEvent) {
        match ev {
            MwpmEvent::RegionHitRegion { r1, r2, edge } => {
                self.handle_region_hit_region(r1, r2, edge)
            }
            MwpmEvent::RegionHitBoundary { region, edge } => {
                self.handle_tree_hitting_boundary(region, edge)
            }
            MwpmEvent::BlossomShatter {
                blossom,
                in_parent,
                in_child,
            } => self.handle_blossom_shattering(blossom, in_parent, in_child),
            MwpmEvent::None => {}
        }
    }

    // -------------------------------------------------------------- reading the matching

    fn cleanup_shell_area(&mut self, r: u32) {
        for i in 0..self.regions[r as usize].shell_area.len() {
            let n = self.regions[r as usize].shell_area[i];
            self.reset_node(n);
        }
    }

    fn pair_and_shatter_subblossoms(&mut self, region: u32, res: &mut MatchingResult) -> u32 {
        let children = mem::take(&mut self.regions[region as usize].blossom_children);
        for c in &children {
            self.clear_blossom_parent_ignoring_wrapped_radius(c.region);
        }
        let (m_region, m_edge, radius) = {
            let r = &self.regions[region as usize];
            (r.match_region, r.match_edge, r.radius)
        };
        let sub = self.nodes[m_edge.from as usize].region_that_arrived_top;
        self.regions[sub as usize].match_region = m_region;
        self.regions[sub as usize].match_edge = m_edge;
        if m_region != NONE {
            self.regions[m_region as usize].match_region = sub;
        }
        res.weight += radius.y();
        let n = children.len();
        let index = children.iter().position(|e| e.region == sub).unwrap_or(n);
        for i in (0..n - 1).step_by(2) {
            let re1 = children[(index + i + 1) % n];
            let re2 = children[(index + i + 2) % n];
            self.add_match(re1.region, re2.region, re1.edge);
            *res += self.shatter_blossom_and_extract_matches(re1.region);
        }
        self.free_region(region);
        sub
    }

    fn shatter_blossom_and_extract_matches(&mut self, mut region: u32) -> MatchingResult {
        self.cleanup_shell_area(region);
        let (m, edge, radius, leaf) = {
            let r = &self.regions[region as usize];
            (
                r.match_region,
                r.match_edge,
                r.radius,
                r.blossom_children.is_empty(),
            )
        };
        if m != NONE {
            self.cleanup_shell_area(m);
            let m_reg = &self.regions[m as usize];
            if leaf && m_reg.blossom_children.is_empty() {
                if self.collect_match_edges {
                    self.match_edges.push(edge);
                }
                let res = MatchingResult {
                    obs: edge.obs,
                    weight: radius.y() + m_reg.radius.y(),
                };
                self.free_region(m);
                self.free_region(region);
                return res;
            }
        } else if leaf {
            if self.collect_match_edges {
                self.match_edges.push(edge);
            }
            self.free_region(region);
            return MatchingResult {
                obs: edge.obs,
                weight: radius.y(),
            };
        }
        let mut res = MatchingResult::default();
        if !leaf {
            region = self.pair_and_shatter_subblossoms(region, &mut res);
        }
        let m = self.regions[region as usize].match_region;
        if m != NONE && !self.regions[m as usize].blossom_children.is_empty() {
            self.pair_and_shatter_subblossoms(m, &mut res);
        }
        res += self.shatter_blossom_and_extract_matches(region);
        res
    }

    fn create_detection_event(&mut self, n: u32) {
        let r = self.alloc_region();
        self.alloc_alt(NONE, r, CEdge::EMPTY);
        self.region_created_at_empty_node(r, n);
    }

    /// Clears all state after a failed decode.
    pub fn reset(&mut self) {
        for n in 0..self.nodes.len() {
            self.reset_node(n as u32);
        }
        self.queue.clear();
        self.regions.clear();
        self.free_regions.clear();
        self.alts.clear();
        self.free_alts.clear();
    }

    fn is_user_boundary(&self, d: usize) -> bool {
        d < self.is_boundary_node.len() && self.is_boundary_node[d]
    }

    /// Decodes one shot: observables flipped by the minimum-weight matching, and its
    /// integer weight. `events` must be distinct node indices.
    pub fn decode(&mut self, events: &[usize]) -> Result<MatchingResult, String> {
        let n = self.nodes.len();
        for (k, &d) in events.iter().enumerate() {
            if d >= n {
                for &e in &events[..k] {
                    self.seen[e] = false;
                }
                return Err(format!(
                    "The detection event with index {d} does not correspond to a node in the graph, \
                     which only has {n} nodes."
                ));
            }
            if self.seen[d] {
                for &e in &events[..k] {
                    self.seen[e] = false;
                }
                return Err(format!("Detection event {d} is given more than once."));
            }
            self.seen[d] = true;
        }
        for &d in events {
            self.seen[d] = false;
        }

        self.queue.cur_time = 0;
        if self.negative_events.is_empty() {
            for &d in events {
                if !self.is_user_boundary(d) {
                    self.create_detection_event(d as u32);
                }
            }
        } else {
            // Edges with negative weights are pre-flipped: their detectors toggle.
            for i in 0..self.negative_events.len() {
                let d = self.negative_events[i];
                self.nodes[d as usize].radius_of_arrival = 1;
            }
            for &d in events {
                if self.nodes[d].radius_of_arrival == 0 {
                    if !self.is_user_boundary(d) {
                        self.create_detection_event(d as u32);
                    }
                } else {
                    self.nodes[d].radius_of_arrival = 0;
                }
            }
            for i in 0..self.negative_events.len() {
                let d = self.negative_events[i];
                if self.nodes[d as usize].radius_of_arrival != 0 {
                    self.nodes[d as usize].radius_of_arrival = 0;
                    self.create_detection_event(d);
                }
            }
        }

        loop {
            let ev = self.run_until_next_mwpm_notification();
            if matches!(ev, MwpmEvent::None) {
                break;
            }
            self.process_event(ev);
        }
        if self.live_alts() != 0 {
            self.reset();
            return Err(NO_PERFECT_MATCHING.to_string());
        }

        let mut res = MatchingResult::default();
        for &i in events {
            let node = self.nodes[i];
            if node.region_that_arrived != NONE {
                res += self.shatter_blossom_and_extract_matches(node.region_that_arrived_top);
            }
        }
        for k in 0..self.negative_events.len() {
            let node = self.nodes[self.negative_events[k] as usize];
            if node.region_that_arrived != NONE {
                res += self.shatter_blossom_and_extract_matches(node.region_that_arrived_top);
            }
        }
        res.obs ^= self.negative_obs_mask;
        res.weight += self.negative_weight_sum;
        debug_assert_eq!(self.live_regions(), 0, "regions leaked");
        Ok(res)
    }
}
