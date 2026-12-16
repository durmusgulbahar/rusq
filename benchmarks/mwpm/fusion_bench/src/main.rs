//! Decodes the problems written by gen.py with fusion-blossom (serial solver)
//! and compares against PyMatching's predictions.

use fusion_blossom::mwpm_solver::{PrimalDualSolver, SolverSerial};
use fusion_blossom::util::{SolverInitializer, SyndromePattern};
use serde::Deserialize;
use std::time::Instant;

#[derive(Deserialize)]
struct Problem {
    name: String,
    num_detectors: usize,
    edges: Vec<(i64, i64, i64, u64)>,
    defects: Vec<Vec<usize>>,
    actual: Vec<u8>,
    pymatching_pred: Vec<u8>,
    pymatching_seconds: f64,
}

fn main() {
    let mut paths: Vec<_> = std::env::args().skip(1).collect();
    paths.sort();
    println!("| config | shots | defects/shot | PyMatching LER | fusion LER | same prediction | PyMatching us/shot | fusion us/shot | ratio |");
    println!("|---|---|---|---|---|---|---|---|---|");
    for path in paths {
        let p: Problem = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();

        // Each boundary edge gets its own virtual vertex (no parallel edges).
        let mut vertex_num = p.num_detectors;
        let mut virtual_vertices = Vec::new();
        let mut weighted_edges = Vec::new();
        let mut obs = Vec::new();
        for &(u, v, w, o) in &p.edges {
            let v = if v < 0 {
                virtual_vertices.push(vertex_num);
                vertex_num += 1;
                vertex_num - 1
            } else {
                v as usize
            };
            weighted_edges.push((u as usize, v, w as isize));
            obs.push(o);
        }
        let init = SolverInitializer::new(vertex_num, weighted_edges, virtual_vertices);
        let mut solver = SolverSerial::new(&init);

        let t0 = Instant::now();
        let mut pred = Vec::with_capacity(p.defects.len());
        for defects in &p.defects {
            solver.solve(&SyndromePattern::new_vertices(defects.clone()));
            let flip = solver.subgraph().iter().fold(0u64, |acc, &e| acc ^ obs[e]);
            pred.push((flip & 1) as u8);
            solver.clear();
        }
        let secs = t0.elapsed().as_secs_f64();

        let n = p.defects.len() as f64;
        let ler = |pr: &[u8]| pr.iter().zip(&p.actual).filter(|(a, b)| a != b).count() as f64 / n;
        let same = pred.iter().zip(&p.pymatching_pred).filter(|(a, b)| a == b).count() as f64 / n;
        let mean_defects = p.defects.iter().map(Vec::len).sum::<usize>() as f64 / n;
        let (pm_us, fb_us) = (p.pymatching_seconds / n * 1e6, secs / n * 1e6);
        println!(
            "| {} | {} | {:.1} | {:.5} | {:.5} | {:.4}% | {:.2} | {:.2} | {:.1}x |",
            p.name, n, mean_defects, ler(&p.pymatching_pred), ler(&pred), same * 100.0, pm_us, fb_us, fb_us / pm_us
        );
    }
}
