//! Routing keeps what a circuit does, and every gate acts on connected qubits.

use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::{Rng, SeedableRng};
use rusq_core::{Gate, QuantumCircuit, RusqError};
use rusq_sim::{DensityMatrixSimulator, StatevectorSimulator};
use rusq_transpile::{
    CouplingMap, Device, Routed, SabreRouter, TranspilerPass, TwoQubitGate, for_device,
};
use std::collections::BTreeMap;

fn circuit(qubits: usize, bits: usize) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", qubits);
    if bits > 0 {
        qc.add_classical_register("c", bits);
    }
    qc
}

fn map(num_qubits: usize, edges: &[(usize, usize)]) -> CouplingMap {
    let mut map = CouplingMap::new(num_qubits);
    edges.iter().for_each(|&(a, b)| map.add_edge(a, b));
    map
}

/// A router with few trials, to test many circuits.
fn router(coupling_map: &CouplingMap) -> SabreRouter {
    SabreRouter {
        trials: 2,
        ..SabreRouter::new(coupling_map.clone())
    }
}

fn swaps(gates: &[Gate]) -> usize {
    let swaps = gates.iter().map(|gate| match gate {
        Gate::SWAP(..) => 1,
        Gate::If { then_branch, .. } => swaps(then_branch),
        _ => 0,
    });
    swaps.sum()
}

fn assert_connected(gates: &[Gate], device: &CouplingMap) {
    for gate in gates {
        match (gate, &gate.qubits()[..]) {
            (Gate::If { then_branch, .. }, _) => assert_connected(then_branch, device),
            (Gate::Barrier(_), _) | (_, [] | [_]) => {}
            (_, &[a, b]) => assert!(device.is_connected(a, b), "{gate:?}"),
            _ => panic!("{gate:?}"),
        }
    }
}

/// The average state of all shots, with the bits copied to the qubits `copies`.
fn average(
    qc: &QuantumCircuit,
    copies: &[usize],
) -> impl Fn(usize, usize) -> num_complex::Complex64 {
    let mut qc = qc.clone();
    for (bit, &copy) in copies.iter().enumerate() {
        let mut flip = circuit(qc.num_qubits, qc.num_bits);
        flip.x(copy);
        qc.if_true(bit, flip);
    }
    let state = DensityMatrixSimulator.simulate(&qc).unwrap().data;
    move |i, j| state[[i, j]]
}

/// The last qubits of `qc`, one for each bit, must be idle: here they show the bits.
fn assert_same(qc: &QuantumCircuit, routed: &Routed) {
    let copies: Vec<usize> = (qc.num_qubits - qc.num_bits..qc.num_qubits).collect();
    let at = &routed.final_layout;
    let a = average(qc, &copies);
    let copies: Vec<usize> = copies.iter().map(|&q| at[q]).collect();
    let b = average(&routed.circuit, &copies);
    let on_device = |i: usize| (0..at.len()).map(|q| (i >> q & 1) << at[q]).sum();
    for i in 0..1 << qc.num_qubits {
        for j in 0..1 << qc.num_qubits {
            let far = (a(i, j) - b(on_device(i), on_device(j))).norm();
            assert!(far < 1e-9, "{far}: {:?}", qc.instructions);
        }
    }
}

fn two_qubit_gate(qc: &mut QuantumCircuit, a: usize, b: usize, rng: &mut StdRng) {
    match rng.gen_range(0..7) {
        0 => qc.cx(a, b),
        1 => qc.cz(a, b),
        2 => qc.swap(a, b),
        3 => qc.crx(a, b, rng.gen_range(-3.0..3.0)),
        4 => qc.cp(a, b, rng.gen_range(-3.0..3.0)),
        5 => qc.rxx(a, b, rng.gen_range(-3.0..3.0)),
        _ => qc.ecr(a, b),
    }
}

/// Gates on the first `n` qubits: also measurements, resets, barriers and `if` in `if`.
fn random_gates(qc: &mut QuantumCircuit, n: usize, num: usize, depth: usize, rng: &mut StdRng) {
    for _ in 0..num {
        let (a, bit) = (rng.gen_range(0..n), rng.gen_range(0..qc.num_bits));
        let b = (a + rng.gen_range(1..n)) % n;
        match rng.gen_range(0..16) {
            0 => qc.measure(a, bit),
            1 => qc.reset(a),
            2 => qc.barrier(),
            3 => qc.barrier_qubits(vec![a, b]),
            4..6 if depth > 0 => {
                let mut body = circuit(qc.num_qubits, qc.num_bits);
                random_gates(&mut body, n, 4, depth - 1, rng);
                qc.if_eq(bit, rng.gen_bool(0.5), body);
            }
            4..9 => qc.u(a, rng.gen_range(0.0..3.0), rng.gen_range(0.0..3.0), 0.4),
            _ => two_qubit_gate(qc, a, b, rng),
        }
    }
}

fn devices() -> Vec<CouplingMap> {
    vec![
        CouplingMap::linear(6),
        CouplingMap::ring(7),
        CouplingMap::grid(2, 3),
        map(6, &[(0, 1), (0, 2), (0, 3), (0, 4), (0, 5)]),
        map(7, &[(6, 2), (2, 4), (4, 0), (0, 5), (5, 3), (3, 1), (4, 5)]),
        // Two parts; the gates of a circuit fit into one of them.
        map(7, &[(6, 1), (1, 4), (4, 2), (2, 6), (0, 3)]),
        CouplingMap::fully_connected(6),
    ]
}

#[test]
fn random_circuits_do_the_same() {
    let mut rng = StdRng::seed_from_u64(1);
    for device in devices() {
        for round in 0..25 {
            let mut qc = circuit(6, 2);
            random_gates(&mut qc, 4, 14, 2, &mut rng);
            if round % 2 == 0 {
                (0..2).for_each(|q| qc.measure(q, 1 - q));
            }
            let mut router = router(&device);
            if round % 3 == 0 && device != devices()[5] {
                let mut places: Vec<usize> = (0..device.num_qubits).collect();
                places.shuffle(&mut rng);
                router.layout = Some(places[..6].to_vec());
            }
            let routed = router.route(&qc).unwrap();
            if let Some(layout) = router.layout {
                assert_eq!(layout, routed.initial_layout);
            }
            assert_eq!(routed.circuit.num_qubits, device.num_qubits);
            assert_eq!(routed.circuit.num_bits, 2);
            assert_connected(&routed.circuit.instructions, &device);
            assert_same(&qc, &routed);
            // The gates are the same ones, and only swaps are new.
            let mut before = qc.count_ops();
            let mut after = routed.circuit.count_ops();
            before.remove("swap");
            after.remove("swap");
            let sorted = |ops| BTreeMap::<String, usize>::from_iter(ops);
            assert_eq!(sorted(before), sorted(after));
        }
    }
}

/// The layouts of `for_device`, also if the circuit has swaps of its own.
#[test]
fn layouts_say_where_the_qubits_are() {
    let mut rng = StdRng::seed_from_u64(2);
    for device in devices() {
        for _ in 0..15 {
            let mut gates = circuit(5, 0);
            for _ in 0..9 {
                let a = rng.gen_range(0..4);
                let b = (a + rng.gen_range(1..4)) % 4;
                two_qubit_gate(&mut gates, a, b, &mut rng);
                gates.sx(b);
            }
            // The state at the start is prepared on the device, at the initial layout.
            let angles: Vec<f64> = (0..5).map(|_| rng.gen_range(0.3..3.0)).collect();
            let mut qc = circuit(5, 0);
            (0..5).for_each(|q| qc.ry(q, angles[q]));
            qc.instructions.extend(gates.instructions.clone());
            let routed = [
                router(&device).route(&gates).unwrap(),
                for_device(&gates, &Device::new(device.clone(), TwoQubitGate::Cx), None).unwrap(),
            ];
            for mut routed in routed {
                let mut prepared = circuit(device.num_qubits, 0);
                (0..5).for_each(|q| prepared.ry(routed.initial_layout[q], angles[q]));
                let after = std::mem::take(&mut routed.circuit.instructions);
                prepared.instructions.extend(after);
                routed.circuit = prepared;
                assert_same(&qc, &routed);
            }
        }
    }
}

#[test]
fn no_swaps_if_there_are_places_without() {
    let mut rng = StdRng::seed_from_u64(3);
    let grid = CouplingMap::grid(5, 5);
    // With diagonals there are triangles.
    let mut triangles = grid.clone();
    for q in (0..20).filter(|q| q % 5 != 4) {
        triangles.add_edge(q, q + 6);
    }
    for (device, num_edges) in [(&grid, [5, 12, 20, 30]), (&triangles, [5, 12, 20, 30])] {
        // The connections of a circuit that fits: some of those of the device, renamed.
        for num_edges in num_edges.repeat(5) {
            let mut names: Vec<usize> = (0..25).collect();
            names.shuffle(&mut rng);
            let mut edges: Vec<(usize, usize)> = (0..25)
                .flat_map(|a| device.neighbors(a).into_iter().map(move |b| (a, b)))
                .filter(|(a, b)| a < b)
                .collect();
            edges.shuffle(&mut rng);
            let mut qc = circuit(25, 0);
            for &(a, b) in edges[..num_edges].iter().chain(&edges[..num_edges]) {
                qc.cx(names[a], names[b]);
            }
            let routed = SabreRouter::new(device.clone()).route(&qc).unwrap();
            assert_connected(&routed.circuit.instructions, device);
            assert_eq!(swaps(&routed.circuit.instructions), 0, "{num_edges}");
        }
    }
}

/// Here the scores alone lead in circles: without a way out the search would never end.
#[test]
fn dead_ends() {
    let tree: Vec<(usize, usize)> = (1..9).map(|q| (q, (q - 1) / 2)).collect();
    let on_tree = [
        (4, 6),
        (8, 2),
        (3, 7),
        (5, 1),
        (3, 1),
        (7, 5),
        (8, 2),
        (4, 0),
    ];
    let on_line = [
        (4, 7),
        (6, 3),
        (5, 2),
        (0, 1),
        (4, 1),
        (6, 5),
        (7, 0),
        (3, 2),
    ];
    for (device, pairs) in [(map(9, &tree), on_tree), (CouplingMap::linear(8), on_line)] {
        let n = device.num_qubits;
        let mut qc = circuit(n, 0);
        (0..n).for_each(|q| qc.ry(q, 0.3 + 0.2 * q as f64));
        for (a, b) in pairs {
            qc.cx(a, b);
            qc.sx(a);
        }
        let router = SabreRouter {
            layout: Some((0..n).collect()),
            trials: 1,
            ..SabreRouter::new(device.clone())
        };
        let routed = router.route(&qc).unwrap();
        assert_connected(&routed.circuit.instructions, &device);
        let state = |qc| StatevectorSimulator.run_statevector(qc).unwrap();
        let (a, b) = (state(&qc), state(&routed.circuit));
        let at = &routed.final_layout;
        let on_device = |i: usize| (0..n).map(|q| (i >> q & 1) << at[q]).sum::<usize>();
        assert!((0..1 << n).all(|i| (a[i] - b[on_device(i)]).norm() < 1e-12));
    }
}

/// Gates do not cross a barrier, whatever is on the qubits.
#[test]
fn barriers_keep_the_order() {
    let device = CouplingMap::linear(4);
    for barrier in [vec![], vec![0, 1, 2, 3]] {
        let mut qc = circuit(4, 0);
        (0..4).for_each(|q| qc.h(q));
        qc.cx(0, 1);
        qc.barrier_qubits(barrier);
        qc.cx(2, 3);
        (0..4).for_each(|q| qc.x(q));
        qc.cx(1, 3);
        qc.cx(0, 2);
        qc.cx(0, 3);
        let gates = router(&device).route(&qc).unwrap().circuit.instructions;
        let at = gates.iter().position(|g| g.name() == "barrier").unwrap();
        let count = |gates: &[Gate], name| gates.iter().filter(|g| g.name() == name).count();
        assert_eq!((count(&gates[..at], "h"), count(&gates[at..], "x")), (4, 4));
        assert_eq!(
            (count(&gates[..at], "cx"), count(&gates[at..], "cx")),
            (1, 4)
        );
    }
}

#[test]
fn circuits_that_fit_stay() {
    let mut qc = circuit(5, 5);
    for q in [3, 1, 2, 0, 3] {
        qc.h(q);
        qc.cx(q, q + 1);
        qc.swap(q + 1, q);
    }
    qc.measure_all();
    let routed = router(&CouplingMap::linear(6)).route(&qc).unwrap();
    assert_eq!(routed.initial_layout, [0, 1, 2, 3, 4]);
    assert_eq!(routed.final_layout, [0, 1, 2, 3, 4]);
    let same = |gates: &[Gate]| {
        let on = |q| gates.iter().filter(move |g| g.qubits().contains(&q));
        (0..5)
            .map(|q| format!("{:?}", on(q).collect::<Vec<_>>()))
            .collect::<Vec<_>>()
    };
    assert_eq!(
        same(&routed.circuit.instructions),
        same(&qc.instructions),
        "the same gates on each qubit in the same order"
    );
}

#[test]
fn a_given_layout() {
    let mut router = SabreRouter::new(CouplingMap::linear(4));
    let mut qc = circuit(4, 0);
    qc.cx(0, 3);
    qc.h(0);
    // The router itself finds places next to each other.
    assert_eq!(swaps(&router.route(&qc).unwrap().circuit.instructions), 0);
    router.layout = Some(vec![0, 1, 2, 3]);
    let routed = router.route(&qc).unwrap();
    assert_eq!(swaps(&routed.circuit.instructions), 2);
    assert_eq!(routed.circuit.instructions.len(), 4);
    let h = routed.circuit.instructions.last().unwrap();
    assert!(matches!(h, Gate::H(q) if q.0 == routed.final_layout[0]));

    for wrong in [
        vec![0, 1, 2],
        vec![0, 1, 2, 2],
        vec![0, 1, 2, 4],
        vec![0; 5],
    ] {
        router.layout = Some(wrong);
        let error = router.route(&qc).unwrap_err();
        assert!(matches!(error, RusqError::InvalidLayout(_)), "{error}");
    }
}

/// A swap of a qubit that is measured already would only cost time.
#[test]
fn final_measurements_stay_at_the_end() {
    let mut rng = StdRng::seed_from_u64(4);
    for _ in 0..20 {
        let mut qc = circuit(6, 6);
        for q in 0..6 {
            for _ in 0..3 {
                let b = (q + rng.gen_range(1..6 - q.min(4))).min(5);
                if b != q {
                    qc.cx(q, b);
                }
            }
            // Later gates do not act on this qubit any more.
            qc.measure(q, q);
        }
        let routed = router(&CouplingMap::linear(6)).route(&qc).unwrap();
        let gates = &routed.circuit.instructions;
        let first = gates.iter().position(|g| g.name() == "measure").unwrap();
        assert_eq!(gates.len() - first, 6, "{gates:?}");
    }
}

/// The number of two-qubit gates is what the router is for. These numbers are what it
/// reached when it was written; a small change to it may move them a little.
#[test]
fn few_two_qubit_gates() {
    let count = |qc: &QuantumCircuit, device: CouplingMap| {
        let out = for_device(qc, &Device::new(device, TwoQubitGate::Cz), None).unwrap();
        out.circuit.count_ops()["cz"]
    };
    let mut chain = circuit(20, 0);
    (0..19).rev().for_each(|q| chain.cx(q, (q + 7) % 20));
    let mut rng = StdRng::seed_from_u64(5);
    let mut random = circuit(16, 0);
    for _ in 0..100 {
        let a = rng.gen_range(0..16);
        random.cx(a, (a + rng.gen_range(1..16)) % 16);
        random.sx(a);
        random.t(a);
    }
    let qft = rusq_algorithms::qft(12);
    let counts = [
        count(&chain, CouplingMap::linear(20)),
        count(&qft, CouplingMap::linear(12)),
        count(&qft, CouplingMap::grid(4, 4)),
        count(&random, CouplingMap::grid(4, 4)),
        count(&random, CouplingMap::ring(20)),
    ];
    let limits = [19, 205, 210, 305, 765];
    assert!(
        counts.iter().zip(limits).all(|(n, max)| *n <= max),
        "{counts:?}"
    );
}

#[test]
fn parameters_stay_and_larger_gates_are_errors() {
    let theta = rusq_core::Parameter::new("theta");
    let router = SabreRouter {
        layout: Some(vec![0, 1, 2]),
        ..SabreRouter::new(CouplingMap::linear(3))
    };
    let mut qc = circuit(3, 0);
    qc.barrier_qubits(vec![0, 2]);
    qc.rzz(0, 2, theta.clone() * 2.0);
    let routed = router.run(qc).unwrap();
    let names: Vec<String> = routed.instructions.iter().map(|g| g.name()).collect();
    assert_eq!(names, ["barrier", "swap", "rzz"]);
    assert_eq!(routed.parameters(), [theta]);

    let mut qc = circuit(3, 0);
    qc.cswap(0, 1, 2);
    let error = router.run(qc).unwrap_err();
    assert!(matches!(error, RusqError::UnsupportedGate(_)), "{error}");
}

#[test]
fn circuits_that_cannot_be_routed_are_errors() {
    let error = |qc: &QuantumCircuit, device: &CouplingMap| router(device).route(qc).unwrap_err();
    let mut twice = circuit(2, 0);
    twice.cx(1, 1);
    let e = error(&twice, &CouplingMap::linear(2));
    assert!(matches!(e, RusqError::DuplicateQubit(1)), "{e}");

    let e = error(&circuit(3, 0), &CouplingMap::linear(2));
    let text = "The circuit needs 3 qubits, the device has 2";
    assert_eq!(e.to_string(), text);

    // Two halves without a connection; one of the gates is inside of an `if`.
    let halves = map(4, &[(0, 1), (2, 3)]);
    let mut body = circuit(4, 0);
    body.cx(1, 2);
    let mut qc = circuit(4, 1);
    qc.cx(0, 1);
    qc.if_true(0, body);
    let e = error(&qc, &halves);
    assert!(matches!(e, RusqError::InvalidLayout(_)), "{e}");
    let fixed = SabreRouter {
        layout: Some(vec![0, 1, 2, 3]),
        ..SabreRouter::new(halves.clone())
    };
    let e = fixed.route(&qc).unwrap_err();
    assert!(matches!(e, RusqError::NotConnected(1, 2)), "{e}");
    // Three qubits with gates between all of them need the larger part.
    let parts = map(5, &[(0, 1), (1, 2), (3, 4)]);
    let mut qc = circuit(5, 0);
    for (a, b) in [(0, 1), (2, 3), (3, 4), (4, 2)] {
        qc.cx(a, b);
    }
    let routed = router(&parts).route(&qc).unwrap();
    assert_connected(&routed.circuit.instructions, &parts);
    // Two pairs fit, whatever their numbers are.
    let mut pairs = circuit(4, 0);
    pairs.cx(0, 3);
    pairs.cx(2, 1);
    let routed = router(&halves).route(&pairs).unwrap();
    assert_connected(&routed.circuit.instructions, &halves);
}

#[test]
fn nothing_to_route() {
    for (qubits, size) in [(0, 0), (0, 3), (2, 2), (1, 1)] {
        let mut device = CouplingMap::new(size);
        if size > 1 {
            device.add_edge(0, 1);
        }
        let routed = router(&device).route(&circuit(qubits, 0)).unwrap();
        assert_eq!(routed.circuit.num_qubits, size);
        assert!(routed.circuit.instructions.is_empty());
    }
}

#[test]
fn the_same_circuit_every_time() {
    let mut qc = circuit(25, 0);
    (0..12).for_each(|k| qc.cx(k, 24 - k));
    (0..12).for_each(|k| qc.cx(k, 23 - k));
    (0..24).for_each(|k| qc.cx(k, 7 * k % 25 + usize::from(6 * k % 25 == 0)));
    // A new map each time: with a hash set each would have another order.
    let route = || format!("{:?}", router(&CouplingMap::grid(5, 5)).route(&qc).unwrap());
    let first = route();
    assert!(first.contains("SWAP"));
    assert!((0..5).all(|_| route() == first));
}
