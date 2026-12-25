//! Runs three small circuits on an IBM device and compares with what should come out.
//!
//! ```text
//! export IBM_API_KEY=... IBM_INSTANCE_CRN=...
//! cargo run --release -p rusq_providers --example ibm                    # lists the devices
//! cargo run --release -p rusq_providers --example ibm ibm_fez            # shows the plan, sends nothing
//! cargo run --release -p rusq_providers --example ibm ibm_fez run        # sends three jobs
//! cargo run --release -p rusq_providers --example ibm ibm_fez result ID  # reads one job
//! ```

use rusq_core::QuantumCircuit;
use rusq_providers::{IbmQuantumProvider, JobId, QuantumProvider};
use rusq_sim::StatevectorSimulator;
use rusq_transpile::{Device, for_device};
use std::env::{args, var};
use std::error::Error;

const SHOTS: usize = 1000;

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = args().skip(1).collect();
    let words: Vec<&str> = args.iter().map(String::as_str).collect();
    let provider = |device: &str| -> Result<IbmQuantumProvider, Box<dyn Error>> {
        let secret = |name| var(name).map_err(|_| format!("{name} is not set"));
        let (key, crn) = (secret("IBM_API_KEY")?, secret("IBM_INSTANCE_CRN")?);
        let provider = IbmQuantumProvider::new(key, crn, device);
        // For a test server.
        Ok(match (var("IBM_LOGIN_URL"), var("IBM_API_URL")) {
            (Ok(login), Ok(api)) => provider.with_urls(login, api),
            _ => provider,
        })
    };
    match words[..] {
        [] => {
            for d in provider("")?.devices()? {
                let (qubits, jobs) = (d.num_qubits, d.queue_length);
                println!(
                    "{}: {qubits} qubits, {}, {jobs} jobs wait",
                    d.name, d.status
                );
            }
        }
        [name] => {
            let device = provider(name)?.device()?;
            for (name, qc) in circuits() {
                plan(name, &qc, &device)?;
            }
        }
        [name, "run"] => {
            let provider = provider(name)?;
            let device = provider.device()?;
            for (name, qc) in circuits() {
                plan(name, &qc, &device)?;
                let job = provider.submit(&qc, SHOTS)?;
                println!("  job {job}");
                let result = provider.result(&job)?;
                // Only these come out without errors.
                let ideal = StatevectorSimulator.run(&qc, SHOTS)?;
                let good: usize = ideal
                    .counts
                    .keys()
                    .filter_map(|k| result.counts.get(k))
                    .sum();
                println!("  right in {good} of {} shots", result.shots);
                print_counts(&result.counts);
            }
        }
        [name, "result", id] => {
            print_counts(&provider(name)?.result(&JobId(id.into()))?.counts);
        }
        _ => return Err("expected: [DEVICE [run | result ID]]".into()),
    }
    Ok(())
}

fn circuits() -> Vec<(&'static str, QuantumCircuit)> {
    let circuit = |n| {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", n);
        qc
    };
    let mut bell = circuit(2);
    bell.h(0);
    bell.cx(0, 1);
    bell.measure_all();

    let mut ghz = circuit(5);
    ghz.h(0);
    (1..5).for_each(|q| ghz.cx(q - 1, q));
    ghz.measure_all();

    // Bernstein-Vazirani: the result is always 110111. One qubit has gates with five others,
    // more than any qubit of these devices has connections, so SWAPs are needed.
    let mut secret = circuit(7);
    secret.add_classical_register("c", 6);
    secret.x(6);
    (0..7).for_each(|q| secret.h(q));
    [0, 1, 3, 4, 5].iter().for_each(|&q| secret.cx(q, 6));
    (0..6).for_each(|q| secret.h(q));
    (0..6).for_each(|q| secret.measure(q, q));
    vec![
        ("Bell", bell),
        ("GHZ of 5", ghz),
        ("Bernstein-Vazirani", secret),
    ]
}

fn plan(name: &str, qc: &QuantumCircuit, device: &Device) -> Result<(), Box<dyn Error>> {
    let routed = for_device(qc, device, None)?;
    let gates = routed.circuit.count_ops();
    let two: usize = ["cz", "cx"].iter().filter_map(|g| gates.get(*g)).sum();
    print!(
        "{name}: on qubits {:?}, {two} two-qubit gates",
        routed.initial_layout
    );
    match &device.errors {
        Some(errors) => {
            let success = 100.0 * errors.success(&routed.circuit);
            println!(", no errors expected in {success:.1}% of the shots");
        }
        None => println!(),
    }
    Ok(())
}

fn print_counts(counts: &std::collections::HashMap<String, usize>) {
    let mut counts: Vec<_> = counts.iter().collect();
    counts.sort_by_key(|(bits, n)| (std::cmp::Reverse(**n), *bits));
    for (bits, n) in counts.iter().take(8) {
        println!("  {bits}: {n}");
    }
    if counts.len() > 8 {
        println!("  and {} more", counts.len() - 8);
    }
}
