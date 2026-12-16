//! Prints a generated circuit.
//!
//! ```text
//! gen_circuit TASK DISTANCE ROUNDS [P1 P2 P3 P4]   # stim.Circuit.generated tasks
//! gen_circuit css:bb72|css:gross BASIS ROUNDS P   # BB code memory, uniform noise P
//! ```
use rusq_stab::{CssCode, Noise};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let p = |i: usize| a.get(i).map_or(0.0, |s| s.parse().unwrap());
    let circuit = if let Some(code) = a[1].strip_prefix("css:") {
        let code = match code {
            "gross" => CssCode::gross(),
            "bb72" => CssCode::bivariate_bicycle(
                6,
                6,
                [('x', 3), ('y', 1), ('y', 2)],
                [('y', 3), ('x', 1), ('x', 2)],
            )
            .unwrap(),
            other => panic!("unknown code {other}"),
        };
        let basis = a[2].chars().next().unwrap();
        code.memory_circuit(basis, a[3].parse().unwrap(), Noise::uniform(p(4)))
    } else {
        let noise = Noise {
            after_clifford_depolarization: p(4),
            before_round_data_depolarization: p(5),
            before_measure_flip_probability: p(6),
            after_reset_flip_probability: p(7),
        };
        rusq_stab::generate(&a[1], a[2].parse().unwrap(), a[3].parse().unwrap(), noise)
    };
    match circuit {
        Ok(c) => println!("{c}"),
        Err(e) => println!("error: {e}"),
    }
}
