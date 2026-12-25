//! Text diagrams of circuits, the same as Stim's `timeline-text`.
//!
//! ```
//! use rusq_stab::{Circuit, diagram::timeline_text};
//!
//! let c = Circuit::from_stim_str("H 0\nCX 0 1\nM 0 1").unwrap();
//! let expected = "\
//! q0: -H-@-M:rec[0]-
//!        |
//! q1: ---X-M:rec[1]-";
//! assert_eq!(timeline_text(&c).unwrap(), expected);
//! ```

use crate::circuit::{Circuit, Instruction, Item, Target};
use crate::gates::{Gate, PRODUCES_RESULTS, TARGETS_COMBINERS, TARGETS_PAIRS};
use crate::limits::check_memory;
use crate::text::format_number;
use std::collections::BTreeMap;
use std::fmt::Write;

/// A circuit as text: a line per qubit, time from left to right. `TICK`s and `REPEAT`
/// blocks are drawn as brackets; inside a block, the numbers of measurements and
/// detectors depend on the iteration, `rec[3+iter*2]`.
pub fn timeline_text(circuit: &Circuit) -> Result<String, String> {
    draw(circuit)?.text()
}

/// The same diagram as an SVG image.
pub fn timeline_svg(circuit: &Circuit) -> Result<String, String> {
    draw(circuit)?.svg()
}

fn draw(circuit: &Circuit) -> Result<Canvas, String> {
    if let Some(issue) = circuit.check().into_iter().next() {
        return Err(format!("line {}: {}", issue.line, issue.message));
    }
    let stats = circuit.stats();
    let num_qubits = (stats.num_qubits as usize).max(pad_rows(circuit));
    let mut d = Drawer {
        num_qubits,
        has_ticks: stats.num_ticks > 0,
        used: vec![false; num_qubits],
        coords: vec![Vec::new(); num_qubits],
        ..Drawer::default()
    };
    check_memory(num_qubits as u128 * 1000, "the diagram")?;
    d.block(circuit)?;
    if d.moment_used {
        d.tick();
    }
    let end = d.x();
    for q in 0..num_qubits {
        d.canvas.lines.push((
            Pos::new(0, row(q), 1.0, 0.5),
            Pos::new(end, row(q), 0.0, 0.5),
        ));
        d.canvas.write(0, row(q), 1.0, format!("q{q}: "));
    }
    // The lines of the qubits go behind everything else.
    d.canvas.lines.rotate_right(num_qubits);
    Ok(d.canvas)
}

/// The bits of `MPAD` are drawn on qubits 0 and 1, like in Stim.
fn pad_rows(circuit: &Circuit) -> usize {
    let rows = circuit.items().map(|item| match item {
        Item::Repeat { body, .. } => pad_rows(body),
        Item::Instruction(i) if i.gate == Gate::Mpad => {
            let bits = i.targets.iter().map(|t| t.value() as usize + 1);
            bits.max().unwrap_or(0)
        }
        _ => 0,
    });
    rows.max().unwrap_or(0)
}

/// The line of a qubit. The lines between are for connections.
fn row(q: usize) -> usize {
    q * 2 + 1
}

/// What one iteration of a `REPEAT` block adds.
struct Loop {
    count: u64,
    measurements: u64,
    detectors: u64,
    shift: Vec<f64>,
}

/// The measurements of one drawn target: number `first`, and in further iterations
/// `first + i * stride` for each loop around it.
struct Measured {
    first: u64,
    /// (stride, iterations), the outermost loop first.
    loops: Vec<(u64, u64)>,
    qubit: usize,
}

#[derive(Default)]
struct Drawer {
    canvas: Canvas,
    num_qubits: usize,
    has_ticks: bool,
    /// The current column, whether anything is in it, and which qubits it has room for.
    moment: usize,
    moment_used: bool,
    used: Vec<bool>,
    tick_start: usize,

    measurements: u64,
    detectors: u64,
    shift: Vec<f64>,
    loops: Vec<Loop>,
    measured: Vec<Measured>,
    /// Coordinates of each qubit.
    coords: Vec<Vec<f64>>,
}

fn add_shift(shift: &mut Vec<f64>, by: &[f64], times: u64) {
    shift.resize(shift.len().max(by.len()), 0.0);
    let pairs = shift.iter_mut().zip(by);
    pairs.for_each(|(s, b)| *s += b * times as f64);
}

/// How far one run of a circuit moves the coordinates.
fn total_shift(circuit: &Circuit) -> Vec<f64> {
    let mut shift = Vec::new();
    for item in circuit.items() {
        match item {
            Item::Repeat { count, body, .. } => add_shift(&mut shift, &total_shift(body), count),
            Item::Instruction(i) if i.gate == Gate::ShiftCoords => {
                add_shift(&mut shift, i.args, 1);
            }
            _ => {}
        }
    }
    shift
}

fn numbers(args: &[f64]) -> String {
    let args: Vec<String> = args.iter().map(|&a| format_number(a)).collect();
    format!("({})", args.join(","))
}

impl Drawer {
    fn x(&self) -> usize {
        self.moment * 2 + 2
    }

    fn bottom(&self) -> usize {
        self.num_qubits * 2
    }

    fn write(&mut self, qubit: usize, label: String) {
        self.canvas.write(self.x(), row(qubit), 0.0, label);
    }

    fn block(&mut self, circuit: &Circuit) -> Result<(), String> {
        for item in circuit.items() {
            match item {
                Item::Instruction(inst) => self.instruction(&inst),
                Item::Repeat { count, body, .. } => {
                    let stats = body.stats();
                    let l = Loop {
                        count,
                        measurements: stats.num_measurements,
                        detectors: stats.num_detectors,
                        shift: total_shift(body),
                    };
                    self.bracket_repeat(Some(count));
                    self.loops.push(l);
                    self.block(body)?;
                    self.bracket_repeat(None);
                    let l = self.loops.pop().expect("pushed above");
                    self.measurements += l.measurements * (count - 1);
                    self.detectors += l.detectors * (count - 1);
                    add_shift(&mut self.shift, &l.shift, count - 1);
                }
            }
            let labels = self.canvas.labels.len() + self.canvas.lines.len();
            check_memory(labels as u128 * 200, "the diagram")?;
        }
        Ok(())
    }

    fn next_moment(&mut self) {
        self.moment += 1;
        self.moment_used = false;
        self.used.fill(false);
    }

    /// Closes the bracket around the moments since the last tick.
    fn tick(&mut self) {
        if self.has_ticks && self.moment > self.tick_start {
            let (x1, x2, bottom) = (self.tick_start * 2 + 2, self.x(), self.bottom());
            let c = &mut self.canvas;
            c.write(x1, 0, 0.0, "/".into());
            c.write(x2, 0, 1.0, "\\".into());
            c.write(x1, bottom, 0.0, "\\".into());
            c.write(x2, bottom, 1.0, "/".into());
            for y in [0, bottom] {
                let line = (Pos::new(x1, y, 0.0, 0.0), Pos::new(x2, y, 1.0, 0.0));
                c.lines.push(line);
            }
        }
        self.next_moment();
        self.tick_start = self.moment;
    }

    /// The start (with the count) or the end of a `REPEAT` block.
    fn bracket_repeat(&mut self, start: Option<u64>) {
        if self.moment_used {
            self.tick();
        }
        let (x, bottom) = (self.x(), self.bottom());
        let (align, above, below) = match start {
            Some(count) => (0.0, format!("/REP {count}"), "\\"),
            None => (0.5, "\\".to_string(), "/"),
        };
        let (top, end) = (Pos::new(x, 0, align, 0.0), Pos::new(x, bottom, align, 1.0));
        self.canvas.lines.push((top, end));
        self.canvas.write(x, 0, align, above);
        self.canvas.write(x, bottom, align, below.into());
        self.next_moment();
        self.tick_start = self.moment;
    }

    /// Makes room for something on these qubits and what lies between them: in this
    /// moment if it is free, else in the next one.
    fn reserve(&mut self, targets: &[Target]) {
        let qubits = targets.iter().filter(|t| t.has_qubit());
        let qubits = qubits.map(|t| t.value() as usize);
        let Some((low, high)) = qubits.fold(None, |r: Option<(usize, usize)>, q| {
            Some(r.map_or((q, q), |(a, b)| (a.min(q), b.max(q))))
        }) else {
            return;
        };
        if self.used[low..=high].contains(&true) {
            self.next_moment();
        }
        self.used[low..=high].fill(true);
        self.moment_used = true;
        if low < high {
            let at = |q| Pos::new(self.x(), row(q), 0.0, 0.5);
            let line = (at(low), at(high));
            self.canvas.lines.push(line);
        }
    }

    fn instruction(&mut self, inst: &Instruction<'_>) {
        let (gate, targets) = (inst.gate, inst.targets);
        match gate {
            Gate::Tick => self.tick(),
            Gate::ShiftCoords => add_shift(&mut self.shift, inst.args, 1),
            Gate::Detector => {
                let at = self.anchor(inst);
                self.reserve(&[&[at], targets].concat());
                let coords = match inst.args {
                    [] => String::new(),
                    args => self.coordinates(args),
                };
                let label = format!("DETECTOR{coords}:{}=", self.detector_name());
                let label = label + &self.product_of_records(targets);
                self.write(at.value() as usize, label);
                self.detectors += 1;
            }
            Gate::ObservableInclude => self.observable(inst),
            Gate::QubitCoords => {
                for t in targets {
                    let q = t.value() as usize;
                    self.reserve(&[*t]);
                    self.coords[q] = self.shifted(inst.args);
                    let label = format!("QUBIT_COORDS{}", self.coordinates(inst.args));
                    self.write(q, label);
                }
            }
            Gate::CorrelatedError | Gate::ElseCorrelatedError => {
                if self.moment_used {
                    self.next_moment();
                }
                self.product(inst, targets);
            }
            g if g.has(TARGETS_COMBINERS) => {
                let mut start = 0;
                while start < targets.len() {
                    let mut end = start + 1;
                    while end < targets.len() && targets[end].is_combiner() {
                        end += 2;
                    }
                    self.record(gate, targets[start]);
                    self.product(inst, &targets[start..end]);
                    start = end;
                }
            }
            g if g.has(TARGETS_PAIRS) => {
                for pair in targets.chunks(2) {
                    self.record(gate, pair[0]);
                    self.pair(inst, pair);
                }
            }
            _ => {
                for t in targets {
                    self.record(gate, *t);
                    self.reserve(&[*t]);
                    let args = match inst.args {
                        [] => String::new(),
                        args => numbers(args),
                    };
                    let label = format!("{}{args}{}", gate.name(), self.result(gate));
                    self.write(t.value() as usize, label);
                }
            }
        }
    }

    /// The factors of a Pauli product, on one connection.
    fn product(&mut self, inst: &Instruction<'_>, targets: &[Target]) {
        self.reserve(targets);
        let args = match inst.args {
            [] => String::new(),
            args => numbers(args),
        };
        for t in targets.iter().filter(|t| !t.is_combiner()) {
            let pauli = pauli_name(*t);
            let name = inst.gate.name();
            let label = format!("{name}[{pauli}]{args}{}", self.result(inst.gate));
            self.write(t.value() as usize, label);
        }
    }

    fn pair(&mut self, inst: &Instruction<'_>, pair: &[Target]) {
        self.reserve(pair);
        let names = pair_names(inst.gate);
        for (k, other) in [(0, 1), (1, 0)] {
            if pair[k].is_bit() {
                let bit = pair[k].value();
                let bit = if pair[k].is_sweep() {
                    format!("sweep[{bit}]")
                } else {
                    format!("rec[{}]", self.measurements - bit as u64)
                };
                let label = format!("{}^{bit}", names[other]);
                return self.write(pair[other].value() as usize, label);
            }
        }
        for (k, t) in pair.iter().enumerate() {
            let mut label = match names[k] {
                "Z" => "@".to_string(),
                name => name.to_string(),
            };
            if inst.gate == Gate::PauliChannel2 {
                label += ["[0]", "[1]"][k];
            }
            if !inst.args.is_empty() {
                label += &numbers(inst.args);
            }
            if k == 0 {
                label += &self.result(inst.gate);
            }
            self.write(t.value() as usize, label);
        }
    }

    fn observable(&mut self, inst: &Instruction<'_>) {
        let at = self.anchor(inst);
        self.reserve(&[&[at], inst.targets].concat());
        let k = inst.args.first().copied().unwrap_or(0.0);
        let paulis: Vec<Target> = inst
            .targets
            .iter()
            .filter(|t| t.is_pauli())
            .copied()
            .collect();
        for t in &paulis {
            let label = format!("L{}*={}", format_number(k), pauli_name(*t));
            self.write(t.value() as usize, label);
        }
        let records: Vec<Target> = inst
            .targets
            .iter()
            .filter(|t| t.is_record())
            .copied()
            .collect();
        if !records.is_empty() || paulis.is_empty() {
            let records = self.product_of_records(&records);
            let label = format!("OBSERVABLE_INCLUDE:L{}*={records}", format_number(k));
            self.write(at.value() as usize, label);
        }
    }

    // ---------------------------------------------------- numbers of results

    /// Counts a result of `gate`, measured at `target`.
    fn record(&mut self, gate: Gate, target: Target) {
        if gate.has(PRODUCES_RESULTS) {
            let loops = self.loops.iter().map(|l| (l.measurements, l.count));
            self.measured.push(Measured {
                first: self.measurements,
                loops: loops.collect(),
                qubit: target.value() as usize,
            });
            self.measurements += 1;
        }
    }

    /// `:rec[5]` for the result just counted, if the gate has one.
    fn result(&self, gate: Gate) -> String {
        match gate.has(PRODUCES_RESULTS) {
            true => format!(":{}", self.record_name(1)),
            false => String::new(),
        }
    }

    /// `rec[5+iter*2]`
    fn record_name(&self, lookback: u32) -> String {
        let mut out = format!("rec[{}", self.measurements - lookback as u64);
        for (k, l) in self
            .loops
            .iter()
            .enumerate()
            .filter(|(_, l)| l.measurements != 0)
        {
            out += &per_iteration(k, &l.measurements.to_string());
        }
        out + "]"
    }

    fn product_of_records(&self, records: &[Target]) -> String {
        if records.is_empty() {
            return "1".into();
        }
        let names: Vec<String> = records
            .iter()
            .map(|t| self.record_name(t.value()))
            .collect();
        names.join("*")
    }

    fn detector_name(&self) -> String {
        let mut out = self.detectors.to_string();
        for (k, l) in self.loops.iter().enumerate() {
            out += &per_iteration(k, &l.detectors.to_string());
        }
        match self.loops.is_empty() {
            true => format!("D{out}"),
            false => format!("D[{out}]"),
        }
    }

    // ---------------------------------------------------- coordinates

    fn shifted(&self, args: &[f64]) -> Vec<f64> {
        let shift = |k: usize| self.shift.get(k).unwrap_or(&0.0);
        args.iter().enumerate().map(|(k, a)| a + shift(k)).collect()
    }

    /// `(1,2+iter)`
    fn coordinates(&self, args: &[f64]) -> String {
        let one = |(k, x): (usize, f64)| {
            let mut out = format_number(x);
            for (depth, l) in self.loops.iter().enumerate() {
                if let Some(&s) = l.shift.get(k).filter(|s| **s != 0.0) {
                    out += &per_iteration(depth, &format_number(s));
                }
            }
            out
        };
        let all: Vec<String> = self
            .shifted(args)
            .into_iter()
            .enumerate()
            .map(one)
            .collect();
        format!("({})", all.join(","))
    }

    /// The qubit to write a detector or observable at: the first it names, else the
    /// first with matching coordinates, else the lowest that was measured for it.
    fn anchor(&self, inst: &Instruction<'_>) -> Target {
        if let Some(t) = inst.targets.iter().find(|t| t.has_qubit()) {
            return *t;
        }
        if !inst.args.is_empty() {
            let at = self.shifted(inst.args);
            let here = |c: &Vec<f64>| !c.is_empty() && at.starts_with(c);
            if let Some(q) = self.coords.iter().position(here) {
                return Target::qubit(q as u32);
            }
        }
        let records = inst.targets.iter().filter(|t| t.is_record());
        let qubits = records.map(|t| self.measured_qubit(self.measurements - t.value() as u64));
        Target::qubit(qubits.min().unwrap_or(0) as u32)
    }

    fn measured_qubit(&self, index: u64) -> usize {
        let is_it = |m: &&Measured| {
            let Some(mut left) = index.checked_sub(m.first) else {
                return false;
            };
            for &(stride, count) in m.loops.iter().filter(|l| l.0 > 0) {
                left -= (left / stride).min(count - 1) * stride;
            }
            left == 0
        };
        self.measured
            .iter()
            .rev()
            .find(is_it)
            .map_or(0, |m| m.qubit)
    }
}

/// `+iter`, `+iter*3`, `+iter2*3`: a number that grows by `step` in each iteration.
fn per_iteration(depth: usize, step: &str) -> String {
    let name = match depth {
        0 => "+iter".to_string(),
        k => format!("+iter{}", k + 1),
    };
    match step {
        "1" => name,
        _ => format!("{name}*{step}"),
    }
}

fn pauli_name(t: Target) -> char {
    let text = t.to_string();
    text.trim_start_matches('!').chars().next().unwrap_or('?')
}

/// What to write at the two qubits of a pair.
fn pair_names(gate: Gate) -> [&'static str; 2] {
    use Gate::*;
    match gate {
        Cx => ["Z", "X"],
        Cy => ["Z", "Y"],
        Cz => ["Z", "Z"],
        Xcx => ["X", "X"],
        Xcy => ["X", "Y"],
        Xcz => ["X", "Z"],
        Ycx => ["Y", "X"],
        Ycy => ["Y", "Y"],
        Ycz => ["Y", "Z"],
        Cxswap => ["ZSWAP", "XSWAP"],
        Swapcx => ["XSWAP", "ZSWAP"],
        Czswap => ["ZSWAP", "ZSWAP"],
        g => [g.name(), g.name()],
    }
}

// ------------------------------------------------------------------ canvas

/// A place in the grid. The columns are as wide as their widest label; `align_x` and
/// `align_y` say where in its cell, from 0 (left, top) to 1.
#[derive(Clone, Copy)]
struct Pos {
    x: usize,
    y: usize,
    align_x: f64,
    align_y: f64,
}

impl Pos {
    fn new(x: usize, y: usize, align_x: f64, align_y: f64) -> Pos {
        Pos {
            x,
            y,
            align_x,
            align_y,
        }
    }
}

/// Labels in a grid, and lines behind them.
#[derive(Default)]
struct Canvas {
    /// (x, y) -> (alignment, text). The first label written to a cell stays.
    labels: BTreeMap<(usize, usize), (f64, String)>,
    lines: Vec<(Pos, Pos)>,
}

impl Canvas {
    fn write(&mut self, x: usize, y: usize, align_x: f64, label: String) {
        self.labels.entry((x, y)).or_insert((align_x, label));
    }

    /// The width of each column in characters, and the number of rows.
    fn size(&self) -> (Vec<usize>, usize) {
        let ends = self
            .lines
            .iter()
            .flat_map(|(a, b)| [(a.x, a.y), (b.x, b.y)]);
        let cells = self.labels.keys().copied().chain(ends);
        let (width, height) = cells.fold((0, 0), |(w, h), (x, y)| (w.max(x + 1), h.max(y + 1)));
        let mut spans = vec![1; width];
        for ((x, _), (_, label)) in &self.labels {
            spans[*x] = label.len().max(spans[*x]);
        }
        (spans, height)
    }

    fn text(&self) -> Result<String, String> {
        let (spans, height) = self.size();
        let mut offsets = vec![0];
        for s in &spans {
            offsets.push(offsets[offsets.len() - 1] + s);
        }
        let total = offsets[spans.len()];
        check_memory(total as u128 * height as u128, "the diagram")?;
        let mut grid = vec![vec![b' '; total + 1]; height + 1];

        // At 0.5 the middle character, at 1 one past the last.
        let place = |start: usize, span: usize, align: f64| {
            let span = span - (align == 0.5) as usize;
            start + (align * span as f64) as usize
        };
        for (a, b) in &self.lines {
            let x = |p: &Pos| place(offsets[p.x], spans[p.x], p.align_x);
            let y = |p: &Pos| place(p.y, 1, p.align_y);
            let (x1, x2) = (x(a).min(x(b)), x(a).max(x(b)));
            let (y1, y2) = (y(a).min(y(b)), y(a).max(y(b)));
            grid[y1][x1..x2].fill(b'-');
            for line in &mut grid[y1..y2] {
                line[x2] = b'|';
            }
        }
        for ((x, y), (align, label)) in &self.labels {
            let start = offsets[*x] + (align * (spans[*x] - label.len()) as f64) as usize;
            grid[*y][start..start + label.len()].copy_from_slice(label.as_bytes());
        }

        let lines = grid
            .iter()
            .map(|l| String::from_utf8_lossy(l).trim_end().to_string());
        let mut lines: Vec<String> = lines.collect();
        while lines.last().is_some_and(String::is_empty) {
            lines.pop();
        }
        let empty = lines.iter().take_while(|l| l.is_empty()).count();
        lines.drain(..empty);
        let indent = |l: &String| l.len() - l.trim_start().len();
        let indent = lines.iter().map(indent).min().unwrap_or(0);
        let lines: Vec<&str> = lines.iter().map(|l| &l[indent..]).collect();
        Ok(lines.join("\n"))
    }

    fn svg(&self) -> Result<String, String> {
        const ROW: f64 = 18.0;
        const CHAR: f64 = 7.25;
        let (spans, height) = self.size();
        let mut left = vec![0.0];
        for s in &spans {
            left.push(left[left.len() - 1] + *s as f64 * CHAR + 8.0);
        }
        let (width, bottom) = (left[spans.len()], height as f64 * ROW);
        let mut out = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {width} {bottom}\" \
             width=\"{width}\" height=\"{bottom}\" font-family=\"monospace\" font-size=\"12\">\n\
             <rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
        );
        let middle = |y: usize| (y as f64 + 0.5) * ROW;
        for (a, b) in &self.lines {
            // Connections go through the middle of the column.
            let x = |p: &Pos| {
                let align = if a.y != b.y { 0.5 } else { p.align_x };
                left[p.x] + align * (left[p.x + 1] - left[p.x])
            };
            let (x1, y1, x2, y2) = (x(a), middle(a.y), x(b), middle(b.y));
            writeln!(
                out,
                "<path d=\"M{x1:.1} {y1:.1}L{x2:.1} {y2:.1}\" stroke=\"black\"/>"
            )
            .unwrap();
        }
        for ((x, y), (_, label)) in &self.labels {
            let (cx, cy) = ((left[*x] + left[x + 1]) / 2.0, middle(*y));
            let on_qubit = y % 2 == 1 && *x > 0;
            if matches!(label.as_str(), "/" | "\\") {
                continue; // corners of brackets: the lines are enough
            }
            if label == "@" {
                writeln!(out, "<circle cx=\"{cx:.1}\" cy=\"{cy:.1}\" r=\"4\"/>").unwrap();
                continue;
            }
            let label = label.trim_start_matches('/');
            let w = label.len() as f64 * CHAR + 6.0;
            let (x0, y0, h) = (cx - w / 2.0, cy - ROW / 2.0 + 1.0, ROW - 2.0);
            let stroke = if on_qubit { "black" } else { "none" };
            writeln!(
                out,
                "<rect x=\"{x0:.1}\" y=\"{y0:.1}\" width=\"{w:.1}\" height=\"{h:.1}\" \
                 fill=\"white\" stroke=\"{stroke}\"/>\n\
                 <text x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{label}</text>",
                cy + 4.0
            )
            .unwrap();
        }
        Ok(out + "</svg>\n")
    }
}
