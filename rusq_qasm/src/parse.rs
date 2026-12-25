//! Reads OpenQASM 2 and 3 into a [`QuantumCircuit`].
//!
//! Supported: registers, measurements, resets, barriers, `gate` definitions (they are
//! expanded), the gates of `qelib1.inc` and `stdgates.inc`, the modifiers `ctrl`,
//! `negctrl`, `inv` and `pow` with whole numbers, `gphase`, `input` angles, and `if` /
//! `else` that compares bits or registers with constants. Everything else (loops,
//! subroutines, classical arithmetic, timing) is refused with an error that names the line.
//! Files are never read: only the two standard includes are known.

use rusq_core::{Gate, IntoParamExpr, Parameter, ParameterExpr, QuantumCircuit, RusqError};
use rusq_core::{VirtualBit, VirtualQubit};
use std::collections::{HashMap, HashSet};
use std::ops::Range;
use std::rc::Rc;

/// Limits for programs that would expand to something huge.
const MAX_GATES: usize = 10_000_000;
const MAX_ANGLE_STEPS: usize = 100_000_000;
const MAX_WIRES: usize = 1 << 24;
const MAX_NESTING: usize = 100;

/// Reads an OpenQASM 2 or 3 program. Errors name the line.
///
/// ```
/// let bell = "OPENQASM 2.0;
///     include \"qelib1.inc\";
///     qreg q[2];
///     creg c[2];
///     h q[0];
///     cx q[0], q[1];
///     measure q -> c;";
/// let circuit = rusq_qasm::parse(bell).unwrap();
/// assert_eq!(circuit.count_ops()["measure"], 2);
/// ```
pub fn parse(program: &str) -> Result<QuantumCircuit, RusqError> {
    let circuit = read_program(program).map_err(RusqError::OpenQasm)?;
    circuit.validate()?;
    Ok(circuit)
}

fn read_program(program: &str) -> Result<QuantumCircuit, String> {
    let mut parser = Parser {
        tokens: tokenize(program)?,
        next: 0,
        version_2: false,
        qelib1: false,
        stdgates: false,
        circuit: QuantumCircuit::new(),
        num_gates: 0,
        angle_steps: 0,
        qubits: HashMap::new(),
        bits: HashMap::new(),
        inputs: HashMap::new(),
        gates: HashMap::new(),
    };
    let result = parser.program();
    let line = parser.line();
    result.map_err(|e| format!("line {line}: {e}"))?;
    Ok(parser.circuit)
}

// ------------------------------------------------------------------ tokens

#[derive(Clone, Debug, PartialEq)]
enum Token {
    Name(String),
    Int(u64),
    Float(f64),
    Text(String),
    Symbol(&'static str),
    End,
}

const SYMBOLS: [&str; 23] = [
    "->", "==", "!=", "&&", "||", "**", "(", ")", "[", "]", "{", "}", ",", ";", ":", "=", "+", "-",
    "*", "/", "^", "@", "!",
];

fn tokenize(program: &str) -> Result<Vec<(Token, usize)>, String> {
    let mut out = Vec::new();
    let (mut rest, mut line) = (program, 1);
    loop {
        let trimmed = rest.trim_start();
        line += rest[..rest.len() - trimmed.len()].matches('\n').count();
        rest = trimmed;
        let Some(first) = rest.chars().next() else {
            out.push((Token::End, line));
            return Ok(out);
        };
        let (token, length) = if rest.starts_with("//") {
            rest = &rest[rest.find('\n').unwrap_or(rest.len())..];
            continue;
        } else if rest.starts_with("/*") {
            let end = rest
                .find("*/")
                .ok_or(format!("line {line}: open comment"))?
                + 2;
            line += rest[..end].matches('\n').count();
            rest = &rest[end..];
            continue;
        } else if first.is_alphabetic() || first == '_' || first == '$' {
            let n = first.len_utf8()
                + rest[first.len_utf8()..]
                    .find(|c: char| !c.is_alphanumeric() && c != '_')
                    .unwrap_or(rest.len() - first.len_utf8());
            (Token::Name(rest[..n].to_string()), n)
        } else if first.is_ascii_digit()
            || first == '.' && rest[1..].starts_with(|c: char| c.is_ascii_digit())
        {
            let end = rest.find(|c: char| !c.is_alphanumeric() && c != '.' && c != '_');
            let text = &rest[..end.unwrap_or(rest.len())];
            if text.len() > 19 && text.bytes().all(|c| c.is_ascii_digit()) {
                return Err(format!("line {line}: the number '{text}' is too large"));
            }
            number(rest).ok_or(format!("line {line}: '{text}' is not a number"))?
        } else if first == '"' || first == '\'' {
            let end = rest[1..].find(first);
            let end = end.ok_or(format!("line {line}: open string"))?;
            (Token::Text(rest[1..end + 1].to_string()), end + 2)
        } else {
            let symbol = SYMBOLS.iter().find(|s| rest.starts_with(**s));
            let symbol = symbol.ok_or(format!("line {line}: unexpected '{first}'"))?;
            (Token::Symbol(symbol), symbol.len())
        };
        out.push((token, line));
        rest = &rest[length..];
    }
}

/// A number at the start of the text, and its length.
fn number(text: &str) -> Option<(Token, usize)> {
    let digits = |from: usize| {
        let n = text[from..].find(|c: char| !c.is_ascii_digit() && c != '_');
        n.map_or(text.len(), |n| from + n)
    };
    let mut end = digits(0);
    let mut is_int = true;
    if text[end..].starts_with('.') {
        end = digits(end + 1);
        is_int = false;
    }
    if text[end..].starts_with(['e', 'E']) {
        let sign = text[end + 1..].starts_with(['+', '-']) as usize;
        let exponent = digits(end + 1 + sign);
        if exponent == end + 1 + sign {
            return None;
        }
        end = exponent;
        is_int = false;
    }
    if text[end..].starts_with(|c: char| c.is_alphanumeric()) {
        return None; // units, hexadecimal numbers
    }
    let digits = text[..end].replace('_', "");
    let token = match is_int {
        true => Token::Int(digits.parse().ok()?),
        false => Token::Float(digits.parse().ok()?),
    };
    Some((token, end))
}

// ------------------------------------------------------------------ expressions

/// An expression in postfix order: no recursion to evaluate it, however long it is.
type Expression = Vec<Step>;

#[derive(Clone, Debug)]
enum Step {
    Number(f64),
    Name(String),
    Negate,
    Binary(&'static str),
    Call(&'static str, Function),
}

type Function = fn(f64) -> f64;

const FUNCTIONS: [(&str, Function); 10] = [
    ("sin", f64::sin),
    ("cos", f64::cos),
    ("tan", f64::tan),
    ("exp", f64::exp),
    ("ln", f64::ln),
    ("log", f64::ln),
    ("sqrt", f64::sqrt),
    ("arcsin", f64::asin),
    ("arccos", f64::acos),
    ("arctan", f64::atan),
];

type Values = HashMap<String, ParameterExpr>;

fn constant(name: &str) -> Option<f64> {
    use std::f64::consts::{E, PI, TAU};
    match name {
        "pi" | "π" => Some(PI),
        "tau" | "τ" => Some(TAU),
        "euler" | "ℇ" => Some(E),
        _ => None,
    }
}

/// `work` counts the steps, and stops at `MAX_ANGLE_STEPS`.
fn evaluate(
    expression: &Expression,
    values: &Values,
    work: &mut usize,
) -> Result<ParameterExpr, String> {
    let mut stack: Vec<ParameterExpr> = Vec::new();
    let number = |e: &ParameterExpr, what: &str| match e {
        ParameterExpr::Literal(v) => Ok(*v),
        other => Err(format!(
            "{what} '{other}': only sums and multiples of inputs are supported"
        )),
    };
    for step in expression {
        let result = match step {
            Step::Number(v) => ParameterExpr::Literal(*v),
            Step::Name(name) => match (values.get(name), constant(name)) {
                (Some(value), _) => value.clone(),
                (None, Some(value)) => ParameterExpr::Literal(value),
                (None, None) => return Err(format!("'{name}' has no value here")),
            },
            Step::Negate => -stack.pop().expect("an operand"),
            Step::Call(name, f) => {
                let x = stack.pop().expect("an operand");
                ParameterExpr::Literal(f(number(&x, &format!("{name} of"))?))
            }
            Step::Binary(op) => {
                let b = stack.pop().expect("two operands");
                let a = stack.pop().expect("two operands");
                *work += a.parameters().len() * b.parameters().len();
                match *op {
                    "+" => a + b,
                    "-" => a - b,
                    "*" => match (&a, &b) {
                        (ParameterExpr::Literal(a), _) => b * *a,
                        _ => a * number(&b, "a product with")?,
                    },
                    "/" => a / number(&b, "a division by")?,
                    _ => {
                        let power = number(&a, "a power of")?.powf(number(&b, "a power with")?);
                        ParameterExpr::Literal(power)
                    }
                }
            }
        };
        *work += 1 + result.parameters().len();
        if *work > MAX_ANGLE_STEPS {
            return Err("the angles of the program take too long to work out".into());
        }
        stack.push(result);
    }
    Ok(stack.pop().expect("one value is left"))
}

// ------------------------------------------------------------------ gates

/// A gate call: modifiers, name, angles, and which qubits (by number).
#[derive(Clone, Debug)]
struct Call {
    modifiers: Vec<Modifier>,
    name: String,
    angles: Vec<Expression>,
    /// What the name stands for here: a gate of the program, or one of the table.
    definition: Option<Rc<Definition>>,
}

#[derive(Clone, Debug)]
enum Modifier {
    Inverse,
    Power(Expression),
    Control(Expression, bool),
}

#[derive(Debug)]
struct Definition {
    angles: Vec<String>,
    num_qubits: usize,
    body: Vec<(Call, Vec<usize>)>,
    /// How deep definitions are nested in it.
    depth: usize,
}

/// What a call does: gates, and a global phase, which matters when it is controlled.
#[derive(Clone)]
struct Action {
    gates: Vec<Gate>,
    phase: ParameterExpr,
}

impl Action {
    fn inverse(self) -> Action {
        let gates = self.gates.iter().rev();
        Action {
            gates: gates.map(|g| g.inverse().expect("unitary")).collect(),
            phase: -self.phase,
        }
    }

    fn controlled(self, controls: &[VirtualQubit]) -> Action {
        let gates = self.gates.into_iter();
        let mut gates: Vec<Gate> = gates
            .map(|g| Gate::controlled(controls.to_vec(), g))
            .collect();
        if self.phase != ParameterExpr::Literal(0.0) {
            let (last, others) = controls.split_last().expect("at least one control");
            gates.push(Gate::controlled(
                others.to_vec(),
                Gate::P(*last, self.phase),
            ));
        }
        Action {
            gates,
            phase: ParameterExpr::Literal(0.0),
        }
    }
}

/// Where a gate comes from.
#[derive(Clone, Copy, PartialEq)]
enum Source {
    /// Always there; only in version 2; only in version 3.
    Language,
    Language2,
    Language3,
    /// In both includes, or in one.
    Includes,
    Qelib1,
    Stdgates,
    /// Only where the program has our own definition of it.
    Rusq,
}

/// The gates that need no definition: name, number of angles and of qubits.
const GATES: &[(&str, usize, usize, Source)] = {
    use Source::*;
    &[
        ("U", 3, 1, Language),
        ("CX", 0, 2, Language2),
        ("CX", 0, 2, Stdgates),
        ("gphase", 1, 0, Language3),
        ("id", 0, 1, Includes),
        ("x", 0, 1, Includes),
        ("y", 0, 1, Includes),
        ("z", 0, 1, Includes),
        ("h", 0, 1, Includes),
        ("s", 0, 1, Includes),
        ("sdg", 0, 1, Includes),
        ("t", 0, 1, Includes),
        ("tdg", 0, 1, Includes),
        ("sx", 0, 1, Includes),
        ("p", 1, 1, Includes),
        ("rx", 1, 1, Includes),
        ("ry", 1, 1, Includes),
        ("rz", 1, 1, Includes),
        ("u1", 1, 1, Includes),
        ("u2", 2, 1, Includes),
        ("u3", 3, 1, Includes),
        ("cx", 0, 2, Includes),
        ("cy", 0, 2, Includes),
        ("cz", 0, 2, Includes),
        ("ch", 0, 2, Includes),
        ("swap", 0, 2, Includes),
        ("cp", 1, 2, Includes),
        ("crx", 1, 2, Includes),
        ("cry", 1, 2, Includes),
        ("crz", 1, 2, Includes),
        ("cu", 4, 2, Includes),
        ("ccx", 0, 3, Includes),
        ("cswap", 0, 3, Includes),
        ("phase", 1, 1, Stdgates),
        ("cphase", 1, 2, Stdgates),
        ("u", 3, 1, Qelib1),
        ("u0", 1, 1, Qelib1),
        ("sxdg", 0, 1, Qelib1),
        ("csx", 0, 2, Qelib1),
        ("cu1", 1, 2, Qelib1),
        ("cu3", 3, 2, Qelib1),
        ("rxx", 1, 2, Qelib1),
        ("rzz", 1, 2, Qelib1),
        ("c3x", 0, 4, Qelib1),
        ("c4x", 0, 5, Qelib1),
        ("rusq rxx", 1, 2, Rusq),
        ("rusq ryy", 1, 2, Rusq),
        ("rusq rzz", 1, 2, Rusq),
        ("rusq ecr", 0, 2, Rusq),
    ]
};

fn wrong_arguments(
    name: &str,
    wanted: (usize, usize),
    angles: &[ParameterExpr],
    qubits: &[VirtualQubit],
) -> String {
    format!(
        "'{name}' takes {} angles and {} qubits, not {} and {}",
        wanted.0,
        wanted.1,
        angles.len(),
        qubits.len()
    )
}

/// What a gate of the table does.
fn standard_gate(
    name: &str,
    angles: &[ParameterExpr],
    qubits: &[VirtualQubit],
) -> Result<Action, String> {
    use Gate::*;
    const PI: f64 = std::f64::consts::PI;
    let gate = GATES.iter().find(|g| g.0 == name);
    let wanted = gate.map(|g| (g.1, g.2)).expect("checked when it was read");
    if (angles.len(), qubits.len()) != wanted {
        return Err(wrong_arguments(name, wanted, angles, qubits));
    }
    let zero = || ParameterExpr::Literal(0.0);
    let e = |k: usize| angles[k].clone();
    let q = |k: usize| qubits[k];
    let (controls, target) = qubits.split_at(qubits.len().saturating_sub(1));
    let controlled = |gate: Gate| Gate::controlled(controls.to_vec(), gate);
    let last = || target[0];
    let mut phase = zero();
    let mut gates = Vec::new();
    match name {
        "id" | "u0" => gates.push(I(q(0))),
        "x" | "cx" | "CX" | "ccx" | "c3x" | "c4x" => gates.push(controlled(X(last()))),
        "y" | "cy" => gates.push(controlled(Y(last()))),
        "z" | "cz" => gates.push(controlled(Z(last()))),
        "h" | "ch" => gates.push(controlled(H(last()))),
        "s" => gates.push(S(q(0))),
        "sdg" => gates.push(Sdg(q(0))),
        "t" => gates.push(T(q(0))),
        "tdg" => gates.push(Tdg(q(0))),
        "sx" | "csx" => gates.push(controlled(SX(last()))),
        "sxdg" => gates.push(SXdg(q(0))),
        "p" | "u1" | "phase" | "cp" | "cu1" | "cphase" => gates.push(controlled(P(last(), e(0)))),
        "rx" | "crx" => gates.push(controlled(RX(last(), e(0)))),
        "ry" | "cry" => gates.push(controlled(RY(last(), e(0)))),
        "rz" | "crz" => gates.push(controlled(RZ(last(), e(0)))),
        // The matrix of U in OpenQASM 3 is ours times e^{iθ/2}. (In OpenQASM 2 nothing can
        // be controlled, so phases do not matter.)
        "U" => {
            phase = e(0) / 2.0;
            gates.push(U(q(0), e(0), e(1), e(2)));
        }
        "u" => gates.push(U(q(0), e(0), e(1), e(2))),
        "u2" => {
            phase = (e(0) + e(1)) / -2.0;
            gates.push(U(q(0), (PI / 2.0).into_param_expr(), e(0), e(1)));
        }
        "u3" => {
            phase = (e(1) + e(2)) / -2.0;
            gates.push(U(q(0), e(0), e(1), e(2)));
        }
        "cu3" => gates.push(controlled(U(last(), e(0), e(1), e(2)))),
        "cu" => {
            if e(3) != zero() {
                gates.push(P(q(0), e(3)));
            }
            gates.push(controlled(U(last(), e(0), e(1), e(2))));
        }
        "swap" => gates.push(SWAP(q(0), q(1))),
        "cswap" => gates.push(Gate::controlled(vec![q(0)], SWAP(q(1), q(2)))),
        "rxx" | "rusq rxx" => gates.push(RXX(q(0), q(1), e(0))),
        "rusq ryy" => gates.push(RYY(q(0), q(1), e(0))),
        "rzz" | "rusq rzz" => gates.push(RZZ(q(0), q(1), e(0))),
        "rusq ecr" => gates.push(ECR(q(0), q(1))),
        "gphase" => phase = e(0),
        _ => unreachable!("every gate of the table is above"),
    }
    Ok(Action { gates, phase })
}

/// Gates of `qelib1.inc` that Rusq has no gate for, as there.
const QELIB1: &str = "
gate rccx a, b, c { u2(0,pi) c; u1(pi/4) c; cx b, c; u1(-pi/4) c; cx a, c; u1(pi/4) c; cx b, c;
  u1(-pi/4) c; u2(0,pi) c; }
gate rc3x a, b, c, d { u2(0,pi) d; u1(pi/4) d; cx c, d; u1(-pi/4) d; u2(0,pi) d; cx a, d;
  u1(pi/4) d; cx b, d; u1(-pi/4) d; cx a, d; u1(pi/4) d; cx b, d; u1(-pi/4) d; u2(0,pi) d;
  u1(pi/4) d; cx c, d; u1(-pi/4) d; u2(0,pi) d; }
gate c3sqrtx a, b, c, d { h d; cu1(pi/8) a, d; h d; cx a, b; h d; cu1(-pi/8) b, d; h d; cx a, b;
  h d; cu1(pi/8) b, d; h d; cx b, c; h d; cu1(-pi/8) c, d; h d; cx a, c; h d; cu1(pi/8) c, d;
  h d; cx b, c; h d; cu1(-pi/8) c, d; h d; cx a, c; h d; cu1(pi/8) c, d; h d; }
";

// ------------------------------------------------------------------ the parser

struct Parser {
    tokens: Vec<(Token, usize)>,
    next: usize,
    version_2: bool,
    qelib1: bool,
    stdgates: bool,
    circuit: QuantumCircuit,
    num_gates: usize,
    angle_steps: usize,
    /// First number and size of each register; a single qubit or bit has size `None`.
    qubits: HashMap<String, (usize, Option<usize>)>,
    bits: HashMap<String, (usize, Option<usize>)>,
    inputs: Values,
    gates: HashMap<String, Rc<Definition>>,
}

impl Parser {
    /// The line of the last token taken.
    fn line(&self) -> usize {
        self.tokens[self.next.saturating_sub(1)].1
    }

    fn peek(&self) -> &Token {
        &self.tokens[self.next].0
    }

    fn take(&mut self) -> Token {
        let token = self.peek().clone();
        self.next = (self.next + 1).min(self.tokens.len() - 1);
        token
    }

    fn skip(&mut self, symbol: &str) -> bool {
        let found = matches!(self.peek(), Token::Symbol(s) if *s == symbol);
        if found {
            self.take();
        }
        found
    }

    fn skip_name(&mut self, name: &str) -> bool {
        let found = matches!(self.peek(), Token::Name(n) if n == name);
        if found {
            self.take();
        }
        found
    }

    fn expect(&mut self, symbol: &str) -> Result<(), String> {
        match self.skip(symbol) {
            true => Ok(()),
            false => Err(self.unexpected(&format!("'{symbol}'"))),
        }
    }

    fn unexpected(&mut self, wanted: &str) -> String {
        let found = match self.take() {
            Token::Name(n) => format!("'{n}'"),
            Token::Int(n) => format!("'{n}'"),
            Token::Float(x) => format!("'{x}'"),
            Token::Text(t) => format!("\"{t}\""),
            Token::Symbol(s) => format!("'{s}'"),
            Token::End => "the end of the program".into(),
        };
        format!("expected {wanted}, found {found}")
    }

    fn name(&mut self) -> Result<String, String> {
        match self.peek() {
            Token::Name(_) => match self.take() {
                Token::Name(n) => Ok(n),
                _ => unreachable!(),
            },
            _ => Err(self.unexpected("a name")),
        }
    }

    /// Whether a gate can be used without a definition.
    fn is_known(&self, name: &str) -> bool {
        GATES.iter().any(|(n, _, _, source)| {
            *n == name
                && match source {
                    Source::Language => true,
                    Source::Language2 => self.version_2,
                    Source::Language3 => !self.version_2,
                    Source::Includes => self.qelib1 || self.stdgates,
                    Source::Qelib1 => self.qelib1,
                    Source::Stdgates => self.stdgates,
                    Source::Rusq => false,
                }
        })
    }

    /// A name that is not in use yet. (In version 2 a register can have the name of a
    /// gate: later versions of qelib1.inc have more gates than the one a program was
    /// written for.)
    fn new_name(&mut self) -> Result<String, String> {
        let name = self.name()?;
        let taken = self.qubits.contains_key(&name)
            || self.bits.contains_key(&name)
            || self.inputs.contains_key(&name)
            || self.gates.contains_key(&name)
            || !self.version_2 && self.is_known(&name);
        match taken || name.starts_with('$') {
            true => Err(format!("the name '{name}' is already used")),
            false => Ok(name),
        }
    }

    // -------------------------------------------------------------- statements

    fn program(&mut self) -> Result<(), String> {
        let has_version = self.skip_name("OPENQASM");
        if has_version {
            let version = match self.take() {
                Token::Int(v) => v as f64,
                Token::Float(v) => v,
                _ => return Err("expected a version number".into()),
            };
            if !(2.0..4.0).contains(&version) {
                return Err(format!("OpenQASM {version} is not supported, only 2 and 3"));
            }
            self.version_2 = version < 3.0;
            self.expect(";")?;
        }
        let text = |t: &(Token, usize)| t.0 == Token::Text("qelib1.inc".into());
        self.version_2 |= !has_version && self.tokens.iter().any(text);
        while *self.peek() != Token::End {
            let gates = self.statement(0)?;
            self.circuit.instructions.extend(gates);
        }
        Ok(())
    }

    /// Reads a statement; the operations it stands for. `depth`: in how many `if`s it is.
    fn statement(&mut self, depth: usize) -> Result<Vec<Gate>, String> {
        let start = self.next;
        let Token::Name(word) = self.peek().clone() else {
            return Err(self.unexpected("a statement"));
        };
        if depth > 0
            && matches!(
                word.as_str(),
                "qubit" | "bit" | "qreg" | "creg" | "gate" | "input" | "include"
            )
        {
            return Err(format!("'{word}' inside of an 'if' is not supported"));
        }
        self.take();
        match word.as_str() {
            "include" => {
                let Token::Text(file) = self.take() else {
                    return Err("expected a file name".into());
                };
                self.expect(";")?;
                match file.as_str() {
                    "stdgates.inc" => self.stdgates = true,
                    "qelib1.inc" if self.qelib1 => {}
                    "qelib1.inc" => {
                        self.qelib1 = true;
                        let program = (std::mem::take(&mut self.tokens), self.next);
                        (self.tokens, self.next) = (tokenize(QELIB1)?, 0);
                        while self.skip_name("gate") {
                            self.definition()?;
                        }
                        (self.tokens, self.next) = program;
                    }
                    _ => {
                        return Err(format!(
                            "cannot include \"{file}\": only qelib1.inc and stdgates.inc are known"
                        ));
                    }
                }
            }
            "qubit" | "bit" => {
                let size = self.size()?;
                let name = self.new_name()?;
                self.declare(name.clone(), size, word == "qubit")?;
                if word == "bit" && self.skip("=") {
                    let (first, size) = self.wires_of(&name, false)?;
                    let bits = first..first + size.unwrap_or(1);
                    return self.measurement_into(bits);
                }
                self.expect(";")?;
            }
            "qreg" | "creg" => {
                let name = self.new_name()?;
                let size = self.size()?;
                self.declare(name, size, word == "qreg")?;
                self.expect(";")?;
            }
            "input" => {
                let kind = self.name()?;
                if kind != "float" && kind != "angle" {
                    return Err(format!("inputs of type '{kind}' are not supported"));
                }
                self.size()?;
                let name = self.new_name()?;
                self.expect(";")?;
                let value = Parameter::new(&name).into_param_expr();
                self.inputs.insert(name, value);
            }
            "gate" => self.definition()?,
            "measure" => {
                let from = self.operand(true)?;
                if !self.skip("->") {
                    return Err("a measurement without a place for its result".into());
                }
                let to = self.operand(false)?;
                self.expect(";")?;
                return self.measurements(from.0, to.0);
            }
            "reset" => {
                let (qubits, _) = self.operand(true)?;
                self.expect(";")?;
                self.count(qubits.len())?;
                let reset = |q| Gate::Reset(VirtualQubit(q));
                return Ok(qubits.into_iter().map(reset).collect());
            }
            "barrier" => {
                let mut qubits = Vec::new();
                while *self.peek() != Token::Symbol(";") {
                    let (more, _) = self.operand(true)?;
                    self.count(more.len())?;
                    qubits.extend(more);
                    if !self.skip(",") {
                        break;
                    }
                }
                self.expect(";")?;
                self.count(1)?;
                let qubits = qubits.into_iter().map(VirtualQubit).collect();
                return Ok(vec![Gate::Barrier(qubits)]);
            }
            "if" => return self.conditional(depth),
            _ if self.bits.contains_key(&word)
                && matches!(self.peek(), Token::Symbol("=" | "[")) =>
            {
                self.next = start;
                let (bits, _) = self.operand(false)?;
                if !self.skip("=") {
                    return Err(self.unexpected("'='"));
                }
                return self.measurement_into(bits);
            }
            "OPENQASM" => return Err("the version must come first".into()),
            _ => {
                self.next = start;
                return self.gate_call();
            }
        }
        Ok(vec![])
    }

    /// `[n]` or nothing.
    fn size(&mut self) -> Result<Option<usize>, String> {
        if !self.skip("[") {
            return Ok(None);
        }
        let size = self.whole_number()?;
        self.expect("]")?;
        match usize::try_from(size) {
            Ok(n) if n > 0 => Ok(Some(n)),
            _ => Err(format!("{size} is not a size")),
        }
    }

    fn declare(&mut self, name: String, size: Option<usize>, qubits: bool) -> Result<(), String> {
        let n = size.unwrap_or(1);
        if qubits && self.qubits.is_empty() && self.circuit.num_qubits > 0 {
            return Err(format!(
                "the register '{name}' in a program with qubits like '$0'"
            ));
        }
        let (registers, before) = match qubits {
            true => (&mut self.qubits, self.circuit.num_qubits),
            false => (&mut self.bits, self.circuit.num_bits),
        };
        if n > MAX_WIRES - before {
            return Err(format!("more than {MAX_WIRES} qubits or bits"));
        }
        registers.insert(name.clone(), (before, size));
        match qubits {
            true => self.circuit.add_register(&name, n),
            false => self.circuit.add_classical_register(&name, n),
        };
        Ok(())
    }

    /// Counts operations before they are made.
    fn count(&mut self, more: usize) -> Result<(), String> {
        self.num_gates = self.num_gates.saturating_add(more);
        match self.num_gates > MAX_GATES {
            true => Err(format!("the program has more than {MAX_GATES} operations")),
            false => Ok(()),
        }
    }

    /// The rest of `bits = measure qubits;`
    fn measurement_into(&mut self, bits: Range<usize>) -> Result<Vec<Gate>, String> {
        if !self.skip_name("measure") {
            return Err("bits can only be set by measurements".into());
        }
        let (qubits, _) = self.operand(true)?;
        self.expect(";")?;
        self.measurements(qubits, bits)
    }

    fn measurements(&mut self, from: Range<usize>, to: Range<usize>) -> Result<Vec<Gate>, String> {
        if from.len() != to.len() {
            let (a, b) = (from.len(), to.len());
            return Err(format!("{a} qubits are measured into {b} bits"));
        }
        self.count(from.len())?;
        let pairs = from.into_iter().zip(to);
        let measure = |(q, b)| Gate::Measure(VirtualQubit(q), VirtualBit(b));
        Ok(pairs.map(measure).collect())
    }

    // -------------------------------------------------------------- if

    fn conditional(&mut self, depth: usize) -> Result<Vec<Gate>, String> {
        self.expect("(")?;
        let condition = self.condition()?;
        self.expect(")")?;
        // Each bit of the condition becomes an `if` of its own.
        let depth = depth + condition.as_ref().map_or(1, |c| c.len().max(1));
        if depth > MAX_NESTING {
            return Err("'if' is nested too deep, or compares too many bits".into());
        }
        let then = self.block(depth)?;
        let mut out = Vec::new();
        if self.skip_name("else") {
            let otherwise = self.block(depth)?;
            // Not (a and b) is: not a, or a and not b.
            let Some(condition) = &condition else {
                return Ok(otherwise);
            };
            let used: HashSet<usize> = condition.iter().map(|c| c.0).collect();
            if sets_bits(&then, &used) || sets_bits(&otherwise, &used) {
                return Err("an 'if' with 'else' that measures into its condition".into());
            }
            for k in 0..condition.len() {
                self.count(otherwise.len())?;
                let mut case = condition[..=k].to_vec();
                case[k].1 = !case[k].1;
                out.push(only_if(&case, otherwise.clone()));
            }
        }
        match condition {
            Some(always) if always.is_empty() => return Ok(then),
            Some(condition) => {
                self.count(condition.len())?;
                out.insert(0, only_if(&condition, then));
            }
            None => {}
        }
        Ok(out)
    }

    fn block(&mut self, depth: usize) -> Result<Vec<Gate>, String> {
        if !self.skip("{") {
            return self.statement(depth);
        }
        let mut out = Vec::new();
        while !self.skip("}") {
            out.extend(self.statement(depth)?);
        }
        Ok(out)
    }

    /// Bits and the values they must all have. `None` if that is impossible.
    fn condition(&mut self) -> Result<Option<Vec<(usize, bool)>>, String> {
        let mut all: Vec<(usize, bool)> = Vec::new();
        let mut possible = true;
        loop {
            let negated = self.skip("!");
            let in_parentheses = self.skip("(");
            let (bits, is_register) = self.operand(false)?;
            let mut equal = !negated;
            let compared = !negated
                && (self.skip("==")
                    || self.skip("!=") && {
                        equal = false;
                        true
                    });
            let value = if compared {
                match self.take() {
                    Token::Int(v) => v,
                    Token::Name(n) if n == "true" => 1,
                    Token::Name(n) if n == "false" => 0,
                    _ => return Err("bits can only be compared with whole numbers".into()),
                }
            } else if is_register {
                return Err("a register needs a comparison, such as c == 1".into());
            } else {
                1
            };
            if in_parentheses {
                self.expect(")")?;
            }
            if !equal && bits.len() > 1 {
                return Err("'!=' is only supported for single bits".into());
            }
            possible &= bits.len() >= 64 || value >> bits.len() == 0 || !equal;
            if all.len() + bits.len() > MAX_NESTING {
                return Err("an 'if' compares too many bits".into());
            }
            for (k, bit) in bits.into_iter().enumerate() {
                let is_one = k < 64 && value >> k & 1 == 1;
                // A bit is never equal to 2, and always different from it.
                if value > 1 && !equal {
                    continue;
                }
                let wanted = is_one == equal;
                match all.iter().find(|(b, _)| *b == bit) {
                    Some((_, other)) => possible &= *other == wanted,
                    None => all.push((bit, wanted)),
                }
            }
            if !self.skip("&&") {
                break;
            }
        }
        Ok(possible.then_some(all))
    }

    // -------------------------------------------------------------- operands

    /// Numbers of the qubits or bits of `name` or `name[…]`, and whether it is a register
    /// (or a part of one) and not a single wire.
    fn operand(&mut self, qubits: bool) -> Result<(Range<usize>, bool), String> {
        let name = self.name()?;
        let (first, size) = self.wires_of(&name, qubits)?;
        let all = first..first + size.unwrap_or(1);
        if !self.skip("[") {
            return Ok((all, size.is_some()));
        }
        let first = self.index(&name, size)?;
        if self.skip(":") {
            let last = self.index(&name, size)?;
            self.expect("]")?;
            if last < first {
                return Err(format!("{name}[{first}:{last}] is empty"));
            }
            return Ok((all.start + first..all.start + last + 1, true));
        }
        self.expect("]")?;
        Ok((all.start + first..all.start + first + 1, false))
    }

    /// The first qubit or bit with this name, and the size if it is a register.
    fn wires_of(&mut self, name: &str, qubits: bool) -> Result<(usize, Option<usize>), String> {
        if let Some(number) = name.strip_prefix('$').filter(|_| qubits && !self.version_2) {
            return Ok((self.hardware_qubit(number)?, None));
        }
        let registers = if qubits { &self.qubits } else { &self.bits };
        let what = if qubits { "qubit" } else { "bit" };
        let found = registers.get(name).copied();
        found.ok_or(format!("there is no {what} register '{name}'"))
    }

    /// `$3` is qubit 3 of a device. Such a program has no registers of qubits.
    fn hardware_qubit(&mut self, number: &str) -> Result<usize, String> {
        let known = number.parse().ok().filter(|k| *k < MAX_WIRES);
        let k: usize = known.ok_or(format!("'${number}' is not a qubit"))?;
        if !self.qubits.is_empty() {
            return Err(format!("'${number}' in a program with registers of qubits"));
        }
        self.circuit.num_qubits = self.circuit.num_qubits.max(k + 1);
        Ok(k)
    }

    /// An index into a register; -1 is the last.
    fn index(&mut self, name: &str, size: Option<usize>) -> Result<usize, String> {
        let size = size.ok_or(format!("'{name}' is not a register"))?;
        let i = self.whole_number()?;
        let from_start = if i < 0 { i + size as i64 } else { i };
        match usize::try_from(from_start) {
            Ok(k) if k < size => Ok(k),
            _ => Err(format!("{name}[{i}] does not exist, the size is {size}")),
        }
    }

    fn whole_number(&mut self) -> Result<i64, String> {
        let e = self.expression()?;
        whole(&evaluate(&e, &Values::new(), &mut self.angle_steps)?)
    }

    // -------------------------------------------------------------- gates

    fn gate_call(&mut self) -> Result<Vec<Gate>, String> {
        let call = self.call()?;
        let mut operands = Vec::new();
        while *self.peek() != Token::Symbol(";") {
            operands.push(self.operand(true)?);
            if !self.skip(",") {
                break;
            }
        }
        self.expect(";")?;
        // Registers stand for one call for each of their qubits.
        let sizes = operands.iter().filter(|(_, is_register)| *is_register);
        let sizes: HashSet<usize> = sizes.map(|(qubits, _)| qubits.len()).collect();
        if sizes.len() > 1 {
            return Err("the registers have different sizes".into());
        }
        let times = sizes.into_iter().next().unwrap_or(1);
        let inputs = self.inputs.clone();
        let mut out = Vec::new();
        for k in 0..times {
            let qubit = |(qubits, is_register): &(Range<usize>, bool)| {
                VirtualQubit(qubits.start + if *is_register { k } else { 0 })
            };
            let qubits: Vec<VirtualQubit> = operands.iter().map(qubit).collect();
            let mut sorted: Vec<usize> = qubits.iter().map(|q| q.0).collect();
            sorted.sort_unstable();
            if sorted.windows(2).any(|w| w[0] == w[1]) {
                return Err(format!("'{}' uses a qubit twice", call.name));
            }
            out.extend(self.act(&call, &inputs, &qubits)?.gates);
        }
        Ok(out)
    }

    /// Modifiers, name and angles of a call.
    fn call(&mut self) -> Result<Call, String> {
        let mut modifiers = Vec::new();
        loop {
            let name = self.name()?;
            let one = || vec![Step::Number(1.0)];
            let modifier = match name.as_str() {
                "inv" => Modifier::Inverse,
                "pow" => {
                    self.expect("(")?;
                    let power = self.expression()?;
                    self.expect(")")?;
                    Modifier::Power(power)
                }
                "ctrl" | "negctrl" => {
                    let mut number = one();
                    if self.skip("(") {
                        number = self.expression()?;
                        self.expect(")")?;
                    }
                    Modifier::Control(number, name == "ctrl")
                }
                _ => {
                    self.check_gate(&name)?;
                    let mut angles = Vec::new();
                    if self.skip("(") && !self.skip(")") {
                        loop {
                            angles.push(self.expression()?);
                            if !self.skip(",") {
                                break;
                            }
                        }
                        self.expect(")")?;
                    }
                    return Ok(Call {
                        modifiers,
                        definition: self.gates.get(&name).cloned(),
                        name,
                        angles,
                    });
                }
            };
            if self.version_2 {
                return Err(format!("'{name}' needs OpenQASM 3"));
            }
            self.expect("@")?;
            modifiers.push(modifier);
        }
    }

    fn check_gate(&self, name: &str) -> Result<(), String> {
        if self.gates.contains_key(name) || self.is_known(name) {
            return Ok(());
        }
        let is_in_table = |g: &&(&str, usize, usize, Source)| g.0 == name;
        match GATES.iter().find(is_in_table).map(|g| g.3) {
            Some(Source::Qelib1) => Err(format!("the gate '{name}' is only in qelib1.inc")),
            Some(Source::Stdgates) => Err(format!("the gate '{name}' is only in stdgates.inc")),
            Some(Source::Includes) => Err(format!(
                "there is no gate '{name}' without including stdgates.inc or qelib1.inc"
            )),
            _ => Err(format!("'{name}' is not supported, or not defined")),
        }
    }

    /// `gate name(angles) qubits { calls }`, after the word `gate`.
    fn definition(&mut self) -> Result<(), String> {
        let start = self.next;
        let name = self.name()?;
        // Programs in version 2 often define gates that newer includes have.
        if !self.version_2 && (self.gates.contains_key(&name) || self.is_known(&name)) {
            return Err(format!("the gate '{name}' is already defined"));
        }
        let mut angles = Vec::new();
        if self.skip("(") && !self.skip(")") {
            angles = self.names()?;
            self.expect(")")?;
        }
        let qubits = self.names()?;
        for names in [&angles, &qubits] {
            if names.iter().collect::<HashSet<_>>().len() < names.len() {
                return Err(format!("two arguments of '{name}' have the same name"));
            }
        }
        self.expect("{")?;
        let mut body = Vec::new();
        let mut depth = 1;
        while !self.skip("}") {
            if self.skip_name("barrier") {
                // Has no effect on what the gate does.
                while !self.skip(";") {
                    self.name()?;
                    self.skip(",");
                }
                continue;
            }
            let call = self.call()?;
            let steps = call.angles.iter().flatten();
            for step in steps {
                if let Step::Name(n) = step
                    && !angles.contains(n)
                    && constant(n).is_none()
                {
                    return Err(format!("'{n}' is not an angle of '{name}'"));
                }
            }
            let mut on = Vec::new();
            while *self.peek() != Token::Symbol(";") {
                let q = self.name()?;
                let k = qubits.iter().position(|p| *p == q);
                on.push(k.ok_or(format!("'{q}' is not a qubit of '{name}'"))?);
                if !self.skip(",") {
                    break;
                }
            }
            self.expect(";")?;
            if on.iter().collect::<HashSet<_>>().len() < on.len() {
                return Err(format!("'{}' uses a qubit twice", call.name));
            }
            if let Some(inner) = &call.definition {
                depth = depth.max(inner.depth + 1);
            }
            body.push((call, on));
        }
        if depth > MAX_NESTING {
            return Err("gate definitions are nested too deep".into());
        }
        // The definitions that our own writer adds stand for gates that Rusq has.
        let ours = crate::DEFINED.iter().find(|(n, _)| *n == name);
        if let Some((_, text)) = ours {
            let theirs = self.tokens[start..self.next].iter().map(|t| &t.0);
            let own = tokenize(text)?;
            if theirs.eq(own[1..own.len() - 1].iter().map(|t| &t.0)) {
                body.clear();
                body.push((
                    Call {
                        modifiers: vec![],
                        name: format!("rusq {name}"),
                        angles: angles.iter().map(|a| vec![Step::Name(a.clone())]).collect(),
                        definition: None,
                    },
                    vec![0, 1],
                ));
            }
        }
        let definition = Definition {
            angles,
            num_qubits: qubits.len(),
            body,
            depth,
        };
        self.gates.insert(name, Rc::new(definition));
        Ok(())
    }

    fn names(&mut self) -> Result<Vec<String>, String> {
        let mut names = vec![self.name()?];
        while self.skip(",") {
            names.push(self.name()?);
        }
        Ok(names)
    }

    /// What a call does to these qubits.
    fn act(
        &mut self,
        call: &Call,
        values: &Values,
        qubits: &[VirtualQubit],
    ) -> Result<Action, String> {
        // Controls come first, those of the first modifier before the others.
        let mut controls: Vec<Vec<(VirtualQubit, bool)>> = Vec::new();
        let mut rest = qubits;
        for modifier in &call.modifiers {
            let mut these = Vec::new();
            if let Modifier::Control(number, on_one) = modifier {
                let n = whole(&evaluate(number, values, &mut self.angle_steps)?)?;
                let n = usize::try_from(n).ok().filter(|n| *n > 0);
                let n = n.ok_or("the number of controls must be positive")?;
                if n > rest.len() {
                    return Err(format!(
                        "'{}' has too few qubits for its controls",
                        call.name
                    ));
                }
                these.extend(rest[..n].iter().map(|q| (*q, *on_one)));
                rest = &rest[n..];
            }
            controls.push(these);
        }
        let work = &mut self.angle_steps;
        let angles = call.angles.iter().map(|a| evaluate(a, values, work));
        let angles = angles.collect::<Result<Vec<_>, _>>()?;
        for angle in &angles {
            // A long sum takes as much memory as many gates.
            self.count(angle.parameters().len().saturating_sub(1))?;
            if let ParameterExpr::Literal(v) = angle
                && !v.is_finite()
            {
                return Err(format!("an angle of '{}' is {v}", call.name));
            }
        }
        let mut action = self.plain(call, &angles, rest)?;
        for (modifier, controls) in call.modifiers.iter().zip(controls).rev() {
            match modifier {
                Modifier::Inverse => action = action.inverse(),
                Modifier::Power(power) => {
                    let power = whole(&evaluate(power, values, &mut self.angle_steps)?)?;
                    if power < 0 {
                        action = action.inverse();
                    }
                    let times = power.unsigned_abs() as usize;
                    self.count(times.saturating_mul(action.gates.len()))?;
                    let gates = (0..times.min(MAX_GATES)).flat_map(|_| action.gates.clone());
                    action = Action {
                        gates: match action.gates.is_empty() {
                            true => vec![],
                            false => gates.collect(),
                        },
                        phase: action.phase * times as f64,
                    };
                }
                Modifier::Control(..) => {
                    self.count(action.gates.len().saturating_mul(controls.len()))?;
                    let off = controls.iter().filter(|(_, on_one)| !on_one);
                    let flips: Vec<Gate> = off.map(|(q, _)| Gate::X(*q)).collect();
                    let controls: Vec<VirtualQubit> = controls.iter().map(|c| c.0).collect();
                    action = action.controlled(&controls);
                    let gates = [flips.clone(), action.gates, flips].concat();
                    action.gates = gates;
                }
            }
        }
        Ok(action)
    }

    /// What a gate without modifiers does.
    fn plain(
        &mut self,
        call: &Call,
        angles: &[ParameterExpr],
        qubits: &[VirtualQubit],
    ) -> Result<Action, String> {
        let name = call.name.as_str();
        let Some(definition) = &call.definition else {
            self.count(1)?;
            return standard_gate(name, angles, qubits);
        };
        if (angles.len(), qubits.len()) != (definition.angles.len(), definition.num_qubits) {
            let wanted = (definition.angles.len(), definition.num_qubits);
            return Err(wrong_arguments(name, wanted, angles, qubits));
        }
        self.count(1)?;
        let values = definition.angles.iter().cloned();
        let values: Values = values.zip(angles.iter().cloned()).collect();
        let mut all = Action {
            gates: vec![],
            phase: ParameterExpr::Literal(0.0),
        };
        for (call, on) in &definition.body {
            let on: Vec<VirtualQubit> = on.iter().map(|&k| qubits[k]).collect();
            let action = self.act(call, &values, &on)?;
            all.gates.extend(action.gates);
            all.phase = all.phase + action.phase;
        }
        Ok(all)
    }

    // -------------------------------------------------------------- expressions

    fn expression(&mut self) -> Result<Expression, String> {
        let mut out = Vec::new();
        self.sum(0, &mut out)?;
        Ok(out)
    }

    fn sum(&mut self, depth: usize, out: &mut Expression) -> Result<(), String> {
        self.product(depth, out)?;
        while let Some(op) = self.operator(&["+", "-"]) {
            self.product(depth, out)?;
            out.push(Step::Binary(op));
        }
        Ok(())
    }

    fn product(&mut self, depth: usize, out: &mut Expression) -> Result<(), String> {
        self.signed(depth, out)?;
        while let Some(op) = self.operator(&["*", "/"]) {
            self.signed(depth, out)?;
            out.push(Step::Binary(op));
        }
        Ok(())
    }

    /// `-a ** b` is `-(a ** b)`.
    fn signed(&mut self, depth: usize, out: &mut Expression) -> Result<(), String> {
        if depth > MAX_NESTING {
            return Err("an expression is nested too deep".into());
        }
        if self.skip("-") {
            self.signed(depth + 1, out)?;
            out.push(Step::Negate);
            return Ok(());
        }
        if self.skip("+") {
            return self.signed(depth + 1, out);
        }
        self.atom(depth, out)?;
        // In OpenQASM 3 `^` is a bitwise operation.
        let powers: &[&str] = if self.version_2 {
            &["^", "**"]
        } else {
            &["**"]
        };
        if self.operator(powers).is_some() {
            self.signed(depth + 1, out)?;
            out.push(Step::Binary("**"));
        }
        Ok(())
    }

    fn atom(&mut self, depth: usize, out: &mut Expression) -> Result<(), String> {
        match self.peek().clone() {
            Token::Int(v) => out.push(Step::Number(v as f64)),
            Token::Float(v) => out.push(Step::Number(v)),
            Token::Name(name) => {
                self.take();
                let function = FUNCTIONS.iter().find(|(f, _)| *f == name);
                if let Some((name, f)) = function
                    && self.skip("(")
                {
                    self.sum(depth + 1, out)?;
                    self.expect(")")?;
                    out.push(Step::Call(name, *f));
                } else {
                    out.push(Step::Name(name));
                }
                return Ok(());
            }
            Token::Symbol("(") => {
                self.take();
                self.sum(depth + 1, out)?;
                return self.expect(")");
            }
            _ => return Err(self.unexpected("a number")),
        }
        self.take();
        Ok(())
    }

    fn operator(&mut self, options: &[&str]) -> Option<&'static str> {
        match self.peek() {
            Token::Symbol(s) if options.contains(s) => {
                let s = *s;
                self.take();
                Some(s)
            }
            _ => None,
        }
    }
}

fn whole(value: &ParameterExpr) -> Result<i64, String> {
    match value {
        ParameterExpr::Literal(v) if v.fract() == 0.0 && v.abs() < 1e15 => Ok(*v as i64),
        other => Err(format!("expected a whole number, not {other}")),
    }
}

/// `gates`, if all these bits have these values.
fn only_if(condition: &[(usize, bool)], gates: Vec<Gate>) -> Gate {
    let mut body = gates;
    for &(bit, value) in condition.iter().rev() {
        body = vec![Gate::If {
            condition: (VirtualBit(bit), value),
            then_branch: body,
        }];
    }
    body.pop().expect("at least one condition")
}

fn sets_bits(gates: &[Gate], bits: &HashSet<usize>) -> bool {
    gates.iter().any(|g| match g {
        Gate::Measure(_, b) => bits.contains(&b.0),
        Gate::If { then_branch, .. } => sets_bits(then_branch, bits),
        _ => false,
    })
}
