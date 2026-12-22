//! Reading and writing the Stim circuit text format (`.stim`).
//!
//! The parser follows Stim's reader (`src/stim/circuit/circuit.cc`,
//! `circuit.h`, `gate_target.h`) character by character, so it accepts and
//! rejects the same inputs. Two additions:
//! - errors carry the line number,
//! - numbers are printed without loss (Stim prints 6 significant digits, so
//!   `X_ERROR(0.0012345678)` comes back as `X_ERROR(0.00123457)`).

use crate::circuit::too_deep;
use crate::circuit::{
    Circuit, Item, TARGET_INVERTED_BIT, TARGET_PAULI_X_BIT, TARGET_PAULI_Z_BIT, Target,
};
use crate::gates::{Gate, IS_BLOCK};
use crate::limits::MAX_BLOCK_DEPTH;
use std::fmt::{self, Write};

/// A parse error with the 1-based line where the failing instruction starts.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParseError {
    pub line: usize,
    pub message: String,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.message)
    }
}

impl std::error::Error for ParseError {}

const EOF: i32 = -1;

struct Reader<'a> {
    bytes: &'a [u8],
    pos: usize,
    /// Number of newlines consumed so far.
    newlines: usize,
}

impl Reader<'_> {
    fn next(&mut self) -> i32 {
        match self.bytes.get(self.pos) {
            Some(&b) => {
                self.pos += 1;
                if b == b'\n' {
                    self.newlines += 1;
                }
                b as i32
            }
            None => EOF,
        }
    }
}

type Res<T> = Result<T, String>;

fn is_space(c: i32) -> bool {
    matches!(c, 0x20 | 0x09 | 0x0A | 0x0B | 0x0C | 0x0D)
}

fn is_digit(c: i32) -> bool {
    (b'0' as i32..=b'9' as i32).contains(&c)
}

fn describe(c: i32) -> String {
    if c == EOF {
        "end of input".to_string()
    } else {
        (c as u8 as char).to_string()
    }
}

impl Circuit {
    /// Parses Stim circuit text.
    pub fn from_stim_str(text: &str) -> Result<Circuit, ParseError> {
        let mut r = Reader {
            bytes: text.as_bytes(),
            pos: 0,
            newlines: 0,
        };
        let mut circuit = Circuit::new();
        let mut line = 1;
        read_operations(&mut r, &mut circuit, 0, &mut line)
            .map_err(|message| ParseError { line, message })?;
        Ok(circuit)
    }

    /// Writes the circuit as Stim text. The output parses back to an equal circuit.
    pub fn to_stim_string(&self) -> String {
        let mut out = String::new();
        write_circuit(&mut out, self, 0);
        out
    }
}

impl fmt::Display for Circuit {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_stim_string())
    }
}

/// Reads instructions until the end of input (or the closing `}` of a block, inside
/// `depth` blocks).
/// `line` is set to the line of the instruction being read, for error reports.
fn read_operations(
    r: &mut Reader,
    circuit: &mut Circuit,
    depth: usize,
    line: &mut usize,
) -> Res<()> {
    let in_block = depth > 0;
    loop {
        // Like Stim, the character that ended the previous instruction is dropped here.
        let mut c = r.next();
        skip_dead_space(r, &mut c);
        *line = r.newlines + 1;
        if c == EOF {
            return if in_block {
                Err("Unterminated block. Got a '{' without an eventual '}'.".to_string())
            } else {
                Ok(())
            };
        }
        if c == b'}' as i32 {
            return if in_block {
                Ok(())
            } else {
                Err("Uninitiated block. Got a '}' without a '{'.".to_string())
            };
        }
        read_instruction(r, circuit, c, depth, line)?;
    }
}

fn skip_dead_space(r: &mut Reader, c: &mut i32) {
    loop {
        while is_space(*c) {
            *c = r.next();
        }
        if *c != b'#' as i32 {
            return;
        }
        while *c != b'\n' as i32 && *c != EOF {
            *c = r.next();
        }
    }
}

fn read_instruction(
    r: &mut Reader,
    circuit: &mut Circuit,
    first: i32,
    depth: usize,
    line: &mut usize,
) -> Res<()> {
    let start_line = *line;
    let mut c = first;

    // Gate name: [A-Za-z0-9_], at most 32 characters (longer names can't match).
    let mut name = String::new();
    while c != EOF && (c as u8 == b'_' || (c as u8).is_ascii_alphanumeric()) && name.len() < 32 {
        name.push(c as u8 as char);
        c = r.next();
    }
    let gate = Gate::from_name(&name).ok_or_else(|| format!("Gate not found: '{name}'"))?;

    let tag = read_tag(r, &mut c, gate)?;
    let args = read_parens_args(r, &mut c, gate)?;

    if gate.has(IS_BLOCK) {
        // `REPEAT N {`
        let mut counts = Vec::new();
        while next_arg(r, &mut c, true)? {
            counts.push(read_u63(r, &mut c)?);
        }
        if c != b'{' as i32 {
            return Err(format!("Missing '{{' at start of {} block.", gate.name()));
        }
        if counts.len() != 1 {
            return Err(
                "Invalid instruction. Expected one repetition arg like `REPEAT 100 {`.".to_string(),
            );
        }
        if counts[0] == 0 {
            return Err("Repeating 0 times is not supported.".to_string());
        }
        // Stim reads and then ignores parens arguments on REPEAT.
        if depth == MAX_BLOCK_DEPTH {
            return Err(too_deep());
        }
        let mut body = Circuit::new();
        read_operations(r, &mut body, depth + 1, line)?;
        *line = start_line;
        return circuit.append_repeat_at_line(counts[0], body, &tag, start_line);
    }

    let mut targets = Vec::new();
    let mut need_space = true;
    while next_arg(r, &mut c, need_space)? {
        let t = read_target(r, &mut c)?;
        need_space = !t.is_combiner();
        targets.push(t);
    }
    if c == b'{' as i32 {
        return Err("Unexpected '{'.".to_string());
    }
    circuit.append_at_line(gate, &targets, &args, &tag, start_line)
}

/// Stim's `read_until_next_line_arg`: skips spacing and comments, returns
/// whether another argument follows on this line.
fn next_arg(r: &mut Reader, c: &mut i32, space_required: bool) -> Res<bool> {
    if *c == b'*' as i32 {
        return Ok(true);
    }
    if space_required && !matches!(*c, 0x20 | 0x23 | 0x09 | 0x0A | 0x0D | 0x7B | EOF) {
        return Err("Targets must be separated by spacing.".to_string());
    }
    while matches!(*c, 0x20 | 0x09 | 0x0D) {
        *c = r.next();
    }
    if *c == b'#' as i32 {
        while *c != b'\n' as i32 && *c != EOF {
            *c = r.next();
        }
    }
    Ok(*c != b'\n' as i32 && *c != b'{' as i32 && *c != EOF)
}

fn read_tag(r: &mut Reader, c: &mut i32, gate: Gate) -> Res<String> {
    let mut tag = String::new();
    if *c != b'[' as i32 {
        return Ok(tag);
    }
    let mut bytes = Vec::new();
    *c = r.next();
    while *c != b']' as i32 {
        match *c {
            0x0A | 0x0D | EOF => {
                return Err(format!(
                    "A tag wasn't closed with ']' before the end of the line, while parsing the tag of a '{}' instruction.",
                    gate.name()
                ));
            }
            0x5C => {
                *c = r.next();
                bytes.push(match *c as u8 {
                    b'n' => b'\n',
                    b'r' => b'\r',
                    b'B' => b'\\',
                    b'C' => b']',
                    _ => {
                        return Err(format!(
                            "Unrecognized escape sequence '\\{}' in a tag.",
                            describe(*c)
                        ));
                    }
                });
            }
            _ => bytes.push(*c as u8),
        }
        *c = r.next();
    }
    *c = r.next();
    tag.push_str(&String::from_utf8(bytes).map_err(|_| "Tag is not valid UTF-8.".to_string())?);
    Ok(tag)
}

fn read_parens_args(r: &mut Reader, c: &mut i32, gate: Gate) -> Res<Vec<f64>> {
    let mut args = Vec::new();
    if *c != b'(' as i32 {
        return Ok(args);
    }
    *c = r.next();
    skip_line_space(r, c);
    loop {
        args.push(read_double(r, c)?);
        skip_line_space(r, c);
        if *c != b',' as i32 {
            break;
        }
        *c = r.next();
        skip_line_space(r, c);
    }
    skip_line_space(r, c);
    if *c != b')' as i32 {
        return Err(format!(
            "Parens arguments for '{}' didn't end with a ')'.",
            gate.name()
        ));
    }
    *c = r.next();
    Ok(args)
}

fn skip_line_space(r: &mut Reader, c: &mut i32) {
    while *c == b' ' as i32 || *c == b'\t' as i32 {
        *c = r.next();
    }
}

/// Stim's `read_normal_double`: up to 63 characters from `[0-9.eE+-]`,
/// all of which must form one finite number. An empty number reads as 0,
/// as it does with `strtod` in Stim.
fn read_double(r: &mut Reader, c: &mut i32) -> Res<f64> {
    let mut s = String::new();
    while s.len() < 63
        && matches!(*c as u8, b'0'..=b'9' | b'.' | b'e' | b'E' | b'+' | b'-')
        && *c != EOF
    {
        s.push(*c as u8 as char);
        *c = r.next();
    }
    if s.is_empty() {
        return Ok(0.0);
    }
    match s.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(format!("Not a real number: {s}")),
    }
}

fn read_u24(r: &mut Reader, c: &mut i32) -> Res<u32> {
    if !is_digit(*c) {
        return Err(format!("Expected a digit but got '{}'", describe(*c)));
    }
    let mut v: u32 = 0;
    while is_digit(*c) {
        v = v * 10 + (*c - b'0' as i32) as u32;
        if v >= 1 << 24 {
            return Err("Number too large.".to_string());
        }
        *c = r.next();
    }
    Ok(v)
}

fn read_u63(r: &mut Reader, c: &mut i32) -> Res<u64> {
    if !is_digit(*c) {
        return Err(format!("Expected a digit but got '{}'", describe(*c)));
    }
    let mut v: u64 = 0;
    while is_digit(*c) {
        v = v
            .checked_mul(10)
            .and_then(|v| v.checked_add((*c - b'0' as i32) as u64))
            .filter(|&v| v < 1 << 63)
            .ok_or("Number too large.")?;
        *c = r.next();
    }
    Ok(v)
}

fn expect_word(r: &mut Reader, c: &mut i32, word: &[u8], what: &str) -> Res<()> {
    for &w in word {
        if *c != w as i32 {
            return Err(format!(
                "Target started with '{}' but wasn't {what}.",
                word[0] as char
            ));
        }
        *c = r.next();
    }
    Ok(())
}

fn read_target(r: &mut Reader, c: &mut i32) -> Res<Target> {
    match *c as u8 {
        b'0'..=b'9' if *c != EOF => Ok(Target::qubit(read_u24(r, c)?)),
        b'r' => {
            expect_word(r, c, b"rec[-", "a record argument like 'rec[-1]'")?;
            let v = read_u24(r, c)?;
            expect_word(r, c, b"]", "a record argument like 'rec[-1]'")?;
            Ok(Target::rec(v))
        }
        b's' => {
            expect_word(r, c, b"sweep[", "a sweep bit argument like 'sweep[5]'")?;
            let v = read_u24(r, c)?;
            expect_word(r, c, b"]", "a sweep bit argument like 'sweep[5]'")?;
            Ok(Target::sweep(v))
        }
        b'!' => {
            *c = r.next();
            let t = if matches!(*c as u8, b'X' | b'Y' | b'Z' | b'x' | b'y' | b'z') && *c != EOF {
                read_pauli(r, c)?
            } else {
                Target::qubit(read_u24(r, c)?)
            };
            Ok(Target(t.0 ^ TARGET_INVERTED_BIT))
        }
        b'X' | b'Y' | b'Z' | b'x' | b'y' | b'z' => read_pauli(r, c),
        b'*' => {
            *c = r.next();
            Ok(Target::combiner())
        }
        _ => Err(format!("Unrecognized target prefix '{}'.", describe(*c))),
    }
}

fn read_pauli(r: &mut Reader, c: &mut i32) -> Res<Target> {
    let bits = match (*c as u8).to_ascii_uppercase() {
        b'X' => TARGET_PAULI_X_BIT,
        b'Y' => TARGET_PAULI_X_BIT | TARGET_PAULI_Z_BIT,
        _ => TARGET_PAULI_Z_BIT,
    };
    *c = r.next();
    if *c == b' ' as i32 {
        return Err("Pauli target followed by a space instead of a qubit index.".to_string());
    }
    Ok(Target(read_u24(r, c)? | bits))
}

// ---------------------------------------------------------------- printing

fn write_circuit(out: &mut String, circuit: &Circuit, indent: usize) {
    for (k, item) in circuit.items().enumerate() {
        if k > 0 {
            out.push('\n');
        }
        out.extend(std::iter::repeat_n(' ', indent));
        match item {
            Item::Repeat {
                count, body, tag, ..
            } => {
                out.push_str("REPEAT");
                write_tag(out, tag);
                let _ = writeln!(out, " {count} {{");
                write_circuit(out, body, indent + 4);
                out.push('\n');
                out.extend(std::iter::repeat_n(' ', indent));
                out.push('}');
            }
            Item::Instruction(inst) => {
                out.push_str(inst.gate.name());
                write_tag(out, inst.tag);
                if !inst.args.is_empty() {
                    out.push('(');
                    for (i, &a) in inst.args.iter().enumerate() {
                        if i > 0 {
                            out.push_str(", ");
                        }
                        out.push_str(&format_number(a));
                    }
                    out.push(')');
                }
                let mut skip_space = false;
                for t in inst.targets {
                    if t.is_combiner() {
                        skip_space = true;
                    } else if !skip_space {
                        out.push(' ');
                    } else {
                        skip_space = false;
                    }
                    let _ = write!(out, "{t}");
                }
            }
        }
    }
}

pub(crate) fn write_tag(out: &mut String, tag: &str) {
    if tag.is_empty() {
        return;
    }
    out.push('[');
    for ch in tag.chars() {
        match ch {
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\\' => out.push_str("\\B"),
            ']' => out.push_str("\\C"),
            _ => out.push(ch),
        }
    }
    out.push(']');
}

/// Formats a number so it parses back to exactly the same `f64`.
///
/// Uses the same layout as Stim (C++ `ostream`, `%g` style) so that numbers
/// with up to 6 significant digits print identically: whole numbers as
/// integers, otherwise scientific notation when the exponent is below -4 or at
/// least `max(6, digits)`. Unlike Stim, all significant digits are kept.
pub fn format_number(x: f64) -> String {
    if x.fract() == 0.0 && x > i64::MIN as f64 && x < i64::MAX as f64 {
        return format!("{}", x as i64);
    }
    // Shortest round-trip digits, e.g. "-1.2345e-5".
    let sci = format!("{x:e}");
    let (mantissa, exp) = sci.split_once('e').expect("`{:e}` always has an exponent");
    let exp: i32 = exp.parse().expect("valid exponent");
    let negative = mantissa.starts_with('-');
    let digits: String = mantissa.chars().filter(|c| c.is_ascii_digit()).collect();
    let n = digits.len() as i32;
    let sign = if negative { "-" } else { "" };

    if exp < -4 || exp >= n.max(6) {
        let rest = &digits[1..];
        let dot = if rest.is_empty() { "" } else { "." };
        let exp_sign = if exp < 0 { '-' } else { '+' };
        format!(
            "{sign}{}{dot}{rest}e{exp_sign}{:02}",
            &digits[..1],
            exp.abs()
        )
    } else if exp >= 0 {
        let split = (exp + 1) as usize;
        format!("{sign}{}.{}", &digits[..split], &digits[split..])
    } else {
        format!("{sign}0.{}{}", "0".repeat((-exp - 1) as usize), digits)
    }
}
