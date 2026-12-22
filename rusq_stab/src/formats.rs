//! Stim's result data formats: `01`, `b8`, `r8`, `hits`, `dets` and `ptb64`
//! (`stim help formats`). Shots are written and read one bit vector at a time; the
//! bytes are the same as Stim's.

use crate::limits::check_memory;
use std::io::{self, Write};

/// A result data format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// One line of '0'/'1' characters per shot.
    Zero1,
    /// Bit-packed, little-endian within each byte, `ceil(n / 8)` bytes per shot.
    B8,
    /// Run lengths of zeros between ones, with a terminating one per shot.
    R8,
    /// One line per shot: comma-separated indices of the true bits.
    Hits,
    /// One line per shot: `shot` then prefixed indices (`M3`, `D5`, `L0`).
    Dets,
    /// Groups of 64 shots, 8 bytes per bit holding that bit of the 64 shots.
    Ptb64,
}

impl Format {
    pub fn from_name(name: &str) -> Result<Format, String> {
        Ok(match name {
            "01" => Format::Zero1,
            "b8" => Format::B8,
            "r8" => Format::R8,
            "hits" => Format::Hits,
            "dets" => Format::Dets,
            "ptb64" => Format::Ptb64,
            _ => {
                return Err(format!(
                    "unknown format '{name}' (01, b8, r8, hits, dets, ptb64)"
                ));
            }
        })
    }
}

/// What the bits of a shot are, for the `dets` format: consecutive groups, each a
/// prefix letter and a count, e.g. `[('D', 24), ('L', 1)]`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Layout(pub Vec<(char, usize)>);

impl Layout {
    pub fn measurements(n: usize) -> Layout {
        Layout(vec![('M', n)])
    }
    pub fn detectors(num_detectors: usize, num_observables: usize) -> Layout {
        Layout(vec![('D', num_detectors), ('L', num_observables)])
    }
    pub fn bits(&self) -> usize {
        self.0.iter().fold(0, |n, g| n.saturating_add(g.1))
    }
    fn name(&self, mut bit: usize) -> (char, usize) {
        for &(c, n) in &self.0 {
            if bit < n {
                return (c, bit);
            }
            bit -= n;
        }
        panic!("bit {bit} past the layout");
    }
}

/// Writes shots in a format.
pub struct ShotWriter<W: Write> {
    format: Format,
    layout: Layout,
    out: W,
    /// ptb64: the packed shots of the current group of 64.
    group: Vec<u64>,
    /// Reused for the bytes of one shot.
    buf: Vec<u8>,
}

impl<W: Write> ShotWriter<W> {
    pub fn new(format: Format, layout: Layout, out: W) -> ShotWriter<W> {
        ShotWriter {
            format,
            layout,
            out,
            group: Vec::new(),
            buf: Vec::new(),
        }
    }

    /// Writes one shot; `bits.len()` must be the layout's bit count.
    pub fn write_shot(&mut self, bits: &[bool]) -> io::Result<()> {
        assert_eq!(bits.len(), self.layout.bits(), "shot length");
        let mut words = vec![0u64; bits.len().div_ceil(64)];
        for (i, &b) in bits.iter().enumerate() {
            words[i / 64] |= (b as u64) << (i % 64);
        }
        self.write_packed(&words)
    }

    /// Writes one shot given as packed bits: bit `i` of the shot is bit `i % 64` of
    /// `words[i / 64]`. Needs `ceil(bits / 64)` words; bits past the layout must be 0.
    pub fn write_packed(&mut self, words: &[u64]) -> io::Result<()> {
        let n = self.layout.bits();
        assert_eq!(words.len(), n.div_ceil(64), "shot length");
        let bit = |i: usize| words[i / 64] >> (i % 64) & 1 == 1;
        // The true bits, in order.
        let ones = || {
            words.iter().enumerate().flat_map(|(w, &word)| {
                let mut word = word;
                std::iter::from_fn(move || {
                    (word != 0).then(|| {
                        let b = word.trailing_zeros() as usize;
                        word &= word - 1;
                        w * 64 + b
                    })
                })
            })
        };
        let (out, buf) = (&mut self.out, &mut self.buf);
        buf.clear();
        match self.format {
            Format::Zero1 => {
                buf.extend((0..n).map(|i| b'0' + bit(i) as u8));
                buf.push(b'\n');
                out.write_all(buf)
            }
            Format::B8 => {
                buf.extend(words.iter().flat_map(|w| w.to_le_bytes()));
                out.write_all(&buf[..n.div_ceil(8)])
            }
            Format::R8 => {
                let mut previous = 0;
                for one in ones().chain(std::iter::once(n)) {
                    let mut run = one - previous;
                    while run >= 255 {
                        buf.push(255);
                        run -= 255;
                    }
                    buf.push(run as u8);
                    previous = one + 1;
                }
                out.write_all(buf)
            }
            Format::Hits => {
                let hits: Vec<String> = ones().map(|i| i.to_string()).collect();
                writeln!(out, "{}", hits.join(","))
            }
            Format::Dets => {
                let mut line = String::from("shot");
                for i in ones() {
                    let (c, k) = self.layout.name(i);
                    line.push_str(&format!(" {c}{k}"));
                }
                writeln!(out, "{line}")
            }
            Format::Ptb64 => {
                self.group.extend_from_slice(words);
                if self.group.len() == 64 * words.len() {
                    self.flush_group()?;
                }
                Ok(())
            }
        }
    }

    fn flush_group(&mut self) -> io::Result<()> {
        let n = self.layout.bits();
        let per = n.div_ceil(64);
        let mut bytes = Vec::with_capacity(per * 64 * 8);
        for block in 0..per {
            let mut a = [0u64; 64];
            for (s, w) in a.iter_mut().enumerate() {
                *w = self.group[s * per + block];
            }
            transpose64(&mut a);
            for w in &a[..(n - block * 64).min(64)] {
                bytes.extend_from_slice(&w.to_le_bytes());
            }
        }
        self.group.clear();
        self.out.write_all(&bytes)
    }

    /// Finishes the output (ptb64 needs a multiple of 64 shots) and returns the writer.
    pub fn finish(mut self) -> io::Result<W> {
        if !self.group.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the ptb64 format needs a multiple of 64 shots",
            ));
        }
        self.out.flush()?;
        Ok(self.out)
    }
}

/// Reads every shot of `data`; each shot has `layout.bits()` bits, a byte each in the
/// result. Fails if that would take more than [`limits::max_memory`](crate::limits::max_memory).
pub fn read_shots(format: Format, data: &[u8], layout: &Layout) -> Result<Vec<Vec<bool>>, String> {
    let n = layout.bits();
    let text = || std::str::from_utf8(data).map_err(|_| "the data is not text".to_string());
    // `hits` and `dets` lines can be far shorter than the shots they stand for.
    let num_shots = match format {
        Format::Zero1 | Format::Hits | Format::Dets => text()?.lines().count() as u128,
        // A shot takes at least one byte per 255 bits, and one.
        Format::R8 => data.len() as u128 / (n as u128 / 255 + 1),
        Format::B8 => data.len() as u128 / n.div_ceil(8).max(1) as u128,
        Format::Ptb64 => 64 * (data.len() as u128 / (n as u128 * 8).max(1)),
    };
    // Even with no shot, one must fit: `n` is then a size other code will use.
    check_memory(
        num_shots.max(1) * (n as u128 + std::mem::size_of::<Vec<bool>>() as u128),
        "reading the shots",
    )?;
    let mut shots = Vec::new();
    match format {
        Format::Zero1 => {
            for (k, line) in text()?.lines().enumerate() {
                if line.len() != n || line.bytes().any(|c| c != b'0' && c != b'1') {
                    return Err(format!("shot {k}: expected {n} '0'/'1' characters"));
                }
                shots.push(line.bytes().map(|c| c == b'1').collect());
            }
        }
        Format::B8 => {
            let per = n.div_ceil(8);
            if per == 0 || !data.len().is_multiple_of(per) {
                return Err(format!(
                    "b8 data of {} bytes is not a whole number of {per}-byte shots",
                    data.len()
                ));
            }
            for chunk in data.chunks(per) {
                shots.push((0..n).map(|i| chunk[i / 8] >> (i % 8) & 1 == 1).collect());
            }
        }
        Format::R8 => {
            let mut shot: Vec<bool> = Vec::new();
            for &byte in data {
                shot.extend(std::iter::repeat_n(false, byte as usize));
                if byte != 255 {
                    shot.push(true);
                }
                if shot.len() > n {
                    if shot.len() != n + 1 {
                        return Err(format!("r8 shot {} runs past its {n} bits", shots.len()));
                    }
                    shot.pop();
                    shots.push(std::mem::take(&mut shot));
                }
            }
            if !shot.is_empty() {
                return Err("r8 data ends in the middle of a shot".to_string());
            }
        }
        Format::Hits => {
            for (k, line) in text()?.lines().enumerate() {
                let mut shot = vec![false; n];
                for term in line.split(',').filter(|t| !t.is_empty()) {
                    let i: usize = term
                        .trim()
                        .parse()
                        .map_err(|_| format!("shot {k}: bad index '{term}'"))?;
                    if i >= n {
                        return Err(format!("shot {k}: index {i} out of range"));
                    }
                    shot[i] = true;
                }
                shots.push(shot);
            }
        }
        Format::Dets => {
            for (k, line) in text()?.lines().enumerate() {
                let mut words = line.split_whitespace();
                if words.next() != Some("shot") {
                    return Err(format!("line {}: expected 'shot'", k + 1));
                }
                let mut shot = vec![false; n];
                for w in words {
                    let mut rest = w.chars();
                    let c = rest.next().expect("words are not empty");
                    let idx: usize = rest
                        .as_str()
                        .parse()
                        .map_err(|_| format!("line {}: bad value '{w}'", k + 1))?;
                    let mut offset = 0;
                    let mut found = false;
                    for &(gc, gn) in &layout.0 {
                        if gc == c && idx < gn {
                            shot[offset + idx] = true;
                            found = true;
                            break;
                        }
                        offset += gn;
                    }
                    if !found {
                        return Err(format!("line {}: '{w}' is out of range", k + 1));
                    }
                }
                shots.push(shot);
            }
        }
        Format::Ptb64 => {
            let per = n * 8;
            if per == 0 || !data.len().is_multiple_of(per) {
                return Err(format!(
                    "ptb64 data of {} bytes is not a whole number of {per}-byte groups",
                    data.len()
                ));
            }
            for group in data.chunks(per) {
                let words: Vec<u64> = group
                    .chunks(8)
                    .map(|b| u64::from_le_bytes(b.try_into().unwrap()))
                    .collect();
                for s in 0..64 {
                    shots.push(words.iter().map(|w| w >> s & 1 == 1).collect());
                }
            }
        }
    }
    Ok(shots)
}

/// Transposes a 64x64 bit matrix in place: bit `j` of `a[i]` and bit `i` of `a[j]` swap.
pub fn transpose64(a: &mut [u64; 64]) {
    let (mut j, mut m) = (32, 0x0000_0000_FFFF_FFFFu64);
    while j != 0 {
        let mut k = 0;
        while k < 64 {
            for i in k..k + j {
                let t = ((a[i] >> j) ^ a[i + j]) & m;
                a[i] ^= t << j;
                a[i + j] ^= t;
            }
            k += 2 * j;
        }
        j >>= 1;
        m ^= m << j;
    }
}

/// Turns bit rows (row `r` holds bit `r` of every shot, one bit per shot, as the
/// samplers store them) into packed shots: shot `s` is
/// `out[s * per..(s + 1) * per]` with `per = ceil(rows.len() / 64)`.
pub fn rows_to_shots(rows: &[&[u64]], shots: usize) -> Vec<u64> {
    let per = rows.len().div_ceil(64);
    let mut out = vec![0u64; shots * per];
    for sb in 0..shots.div_ceil(64) {
        for rb in 0..per {
            let mut a = [0u64; 64];
            for (i, w) in a.iter_mut().enumerate() {
                if let Some(row) = rows.get(rb * 64 + i) {
                    *w = row[sb];
                }
            }
            transpose64(&mut a);
            for (j, &w) in a.iter().enumerate() {
                let s = sb * 64 + j;
                if s < shots {
                    out[s * per + rb] = w;
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transpose_and_rows_to_shots_match_bit_by_bit() {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut a = [0u64; 64];
        a.iter_mut().for_each(|w| *w = next());
        let b = a;
        transpose64(&mut a);
        for (i, &row) in a.iter().enumerate() {
            for (j, &col) in b.iter().enumerate() {
                assert_eq!(row >> j & 1, col >> i & 1);
            }
        }
        for (num_rows, shots) in [(1usize, 1usize), (70, 130), (64, 64), (129, 200), (5, 63)] {
            let words = shots.div_ceil(64);
            let tail = if shots % 64 == 0 {
                !0
            } else {
                (1u64 << (shots % 64)) - 1
            };
            let rows: Vec<Vec<u64>> = (0..num_rows)
                .map(|_| {
                    (0..words)
                        .map(|w| next() & if w + 1 == words { tail } else { !0 })
                        .collect()
                })
                .collect();
            let refs: Vec<&[u64]> = rows.iter().map(|r| r.as_slice()).collect();
            let packed = rows_to_shots(&refs, shots);
            let per = num_rows.div_ceil(64);
            for s in 0..shots {
                for r in 0..per * 64 {
                    let expected = r < num_rows && rows[r][s / 64] >> (s % 64) & 1 == 1;
                    assert_eq!(packed[s * per + r / 64] >> (r % 64) & 1 == 1, expected);
                }
            }
        }
    }
}
