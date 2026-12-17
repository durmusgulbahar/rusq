//! Result data formats against Stim: every format is written byte for byte as
//! `stim.write_shot_data_file` writes it, and read back to the same shots
//! (fixtures from tests/data/gen_formats_fixtures.py).

use rusq_stab::formats::{Format, Layout, ShotWriter, read_shots};
use serde::Deserialize;
use std::collections::HashMap;

#[derive(Deserialize)]
struct Case {
    m: usize,
    d: usize,
    o: usize,
    shots: Vec<String>,
    files: HashMap<String, String>,
}

fn base64(s: &str) -> Vec<u8> {
    let value = |c: u8| match c {
        b'A'..=b'Z' => c - b'A',
        b'a'..=b'z' => c - b'a' + 26,
        b'0'..=b'9' => c - b'0' + 52,
        b'+' => 62,
        b'/' => 63,
        _ => panic!("bad base64"),
    };
    let mut out = Vec::new();
    for chunk in s.trim_end_matches('=').as_bytes().chunks(4) {
        let v = chunk
            .iter()
            .enumerate()
            .fold(0u32, |v, (i, &c)| v | (value(c) as u32) << (18 - 6 * i));
        out.extend_from_slice(&v.to_be_bytes()[1..chunk.len()]);
    }
    out
}

fn layout(c: &Case) -> Layout {
    let mut groups = Vec::new();
    for (ch, n) in [('M', c.m), ('D', c.d), ('L', c.o)] {
        if n > 0 {
            groups.push((ch, n));
        }
    }
    Layout(groups)
}

#[test]
fn formats_match_stim_byte_for_byte() {
    let path = format!("{}/tests/data/formats.json", env!("CARGO_MANIFEST_DIR"));
    let cases: Vec<Case> = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let mut checked = 0;
    for c in &cases {
        let shots: Vec<Vec<bool>> = c
            .shots
            .iter()
            .map(|s| s.bytes().map(|b| b == b'1').collect())
            .collect();
        let layout = layout(c);
        for (name, file) in &c.files {
            let expected = base64(file);
            let format = Format::from_name(name).unwrap();
            let mut w = ShotWriter::new(format, layout.clone(), Vec::new());
            for s in &shots {
                w.write_shot(s).unwrap();
            }
            let got = w.finish().unwrap();
            assert!(
                got == expected,
                "{name} m={} d={} o={}: bytes differ",
                c.m,
                c.d,
                c.o
            );
            assert_eq!(
                read_shots(format, &expected, &layout).unwrap(),
                shots,
                "{name} m={} d={} o={}: read back differs",
                c.m,
                c.d,
                c.o
            );
            checked += 1;
        }
    }
    assert_eq!(checked, 36 * 6);
}

#[test]
fn bad_data_is_rejected() {
    let l = Layout::detectors(3, 1);
    for (format, data) in [
        (Format::Zero1, &b"0101\n011\n"[..]),
        (Format::Zero1, b"01x1\n"),
        (Format::B8, b"\x01\x02"), // one byte per shot is fine; check odd length below
        (Format::Hits, b"4\n"),
        (Format::Hits, b"a\n"),
        (Format::Dets, b"shot D3\n"),
        (Format::Dets, b"shot L1\n"),
        (Format::Dets, b"D0\n"),
        (Format::R8, b"\x05"),
        (Format::R8, b"\x01"),
        (Format::Ptb64, b"\x00\x00\x00"),
    ] {
        let r = read_shots(format, data, &l);
        if format == Format::B8 {
            assert_eq!(r.unwrap().len(), 2);
        } else {
            assert!(r.is_err(), "{format:?} {data:?} was accepted");
        }
    }
    assert!(read_shots(Format::B8, b"\x01\x02\x03", &Layout::detectors(9, 0)).is_err());
    let mut w = ShotWriter::new(Format::Ptb64, l, Vec::new());
    w.write_shot(&[true, false, false, true]).unwrap();
    assert!(w.finish().is_err(), "ptb64 needs a multiple of 64 shots");
    assert!(Format::from_name("csv").is_err());
}
