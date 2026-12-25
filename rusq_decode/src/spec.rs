//! Decoders by name, with options: `matching`, `bposd max_iter=30 osd_method=osd_cs`.

use crate::{
    BpMethod, BpOsd, BpOsdOptions, Decoder, Matching, OsdMethod, RelayBp, RelayOptions,
    StoppingCriterion, matching_from_dem, matching_from_dem_with_correlations,
};
use rusq_stab::{Circuit, Dem, DemOptions, detector_error_model};
use std::collections::BTreeMap;
use std::fmt;
use std::str::FromStr;

/// Any of the decoders of this crate.
// Cloned once per thread: the size of the variants does not matter.
#[allow(clippy::large_enum_variant)]
#[derive(Clone)]
pub enum AnyDecoder {
    Matching(Matching),
    BpOsd(BpOsd),
    Relay(RelayBp),
}

impl Decoder for AnyDecoder {
    fn decode(&mut self, events: &[usize]) -> Result<u64, String> {
        match self {
            AnyDecoder::Matching(d) => Decoder::decode(d, events),
            AnyDecoder::BpOsd(d) => d.decode(events),
            AnyDecoder::Relay(d) => d.decode(events),
        }
    }
}

/// The decoders and the options each one takes.
const DECODERS: &[(&str, &[&str])] = &[
    ("matching", &[]),
    ("matching_correlated", &[]),
    (
        "bposd",
        &["max_iter", "osd_method", "osd_order", "ms_scaling_factor"],
    ),
    (
        "relay",
        &[
            "pre_iter",
            "num_sets",
            "set_max_iter",
            "stop_nconv",
            "gamma0",
        ],
    ),
];

/// A decoder's name and options. Its text is the name, then `option=value` for each
/// option that is set, sorted.
///
/// ```
/// let spec: rusq_decode::DecoderSpec = "bposd osd_method=osd_cs max_iter=30".parse().unwrap();
/// assert_eq!(spec.to_string(), "bposd max_iter=30 osd_method=osd_cs");
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DecoderSpec {
    name: String,
    options: BTreeMap<String, String>,
}

impl DecoderSpec {
    pub fn new(name: &str, options: BTreeMap<String, String>) -> Result<DecoderSpec, String> {
        let Some((_, known)) = DECODERS.iter().find(|(n, _)| *n == name) else {
            let names: Vec<&str> = DECODERS.iter().map(|d| d.0).collect();
            return Err(format!("unknown decoder '{name}' ({})", names.join(", ")));
        };
        if let Some(o) = options.keys().find(|o| !known.contains(&o.as_str())) {
            return Err(format!("{o} does not apply to the decoder {name}"));
        }
        Ok(DecoderSpec {
            name: name.into(),
            options,
        })
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    /// Every option any decoder takes.
    pub fn option_names() -> impl Iterator<Item = &'static str> {
        DECODERS.iter().flat_map(|d| d.1.iter().copied())
    }

    /// Matching needs a model made with `decompose_errors`; BP works on the hyperedges.
    pub fn wants_decomposed(&self) -> bool {
        self.name.starts_with("matching")
    }

    fn option<T: FromStr>(&self, name: &str, default: T) -> Result<T, String> {
        match self.options.get(name) {
            Some(v) => v
                .parse()
                .map_err(|_| format!("{name}: '{v}' is not a valid value")),
            None => Ok(default),
        }
    }

    /// The decoder for a circuit's errors.
    pub fn for_circuit(&self, circuit: &Circuit) -> Result<AnyDecoder, String> {
        let opts = DemOptions {
            decompose_errors: self.wants_decomposed(),
            ..DemOptions::default()
        };
        self.for_dem(&detector_error_model(circuit, &opts)?)
    }

    pub fn for_dem(&self, dem: &Dem) -> Result<AnyDecoder, String> {
        Ok(match self.name.as_str() {
            "matching" | "matching_correlated" => {
                let mut m = if self.name == "matching" {
                    matching_from_dem(dem)?
                } else {
                    matching_from_dem_with_correlations(dem)?
                };
                m.prepare().map_err(|e| e.to_string())?;
                AnyDecoder::Matching(m)
            }
            "bposd" => {
                let d = BpOsdOptions::default();
                let osd_method = match self.options.get("osd_method").map(String::as_str) {
                    None | Some("osd0") => OsdMethod::Osd0,
                    Some("osd_cs") => OsdMethod::CombinationSweep,
                    Some("osd_e") => OsdMethod::Exhaustive,
                    Some(m) => {
                        return Err(format!("osd_method: unknown '{m}' (osd0, osd_cs, osd_e)"));
                    }
                };
                let opts = BpOsdOptions {
                    max_iter: self.option("max_iter", d.max_iter)?,
                    bp_method: BpMethod::MinimumSum,
                    ms_scaling_factor: self.option("ms_scaling_factor", d.ms_scaling_factor)?,
                    osd_method,
                    osd_order: self.option("osd_order", d.osd_order)?,
                    ..d
                };
                AnyDecoder::BpOsd(BpOsd::from_dem(dem, opts)?)
            }
            _ => {
                let d = RelayOptions::default();
                let opts = RelayOptions {
                    pre_iter: self.option("pre_iter", d.pre_iter)?,
                    num_sets: self.option("num_sets", d.num_sets)?,
                    set_max_iter: self.option("set_max_iter", d.set_max_iter)?,
                    stopping: StoppingCriterion::NConv(self.option("stop_nconv", 1)?),
                    gamma0: Some(self.option("gamma0", d.gamma0.unwrap_or(0.1))?),
                    ..d
                };
                AnyDecoder::Relay(RelayBp::from_dem(dem, opts)?)
            }
        })
    }
}

impl fmt::Display for DecoderSpec {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.name)?;
        self.options
            .iter()
            .try_for_each(|(k, v)| write!(f, " {k}={v}"))
    }
}

impl FromStr for DecoderSpec {
    type Err = String;

    fn from_str(text: &str) -> Result<DecoderSpec, String> {
        let mut words = text.split_whitespace();
        let name = words.next().ok_or("a decoder needs a name")?;
        let mut options = BTreeMap::new();
        for w in words {
            let (k, v) = w
                .split_once('=')
                .ok_or_else(|| format!("decoder '{text}': expected option=value, got '{w}'"))?;
            if options.insert(k.to_string(), v.to_string()).is_some() {
                return Err(format!("decoder '{text}': {k} is given twice"));
            }
        }
        DecoderSpec::new(name, options)
    }
}
