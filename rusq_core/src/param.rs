//! Angles of gates: numbers, named parameters, and sums of them.

use crate::RusqError;
use std::collections::HashMap;
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

/// A named symbolic parameter for use in rotation gates.
///
/// ```
/// use rusq_core::{Parameter, ParameterExpr};
///
/// let theta = Parameter::new("theta");
/// let angle: ParameterExpr = theta * 2.0 + 0.5;
/// assert_eq!(angle.to_string(), "2.0*theta + 0.5");
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Parameter {
    pub name: String,
}

impl Parameter {
    pub fn new(name: &str) -> Self {
        Self {
            name: name.to_string(),
        }
    }
}

impl fmt::Display for Parameter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.name)
    }
}

/// An angle in radians: a number, a parameter, or a sum of multiples of parameters.
#[derive(Debug, Clone, PartialEq)]
pub enum ParameterExpr {
    Literal(f64),
    Param(Parameter),
    /// Factors and parameters, and a constant. Made by arithmetic, which keeps it in the
    /// simplest form: each parameter once, no factor 0, and not a `Literal` or `Param`.
    Sum(Vec<(f64, Parameter)>, f64),
}

impl ParameterExpr {
    /// The number. An error if a parameter is not bound yet.
    pub fn value(&self) -> Result<f64, RusqError> {
        match self {
            ParameterExpr::Literal(v) => Ok(*v),
            ParameterExpr::Param(p) => Err(RusqError::UnboundParameter(p.name.clone())),
            ParameterExpr::Sum(terms, constant) => match terms.first() {
                Some((_, p)) => Err(RusqError::UnboundParameter(p.name.clone())),
                None => Ok(*constant),
            },
        }
    }

    /// The number. Panics if a parameter is not bound yet; see [`ParameterExpr::value`].
    pub fn to_f64(&self) -> f64 {
        self.value().unwrap_or_else(|e| panic!("{e}"))
    }

    /// The parameters in it.
    pub fn parameters(&self) -> Vec<&Parameter> {
        match self {
            ParameterExpr::Literal(_) => vec![],
            ParameterExpr::Param(p) => vec![p],
            ParameterExpr::Sum(terms, _) => terms.iter().map(|(_, p)| p).collect(),
        }
    }

    pub(crate) fn substitute(&self, map: &HashMap<&str, f64>) -> Result<Self, RusqError> {
        let (terms, mut sum) = self.clone().into_terms();
        for (factor, p) in terms {
            let value = map.get(p.name.as_str());
            let value = value.ok_or(RusqError::UnboundParameter(p.name))?;
            sum += factor * value;
        }
        Ok(ParameterExpr::Literal(sum))
    }

    fn into_terms(self) -> (Vec<(f64, Parameter)>, f64) {
        match self {
            ParameterExpr::Literal(v) => (vec![], v),
            ParameterExpr::Param(p) => (vec![(1.0, p)], 0.0),
            ParameterExpr::Sum(terms, constant) => (terms, constant),
        }
    }

    /// Each parameter may be in only one of the terms.
    fn from_terms(mut terms: Vec<(f64, Parameter)>, constant: f64) -> Self {
        terms.retain(|(f, _)| *f != 0.0);
        match terms.as_slice() {
            [] => ParameterExpr::Literal(constant),
            [(1.0, p)] if constant == 0.0 => ParameterExpr::Param(p.clone()),
            _ => ParameterExpr::Sum(terms, constant),
        }
    }
}

impl fmt::Display for ParameterExpr {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ParameterExpr::Literal(v) => write!(f, "{v:?}"),
            ParameterExpr::Param(p) => write!(f, "{p}"),
            ParameterExpr::Sum(terms, constant) => {
                for (k, (factor, p)) in terms.iter().enumerate() {
                    let plus = if k > 0 { " + " } else { "" };
                    match factor {
                        1.0 => write!(f, "{plus}{p}")?,
                        _ => write!(f, "{plus}{factor:?}*{p}")?,
                    }
                }
                match constant {
                    0.0 => Ok(()),
                    c => write!(f, " + {c:?}"),
                }
            }
        }
    }
}

/// Conversion trait so both `f64` and `Parameter` can be passed to rotation methods.
pub trait IntoParamExpr {
    fn into_param_expr(self) -> ParameterExpr;
}

impl IntoParamExpr for f64 {
    fn into_param_expr(self) -> ParameterExpr {
        ParameterExpr::Literal(self)
    }
}

impl IntoParamExpr for Parameter {
    fn into_param_expr(self) -> ParameterExpr {
        ParameterExpr::Param(self)
    }
}

impl IntoParamExpr for ParameterExpr {
    fn into_param_expr(self) -> ParameterExpr {
        self
    }
}

macro_rules! arithmetic {
    ($($t:ty),*) => {$(
        impl Mul<f64> for $t {
            type Output = ParameterExpr;
            fn mul(self, by: f64) -> ParameterExpr {
                let (mut terms, constant) = self.into_param_expr().into_terms();
                terms.iter_mut().for_each(|(f, _)| *f *= by);
                ParameterExpr::from_terms(terms, constant * by)
            }
        }
        impl Div<f64> for $t {
            type Output = ParameterExpr;
            fn div(self, by: f64) -> ParameterExpr {
                let (mut terms, constant) = self.into_param_expr().into_terms();
                terms.iter_mut().for_each(|(f, _)| *f /= by);
                ParameterExpr::from_terms(terms, constant / by)
            }
        }
        impl Neg for $t {
            type Output = ParameterExpr;
            fn neg(self) -> ParameterExpr {
                self * -1.0
            }
        }
        impl<T: IntoParamExpr> Add<T> for $t {
            type Output = ParameterExpr;
            fn add(self, other: T) -> ParameterExpr {
                let (mut terms, a) = self.into_param_expr().into_terms();
                let (more, b) = other.into_param_expr().into_terms();
                for (factor, p) in more {
                    match terms.iter_mut().find(|(_, q)| *q == p) {
                        Some((f, _)) => *f += factor,
                        None => terms.push((factor, p)),
                    }
                }
                ParameterExpr::from_terms(terms, a + b)
            }
        }
        impl<T: IntoParamExpr> Sub<T> for $t {
            type Output = ParameterExpr;
            fn sub(self, other: T) -> ParameterExpr {
                self + -other.into_param_expr()
            }
        }
    )*};
}
arithmetic!(Parameter, ParameterExpr);
