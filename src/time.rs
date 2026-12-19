//! Julian Day time types.
//!
//! Internally the crate works only with Julian Days as `f64`. Two newtypes keep the time
//! scales apart at zero runtime cost:
//!
//! * [`JdUt`]: Universal Time. Every public calculation method takes this. It is the type of
//!   `julian_day_converter`, with its conversions to and from Unix time, ISO strings and
//!   chrono; [`FromIsoString`] adds the reading of a date-time written as text.
//! * [`JdTt`]: Terrestrial Time, the uniform scale of the ephemerides. It is the type of the
//!   `delta-t` crate, reached from a [`JdUt`] by adding ΔT: [`JdTt::from_ut`], or
//!   [`JdTt::from_ut_with`] and a [`crate::DeltaTModel`].
//!
//! Calendar conversion happens only at the edges, at millisecond precision.

pub use delta_t::{J2000, JdTt};
pub use julian_day_converter::JdUt;

use crate::error::TimeError;

/// Reading a moment written as text. In scope, it gives `JdUt::from_iso(text)`.
pub trait FromIsoString: Sized {
    /// Parses an ISO-8601-like UTC date-time, completing partial input
    /// (`1990-08-23T12` → `1990-08-23T12:00:00`, `2024-01` → `2024-01-01T00:00:00`).
    /// A plain number is taken as a Julian Day. Intended for client-facing wrappers: convert
    /// once here, then pass the `JdUt` to the core methods.
    fn from_iso(text: &str) -> Result<Self, TimeError>;
}

impl FromIsoString for JdUt {
    fn from_iso(text: &str) -> Result<Self, TimeError> {
        let text = text.trim();
        if let Ok(jd) = text.parse::<f64>() {
            // bare years such as "2024" are dates, not Julian Days
            if jd.is_finite() && (text.contains('.') || jd.abs() >= 10_000.0) {
                return Ok(JdUt(jd));
            }
        }
        fuzzy_datetime::iso_fuzzy_string_to_datetime(text)
            .map(|dt| Self::from_naive(&dt))
            .map_err(|_| TimeError::Parse(text.to_string()))
    }
}
