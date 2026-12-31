//! # astro_calc_core
//!
//! Pure-Rust ephemeris core, built from published standards and JPL data files.
//!
//! **Cleanroom rule:** this is an independent implementation. Nothing in this crate may be
//! derived from the source code of any other ephemeris library. Sources are public
//! specifications only (NAIF SPK documentation, IAU SOFA/ERFA documentation, the Explanatory
//! Supplement, IERS conventions) and published results used as a behavioural reference.
//! Cite the reference in each algorithm's doc comment.
//!
//! Design rules:
//! * All times are Julian Days as `f64`, typed as [`JdUt`] or [`JdTt`].
//! * No global mutable state: every option is passed per call, so any number of threads can
//!   calculate at once.
//! * Synchronous and CPU-bound. Callable from async code: short calls inline, bulk calls via
//!   `spawn_blocking` (optional `tokio` wrappers to follow behind a feature flag).
//! * Builds for WebAssembly: turn off the default `mmap` feature and load data with
//!   [`Ephemeris::from_bytes`].

#[cfg(feature = "analytic")]
pub mod analytic;
pub mod aspects;
pub mod ayanamsha;
pub mod body;
pub mod bulk;
pub mod derived;
pub mod eclipse;
pub mod error;
pub mod events;
pub mod geo;
pub mod houses;
pub mod hypothetical;
pub mod indian_time;
pub mod ingress;
pub mod math;
pub mod models;
pub mod nakshatra;
pub mod paired;
pub mod pheno;
pub mod position;
pub mod rise_set;
pub mod solar_time;
pub mod spk;
mod star_table;
pub mod stars;
pub mod station_table;
pub mod time;
pub mod transposed;

pub use aspects::{
    AspectOrb, AspectPeriod, AspectResult, BodyAspect, ChartKind, ChartSubject, ProgressionOptions, TROPICAL_YEAR, YearLength, aspect_orb,
    aspect_orbs, aspects_between, best_aspect, harmonic_longitude, harmonic_ring, match_aspects, separation,
};
pub use aspect360::Ring360;
pub use ayanamsha::{Ayanamsha, to_sidereal};
pub use bulk::{AspectCriteria, AspectHit, AspectMatch, AspectMatches, BulkCharts, ChartInput, ChartOptions, KeyedChart, KeyedError};
pub use body::{Body, BodyKind, Catalog, SourceTag, parse_body_list, parse_body_list_for};
pub use derived::{Angle, Derived, DerivedId, DerivedRegistry, Ref};
pub use eclipse::{
    Contacts, Eclipse, EclipseChoice, EclipseSearch, GeoPoint, LocalLunarEclipse, LocalMoment, LocalSolarEclipse, LunarEclipse, LunarEclipseType, SolarEclipse,
    SolarEclipseType, SolarTransit, TransitSearch,
};
pub use error::{BodyParseError, CalcError, DerivedError, EphemError, GeoError, TimeError};
pub use events::{JdSpeed, Karana, KaranaEvent, KaranaName, MoonPhase, MoonPhaseEvent, Paksha, Station, StationKind, StationSet, Tithi, TithiEvent, Yoga, YogaEvent};
pub use geo::GeoPos;
pub use hypothetical::{Equinox, OrbitalElements};
pub use houses::{Angles, GauquelinSectors, HouseSystem, Houses, angles, ascendant, gauquelin_sectors, house_sets, houses};
pub use indian_time::{IndianDay, SolarDayKind};
pub use ingress::{LongitudeCrossing, LongitudeStay};
pub use delta_t::{DeltaT, DeltaTBasis};
pub use models::DeltaTModel;
pub use nakshatra::{Nakshatra, NakshatraCrossing, NakshatraPosition, NakshatraScheme, NakshatraStay};
pub use paired::PairedMidpoint;
pub use pheno::{Phenomena, TiltReference, hg_magnitude, hg_parameters};
pub use position::{BodyJdPos, BodyLng, BodyPos, BodyPosEqu, BodyPosExt, BodyPosHor, BodyPosSet, BodyPosition, CoordSystem, Perspective};
pub use rise_set::{DayTransits, DiscAlignment, Horizon, Refraction, RiseSetOptions, TransitEvent, local_day_start};
pub use solar_time::SunMoonTransits;
pub use spk::{Calc, CalcEngine, DateRange, EphemFile, Ephemeris, scan_dir};
pub use stars::{Star, named_stars, star_by_hip, star_by_name};
pub use station_table::StationTable;
pub use time::{FromIsoString, J2000, JdTt, JdUt};
pub use transposed::{TransposedTransits, transposed_point_transit_days, transposed_point_transits, transposed_position};

#[cfg(test)]
mod tests;
