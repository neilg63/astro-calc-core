//! Time by the real Sun: solar noon, apparent solar time and the equation of time, and a
//! day's transits of the Sun and Moon together.
//!
//! Local mean time, a place's longitude at four minutes a degree, is the time a perfectly
//! regular sun would keep. The real Sun runs up to a quarter of an hour ahead of it or behind
//! through the year, because the Earth's orbit is an ellipse and the ecliptic is tilted to
//! the equator. That difference is the equation of time.

use std::f64::consts::{PI, TAU};

use crate::body::Body;
use crate::error::CalcError;
use crate::geo::GeoPos;
use crate::position::{Frame, Perspective};
use crate::rise_set::{DayTransits, RiseSetOptions, local_day_start};
use crate::spk::{Calc, Ephemeris};
use crate::time::JdUt;

/// An angle brought into −π up to π.
fn half_turn(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

/// Rise, set and meridian transits of the Sun and of the Moon for one local day.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct SunMoonTransits {
    pub sun: DayTransits,
    pub moon: DayTransits,
}

impl SunMoonTransits {
    /// Start of the local day (local mean midnight) that both were searched from.
    pub fn day_start(&self) -> JdUt {
        self.sun.day_start
    }

    /// Solar noon: the Sun's upper meridian transit.
    pub fn solar_noon(&self) -> Option<JdUt> {
        self.sun.mc
    }

    /// Whether the Sun is above the horizon at `jd`: after its rising and before its setting,
    /// or all day where it does not set.
    pub fn is_day_time(&self, jd: impl Into<JdUt>) -> bool {
        let jd = jd.into().value();
        match (self.sun.rise, self.sun.set) {
            (Some(rise), Some(set)) if rise.value() <= set.value() => jd >= rise.value() && jd < set.value(),
            // The day began with the Sun up: it sets, then rises again.
            (Some(rise), Some(set)) => jd < set.value() || jd >= rise.value(),
            _ => self.sun.max_alt.is_some_and(|alt| alt > 0.0) && self.sun.min_alt.is_some_and(|alt| alt > 0.0),
        }
    }
}

impl Ephemeris {
    /// The Sun's hour angle (radians, 0 at the upper meridian, from −π up to π) at a place.
    fn sun_hour_angle(&self, jd: f64, geo: &GeoPos, perspective: Perspective) -> Result<Calc<f64>, CalcError> {
        let frame = Frame::new(self, jd, geo, perspective)?;
        Ok(Calc::new(frame.engine, half_turn(frame.alt_ha_dist(self, Body::Sun, false)?.1)))
    }

    /// The moment nearest `estimate` at which the Sun crosses the meridian: the upper one,
    /// or with `lower` the one beneath the Earth.
    fn sun_crossing_near(&self, estimate: f64, geo: &GeoPos, lower: bool) -> Result<Calc<JdUt>, CalcError> {
        // Each step moves by the time the Sun's hour angle is out. The Sun goes round in
        // very nearly a day, so three steps bring it within a millisecond.
        let (mut at, mut engine) = (estimate, self.engine_used(estimate));
        for _ in 0..4 {
            let hour_angle = self.sun_hour_angle(at, geo, Perspective::Topocentric)?;
            engine = hour_angle.engine;
            at -= if lower { half_turn(hour_angle.value - PI) } else { hour_angle.value } / TAU;
        }
        Ok(Calc::new(engine, JdUt(at)))
    }

    /// The crossing at or before `jd`, or with `after` the first one later than `jd`.
    fn sun_crossing_from(&self, jd: f64, geo: &GeoPos, lower: bool, after: bool) -> Result<Calc<JdUt>, CalcError> {
        let nearest = self.sun_crossing_near(jd, geo, lower)?;
        match (after, nearest.value.value() > jd) {
            (false, false) | (true, true) => Ok(nearest),
            (false, true) => self.sun_crossing_near(nearest.value.value() - 1.0, geo, lower),
            (true, false) => self.sun_crossing_near(nearest.value.value() + 1.0, geo, lower),
        }
    }

    /// Solar noon of the local day containing `jd`: the moment the Sun crosses the upper
    /// meridian, where it stands highest, whether or not that is above the horizon. The day
    /// is the local mean day, midnight to midnight.
    ///
    /// Only the longitude decides it, to within a second. Through the year it moves between
    /// about 16 minutes before and 14 minutes after 12:00 local mean time.
    pub fn solar_noon(&self, jd: impl Into<JdUt>, geo: GeoPos) -> Result<Calc<JdUt>, CalcError> {
        self.sun_crossing_near(local_day_start(jd.into().value(), geo.lng) + 0.5, &geo, false)
    }

    /// Solar midnight at the start of the local day containing `jd`: the moment the Sun
    /// crosses the lower meridian, within a quarter of an hour of local mean midnight.
    pub fn solar_midnight(&self, jd: impl Into<JdUt>, geo: GeoPos) -> Result<Calc<JdUt>, CalcError> {
        self.sun_crossing_near(local_day_start(jd.into().value(), geo.lng), &geo, true)
    }

    /// The last solar noon at or before `jd`. It stays the same from one solar noon until
    /// the next, which makes it a steady moment to count a day's series from.
    pub fn last_solar_noon(&self, jd: impl Into<JdUt>, geo: GeoPos) -> Result<Calc<JdUt>, CalcError> {
        self.sun_crossing_from(jd.into().value(), &geo, false, false)
    }

    /// The first solar noon after `jd`.
    pub fn next_solar_noon(&self, jd: impl Into<JdUt>, geo: GeoPos) -> Result<Calc<JdUt>, CalcError> {
        self.sun_crossing_from(jd.into().value(), &geo, false, true)
    }

    /// The last solar midnight at or before `jd`: the start of the true solar day.
    pub fn last_solar_midnight(&self, jd: impl Into<JdUt>, geo: GeoPos) -> Result<Calc<JdUt>, CalcError> {
        self.sun_crossing_from(jd.into().value(), &geo, true, false)
    }

    /// The first solar midnight after `jd`.
    pub fn next_solar_midnight(&self, jd: impl Into<JdUt>, geo: GeoPos) -> Result<Calc<JdUt>, CalcError> {
        self.sun_crossing_from(jd.into().value(), &geo, true, true)
    }

    /// The equation of time at `jd`, in minutes: apparent solar time less mean solar time.
    /// Positive when the real Sun is ahead of the mean sun, so that solar noon comes before
    /// 12:00 local mean time (early November, about +16); negative when it is behind
    /// (mid-February, about −14).
    pub fn equation_of_time(&self, jd: impl Into<JdUt>) -> Result<Calc<f64>, CalcError> {
        let jd = jd.into().value();
        // At Greenwich the mean sun's hour angle is Universal Time less twelve hours.
        let mean = ((jd + 0.5).rem_euclid(1.0) - 0.5) * TAU;
        let apparent = self.sun_hour_angle(jd, &GeoPos::default(), Perspective::Geocentric)?;
        Ok(apparent.map(|hour_angle| half_turn(hour_angle - mean) / TAU * 1_440.0))
    }

    /// Apparent solar time at a place: hours since the Sun crossed the lower meridian, from
    /// 0 up to 24, with 12 at solar noon. It is what a sundial shows.
    pub fn apparent_solar_time(&self, jd: impl Into<JdUt>, geo: GeoPos) -> Result<Calc<f64>, CalcError> {
        let hour_angle = self.sun_hour_angle(jd.into().value(), &geo, Perspective::Topocentric)?;
        Ok(hour_angle.map(|hour_angle| (hour_angle / TAU * 24.0 + 12.0).rem_euclid(24.0)))
    }

    /// Rise, set and transits of the Sun and of the Moon for the local day containing `jd`
    /// (see [`DayTransits`]). With the `parallel` feature the two are found at the same time.
    pub fn sun_moon_transits(&self, jd: impl Into<JdUt>, geo: GeoPos, opts: RiseSetOptions) -> Result<SunMoonTransits, CalcError> {
        let jd = jd.into();
        #[cfg(feature = "parallel")]
        let (sun, moon) = rayon::join(|| self.day_transits(Body::Sun, jd, geo, opts), || self.day_transits(Body::Moon, jd, geo, opts));
        #[cfg(not(feature = "parallel"))]
        let (sun, moon) = (self.day_transits(Body::Sun, jd, geo, opts), self.day_transits(Body::Moon, jd, geo, opts));
        Ok(SunMoonTransits { sun: sun?, moon: moon? })
    }
}
