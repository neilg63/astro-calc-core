//! Ingresses: the moments a body crosses from one equal division of the zodiac into the
//! next — a sign (30°), a nakshatra (13°20′), a pada (3°20′) or any other span that divides
//! the circle — on the tropical zodiac or a sidereal one.
//!
//! Unlike the Moon − Sun elongation behind the tithis, one body's longitude need not keep
//! growing: a planet may enter a division, turn retrograde and leave by the way it came. The
//! search therefore walks along the body's path in steps too short to reach a boundary, and
//! closes in once a step lands in another division.
//!
//! The divisions need not be equal. Given a list of boundary longitudes instead of a span,
//! the same search times a body's passage between unequal divisions, such as the 28
//! nakshatras with Abhijit, or its arrival at one chosen degree.

use crate::ayanamsha::Ayanamsha;
use crate::body::Body;
use crate::error::CalcError;
use crate::geo::GeoPos;
use crate::position::{CoordSystem, Perspective};
use crate::spk::{CalcEngine, Ephemeris};
use crate::time::JdUt;

/// A body's passage from one division of the zodiac into a neighbouring one.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct LongitudeCrossing {
    pub jd: JdUt,
    /// The division entered, counted from 0 at 0° of the zodiac.
    pub into: u32,
    /// The longitude of the boundary crossed, in degrees.
    pub lng: f64,
    /// Whether the body was moving forwards through the zodiac. A retrograde body enters a
    /// division at its end.
    pub direct: bool,
    /// The engine that produced the time.
    #[cfg_attr(feature = "serde", serde(default))]
    pub engine: CalcEngine,
}

/// A body's stay in the division of the zodiac it is in at some moment.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct LongitudeStay {
    /// The division, counted from 0 at 0° of the zodiac.
    pub division: u32,
    /// How the body last came into it. `None` if that is further back than the search went.
    pub entered: Option<LongitudeCrossing>,
    /// How it next leaves; `into` is the division it moves on to. `None` if that is further
    /// ahead than the search went.
    pub left: Option<LongitudeCrossing>,
}

/// The shortest step of the walk, in days: under ten seconds.
const MIN_STEP: f64 = 1e-4;
/// How closely a crossing is timed, in days: about a millisecond.
const TIME_TOLERANCE: f64 = 1e-8;

/// An upper bound on how fast a body's geocentric speed in longitude can change, in degrees
/// per day per day. Generous: it only shortens the steps taken where a body is slow.
fn max_acceleration(body: Body) -> f64 {
    match body {
        Body::Jupiter | Body::Saturn | Body::Uranus | Body::Neptune | Body::Pluto => 0.01,
        Body::Sun | Body::Venus | Body::Mars => 0.06,
        Body::Mercury => 0.25,
        // The Moon, its nodes and apogees, the small bodies and anything unknown.
        _ => 1.0,
    }
}

/// Divisions of the circle: equal ones made by a span in degrees, or unequal ones that
/// begin at given longitudes.
#[derive(Clone)]
enum Divisions {
    Equal { span: f64, count: u32 },
    /// Where each division begins, ascending within 0–360°. The last runs on past 360° to
    /// the first. Always two or more.
    Bounded(Vec<f64>),
}

/// Longitudes brought within 0–360°, in order, without repeats.
fn ordered_boundaries(boundaries: &[f64]) -> Vec<f64> {
    let mut bounds: Vec<f64> = boundaries.iter().filter(|b| b.is_finite()).map(|b| b.rem_euclid(360.0)).collect();
    bounds.sort_by(f64::total_cmp);
    bounds.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    // 359.9999999999° and 0° are one boundary.
    if bounds.len() > 1 && bounds[0] + 360.0 - bounds[bounds.len() - 1] < 1e-9 {
        bounds.pop();
    }
    bounds
}

impl Divisions {
    fn equal(span: f64) -> Self {
        Self::Equal { span, count: ((360.0 / span).round() as u32).max(1) }
    }

    /// The divisions that begin at these longitudes; `None` unless there are two or more.
    fn bounded(boundaries: &[f64]) -> Option<Self> {
        let bounds = ordered_boundaries(boundaries);
        (bounds.len() > 1).then_some(Self::Bounded(bounds))
    }

    fn count(&self) -> u32 {
        match self {
            Self::Equal { count, .. } => *count,
            Self::Bounded(bounds) => bounds.len() as u32,
        }
    }

    /// The longitude at which a division begins.
    fn start(&self, division: u32) -> f64 {
        match self {
            Self::Equal { span, .. } => division as f64 * span,
            Self::Bounded(bounds) => bounds[division as usize % bounds.len()],
        }
    }

    /// The extent of a division in degrees.
    fn width(&self, division: u32) -> f64 {
        match self {
            Self::Equal { span, .. } => *span,
            Self::Bounded(_) => {
                let width = (self.start((division + 1) % self.count()) - self.start(division)).rem_euclid(360.0);
                if width == 0.0 { 360.0 } else { width }
            }
        }
    }

    fn of(&self, lng: f64) -> u32 {
        let lng = lng.rem_euclid(360.0);
        match self {
            Self::Equal { span, count } => ((lng / span) as u32).min(count - 1),
            // Before the first boundary a longitude is in the last division, which wraps.
            Self::Bounded(bounds) => match bounds.partition_point(|&b| b <= lng) {
                0 => bounds.len() as u32 - 1,
                n => n as u32 - 1,
            },
        }
    }

    /// Degrees from a longitude to the nearer boundary of a division it lies in.
    fn room(&self, lng: f64, division: u32) -> f64 {
        let width = self.width(division);
        let within = (lng.rem_euclid(360.0) - self.start(division)).rem_euclid(360.0);
        within.min(width - within).max(0.0)
    }
}

impl Ephemeris {
    /// Geocentric longitude on the zodiac asked for, and its speed. The speed is the tropical
    /// one: an ayanamsha drifts by under 0.00004° a day, which no step taken here notices.
    fn zodiac_lng_speed(&self, body: Body, t: f64, ayanamsha: Option<Ayanamsha>) -> Result<(f64, f64), CalcError> {
        let p = self.calc_position(body, t, GeoPos::default(), CoordSystem::Ecliptic, Perspective::Geocentric)?;
        let offset = match ayanamsha {
            Some(aya) => self.ayanamsha(t, aya)?,
            None => 0.0,
        };
        Ok(((p.lng - offset).rem_euclid(360.0), p.lng_speed))
    }

    /// Walks from `start` forwards (`forwards`) or backwards in time until the body is in
    /// another division, for at most `max_days`, and times the crossing. `None` if the body
    /// stays put that long, or the ephemeris ends first.
    fn longitude_crossing_from(
        &self,
        body: Body,
        start: f64,
        forwards: bool,
        divisions: &Divisions,
        ayanamsha: Option<Ayanamsha>,
        max_days: f64,
    ) -> Result<Option<LongitudeCrossing>, CalcError> {
        let dir = if forwards { 1.0 } else { -1.0 };
        let accel = max_acceleration(body);
        let (mut lng, mut speed) = self.zodiac_lng_speed(body, start, ayanamsha)?;
        let home = divisions.of(lng);
        let mut t = start;
        loop {
            // Neither the present speed nor the greatest change in it can carry the body more
            // than half the way to a boundary each, so a step never passes over a division.
            let room = divisions.room(lng, home);
            let step = (0.5 * room / speed.abs()).min((room / accel).sqrt()).max(MIN_STEP);
            let next = t + dir * step;
            if (next - start).abs() > max_days {
                return Ok(None);
            }
            let (next_lng, next_speed) = match self.zodiac_lng_speed(body, next, ayanamsha) {
                Err(e) if e.is_out_of_range() => return Ok(None),
                found => found?,
            };
            if divisions.of(next_lng) != home {
                // `inside` is in the home division and `outside` is not: halve the gap.
                let (mut inside, mut outside) = (t, next);
                while (outside - inside).abs() > TIME_TOLERANCE {
                    let mid = 0.5 * (inside + outside);
                    if divisions.of(self.zodiac_lng_speed(body, mid, ayanamsha)?.0) == home {
                        inside = mid;
                    } else {
                        outside = mid;
                    }
                }
                // The crossing is the first moment in the division entered: the far side of
                // the gap going forwards, the near side going back.
                let jd = if forwards { outside } else { inside };
                let (lng, speed) = self.zodiac_lng_speed(body, jd, ayanamsha)?;
                let into = divisions.of(lng);
                let direct = speed >= 0.0;
                let boundary = if direct { into } else { (into + 1) % divisions.count() };
                return Ok(Some(LongitudeCrossing { jd: JdUt(jd), into, lng: divisions.start(boundary), direct, engine: self.engine_used(jd) }));
            }
            (t, lng, speed) = (next, next_lng, next_speed);
        }
    }

    fn stay_in(&self, body: Body, jd: f64, divisions: &Divisions, ayanamsha: Option<Ayanamsha>, max_days: f64) -> Result<LongitudeStay, CalcError> {
        Ok(LongitudeStay {
            division: divisions.of(self.zodiac_lng_speed(body, jd, ayanamsha)?.0),
            entered: self.longitude_crossing_from(body, jd, false, divisions, ayanamsha, max_days)?,
            left: self.longitude_crossing_from(body, jd, true, divisions, ayanamsha, max_days)?,
        })
    }

    /// Crossings after `start`, in order: at most `count` of them, none more than `max_days` on.
    fn crossings_after(
        &self,
        body: Body,
        start: f64,
        count: usize,
        divisions: &Divisions,
        ayanamsha: Option<Ayanamsha>,
        max_days: f64,
    ) -> Result<Vec<LongitudeCrossing>, CalcError> {
        let mut t = start;
        let mut out = Vec::new();
        while out.len() < count {
            let Some(crossing) = self.longitude_crossing_from(body, t, true, divisions, ayanamsha, max_days - (t - start))? else { break };
            t = crossing.jd.value();
            out.push(crossing);
        }
        Ok(out)
    }

    /// The stay of a body in the division of the zodiac it is in at `jd`: when it last came
    /// in and when it next leaves, each looked for over at most `max_days`.
    ///
    /// `span` is the size of a division in degrees and must divide 360: 30 for the signs,
    /// 360/27 for the nakshatras. With an ayanamsha the zodiac is sidereal. Geocentric.
    ///
    /// A body that turns retrograde may leave by the boundary it came in at; see
    /// [`LongitudeCrossing::direct`].
    pub fn longitude_stay(&self, body: Body, jd: impl Into<JdUt>, span: f64, ayanamsha: Option<Ayanamsha>, max_days: f64) -> Result<LongitudeStay, CalcError> {
        self.stay_in(body, jd.into().value(), &Divisions::equal(span), ayanamsha, max_days)
    }

    /// The first time after `jd` that a body moves into another division of the zodiac, if
    /// it does within `max_days`. See [`longitude_stay`](Self::longitude_stay) for `span`.
    pub fn next_longitude_crossing(
        &self,
        body: Body,
        jd: impl Into<JdUt>,
        span: f64,
        ayanamsha: Option<Ayanamsha>,
        max_days: f64,
    ) -> Result<Option<LongitudeCrossing>, CalcError> {
        self.longitude_crossing_from(body, jd.into().value(), true, &Divisions::equal(span), ayanamsha, max_days)
    }

    /// The next `count` moves of a body into another division of the zodiac after `jd`, in
    /// order: with a span of 360/27 and the Moon, the beginnings of its next `count`
    /// nakshatras. Fewer are returned if the rest lie more than `max_days` after `jd`, or
    /// beyond the end of the ephemeris. A retrograde body's re-entries count among them.
    /// See [`longitude_stay`](Self::longitude_stay) for `span`.
    pub fn next_longitude_crossings(
        &self,
        body: Body,
        jd: impl Into<JdUt>,
        count: usize,
        span: f64,
        ayanamsha: Option<Ayanamsha>,
        max_days: f64,
    ) -> Result<Vec<LongitudeCrossing>, CalcError> {
        self.crossings_after(body, jd.into().value(), count, &Divisions::equal(span), ayanamsha, max_days)
    }

    /// Every move of a body into another division of the zodiac between two times, in order:
    /// with a span of 360/27 and the Moon, the beginnings of its nakshatras. A retrograde
    /// body's re-entries are among them. See [`longitude_stay`](Self::longitude_stay) for `span`.
    pub fn longitude_crossings(
        &self,
        body: Body,
        from: impl Into<JdUt>,
        to: impl Into<JdUt>,
        span: f64,
        ayanamsha: Option<Ayanamsha>,
    ) -> Result<Vec<LongitudeCrossing>, CalcError> {
        let from = from.into().value();
        self.crossings_after(body, from, usize::MAX, &Divisions::equal(span), ayanamsha, to.into().value() - from)
    }

    /// The stay of a body in one of the unequal divisions that begin at `boundaries`
    /// (longitudes in degrees, in any order): when it last came in and when it next leaves,
    /// each looked for over at most `max_days`.
    ///
    /// The divisions are counted from 0 at the lowest boundary within 0–360°; the last one
    /// runs on through 360° to the first. With an ayanamsha the boundaries are sidereal
    /// longitudes. Geocentric. `None` unless there are two or more distinct boundaries: one
    /// alone divides nothing, and [`next_arrival_at`](Self::next_arrival_at) times it.
    pub fn boundary_stay(
        &self,
        body: Body,
        jd: impl Into<JdUt>,
        boundaries: &[f64],
        ayanamsha: Option<Ayanamsha>,
        max_days: f64,
    ) -> Result<Option<LongitudeStay>, CalcError> {
        let Some(divisions) = Divisions::bounded(boundaries) else { return Ok(None) };
        self.stay_in(body, jd.into().value(), &divisions, ayanamsha, max_days).map(Some)
    }

    /// The next `count` moves of a body across any of `boundaries` after `jd`, in order.
    /// Fewer are returned if the rest lie more than `max_days` after `jd`, or beyond the end
    /// of the ephemeris; none if there are fewer than two distinct boundaries. A retrograde
    /// body's re-crossings count among them. See [`boundary_stay`](Self::boundary_stay).
    pub fn next_boundary_crossings(
        &self,
        body: Body,
        jd: impl Into<JdUt>,
        count: usize,
        boundaries: &[f64],
        ayanamsha: Option<Ayanamsha>,
        max_days: f64,
    ) -> Result<Vec<LongitudeCrossing>, CalcError> {
        let Some(divisions) = Divisions::bounded(boundaries) else { return Ok(Vec::new()) };
        self.crossings_after(body, jd.into().value(), count, &divisions, ayanamsha, max_days)
    }

    /// Every move of a body across any of `boundaries` between two times, in order. See
    /// [`boundary_stay`](Self::boundary_stay).
    pub fn boundary_crossings(
        &self,
        body: Body,
        from: impl Into<JdUt>,
        to: impl Into<JdUt>,
        boundaries: &[f64],
        ayanamsha: Option<Ayanamsha>,
    ) -> Result<Vec<LongitudeCrossing>, CalcError> {
        let from = from.into().value();
        self.next_boundary_crossings(body, from, usize::MAX, boundaries, ayanamsha, to.into().value() - from)
    }

    /// The first time after `jd` that a body reaches one longitude, moving either way, if it
    /// does within `max_days`: a planet's return to a natal degree, say. With an ayanamsha
    /// the longitude is sidereal. Geocentric.
    ///
    /// In the crossing returned `lng` is the longitude asked for (within 0–360°) and `direct`
    /// tells which way the body was going; `into` is 0 for a body moving forwards past it
    /// and 1 for a retrograde one.
    pub fn next_arrival_at(
        &self,
        body: Body,
        jd: impl Into<JdUt>,
        lng: f64,
        ayanamsha: Option<Ayanamsha>,
        max_days: f64,
    ) -> Result<Option<LongitudeCrossing>, CalcError> {
        let start = jd.into().value();
        let target = lng.rem_euclid(360.0);
        // The point opposite makes a second boundary for the walk; crossings of it are passed over.
        let opposite = (target + 180.0).rem_euclid(360.0);
        let divisions = Divisions::Bounded(if target < opposite { vec![target, opposite] } else { vec![opposite, target] });
        let ahead = divisions.of(target);
        let mut t = start;
        while let Some(crossing) = self.longitude_crossing_from(body, t, true, &divisions, ayanamsha, max_days - (t - start))? {
            if crossing.lng == target {
                return Ok(Some(LongitudeCrossing { into: if crossing.into == ahead { 0 } else { 1 }, ..crossing }));
            }
            t = crossing.jd.value();
        }
        Ok(None)
    }
}
