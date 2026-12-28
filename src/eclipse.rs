//! Eclipses of the Sun and the Moon, found from the ephemeris itself.
//!
//! Each new moon and full moon near a node of the Moon's orbit is tested with the apparent
//! geocentric positions of the two bodies:
//!
//! - **Solar.** The axis of the Moon's shadow is followed to the moment it passes nearest
//!   the centre of the Earth. That distance in equatorial radii is gamma, and with the radii
//!   of the penumbra and the umbra on the plane through the Earth's centre it says what kind
//!   of eclipse it is and how large (the rules are those of Meeus, *Astronomical Algorithms*,
//!   ch. 54, with every quantity computed, not taken from mean elements).
//! - **Lunar.** The Moon is followed to the moment it is nearest the axis of the Earth's
//!   shadow, whose umbra and penumbra have the traditional radii: the geometric ones
//!   enlarged by a fiftieth for the atmosphere.
//!
//! For one place, the Sun and the Moon as seen from there give what the eclipse looks like:
//! when it starts and ends, how much of the Sun is covered, and how high it stands.
//!
//! Seen from the centre of the Moon or of a planet, a body nearer the Sun can cross its
//! disc: a transit, or where the body looks larger than the Sun, an eclipse. Those are
//! found by [`TransitSearch`].
//!
//! Times are Universal Time.

use crate::body::Body;
use crate::error::CalcError;
use crate::events::MoonPhase;
use crate::geo::GeoPos;
use crate::position::Perspective;
use crate::rise_set::radius_km;
use crate::spk::{AU_KM, Ephemeris};

/// Equatorial radius of the Earth, km.
const EARTH_RADIUS: f64 = 6378.137;
/// Radius of the Sun, km.
const SUN_RADIUS: f64 = 696_000.0;
/// Radius of the Moon, km: the IAU's 0.2725076 of the Earth's.
const MOON_RADIUS: f64 = 0.272_507_6 * EARTH_RADIUS;
/// The polar radius of the Earth in equatorial radii, near enough: beyond this gamma the
/// axis of the shadow misses the Earth.
const CENTRAL_LIMIT: f64 = 0.9972;
/// Square of the eccentricity of the Earth's figure (WGS84).
const EARTH_E2: f64 = 0.006_694_38;
/// The enlargement of the Earth's shadow by its atmosphere, and the factor that brings the
/// Moon's equatorial parallax to latitude 45°.
const SHADOW_ENLARGEMENT: f64 = 1.02;
const MEAN_PARALLAX_FACTOR: f64 = 0.998_340;
/// A syzygy further than this from the ecliptic, in degrees of the Moon's latitude, has no eclipse.
const LATITUDE_LIMIT: f64 = 1.8;
/// Half the span searched for the moment of greatest eclipse round a syzygy, in days.
const GREATEST_WINDOW: f64 = 0.25;
/// Half the span searched for the contacts round the greatest eclipse, in days.
const CONTACT_WINDOW: f64 = 0.2;
/// Times are refined to this many days: a tenth of a second.
const TIME_TOL: f64 = 0.1 / 86_400.0;

type Vec3 = [f64; 3];

fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: Vec3) -> f64 {
    dot(a, a).sqrt()
}

fn scaled(a: Vec3, s: f64) -> Vec3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn minus(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// The angle between two directions, in radians.
fn angle(a: Vec3, b: Vec3) -> f64 {
    (dot(a, b) / (norm(a) * norm(b))).clamp(-1.0, 1.0).acos()
}

/// The apparent place of a body in the equator of date, in km from the observer.
fn place(eph: &Ephemeris, body: Body, jd: f64, geo: GeoPos, ps: Perspective) -> Result<Vec3, CalcError> {
    let p = eph.calc_position_equ(body, jd, geo, ps)?;
    let (ras, dcl, dist) = (p.ras.to_radians(), p.dcl.to_radians(), p.dist * AU_KM);
    Ok([dist * dcl.cos() * ras.cos(), dist * dcl.cos() * ras.sin(), dist * dcl.sin()])
}

/// Where `f` is least between `lo` and `hi`, to [`TIME_TOL`], and its value there. `f` must
/// fall and then rise over the span.
fn least(mut lo: f64, mut hi: f64, mut f: impl FnMut(f64) -> Result<f64, CalcError>) -> Result<(f64, f64), CalcError> {
    const RATIO: f64 = 0.618_033_988_749_895;
    let (mut a, mut b) = (hi - RATIO * (hi - lo), lo + RATIO * (hi - lo));
    let (mut fa, mut fb) = (f(a)?, f(b)?);
    while hi - lo > TIME_TOL {
        if fa < fb {
            (hi, b, fb) = (b, a, fa);
            a = hi - RATIO * (hi - lo);
            fa = f(a)?;
        } else {
            (lo, a, fa) = (a, b, fb);
            b = lo + RATIO * (hi - lo);
            fb = f(b)?;
        }
    }
    let at = (lo + hi) / 2.0;
    Ok((at, f(at)?))
}

/// Where `f` crosses zero between `lo` and `hi`, if it has opposite signs at the two.
fn crossing(mut lo: f64, mut hi: f64, mut f: impl FnMut(f64) -> Result<f64, CalcError>) -> Result<Option<f64>, CalcError> {
    let (mut f_lo, f_hi) = (f(lo)?, f(hi)?);
    if f_lo == 0.0 {
        return Ok(Some(lo));
    }
    if f_lo.signum() == f_hi.signum() {
        return Ok(None);
    }
    while hi - lo > TIME_TOL {
        let mid = (lo + hi) / 2.0;
        let f_mid = f(mid)?;
        if f_mid.signum() == f_lo.signum() {
            (lo, f_lo) = (mid, f_mid);
        } else {
            hi = mid;
        }
    }
    Ok(Some((lo + hi) / 2.0))
}

/// Greenwich mean sidereal time in degrees.
fn sidereal_time(jd: f64) -> f64 {
    let t = (jd - 2_451_545.0) / 36_525.0;
    (280.460_618_37 + 360.985_647_366_29 * (jd - 2_451_545.0) + 0.000_387_933 * t * t - t * t * t / 38_710_000.0).rem_euclid(360.0)
}

/// The place on the Earth under a point given in the equator of date: latitude and
/// longitude in degrees, east positive.
fn place_beneath(point: Vec3, jd: f64) -> GeoPoint {
    let geocentric = (point[2] / norm(point)).clamp(-1.0, 1.0).asin();
    let lat = (geocentric.tan() / (1.0 - EARTH_E2)).atan().to_degrees();
    let lng = (point[1].atan2(point[0]).to_degrees() - sidereal_time(jd) + 180.0).rem_euclid(360.0) - 180.0;
    GeoPoint { lat, lng }
}

/// A place on the Earth's surface, in degrees; east is positive.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GeoPoint {
    pub lat: f64,
    pub lng: f64,
}

// ---- Solar eclipses ----

/// What a solar eclipse is at its greatest.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SolarEclipseType {
    /// Only the penumbra touches the Earth.
    Partial,
    /// The Moon is too far to cover the Sun: a ring is left.
    Annular,
    Total,
    /// Annular where the path begins and ends, total in between.
    Hybrid,
}

impl SolarEclipseType {
    pub const fn key(self) -> &'static str {
        match self {
            Self::Partial => "partial",
            Self::Annular => "annular",
            Self::Total => "total",
            Self::Hybrid => "hybrid",
        }
    }
}

/// The Moon's shadow at one moment, on the plane through the Earth's centre square to its axis.
struct MoonShadow {
    /// Where the axis crosses that plane, km in the equator of date.
    foot: Vec3,
    /// The direction the shadow is cast in.
    axis: Vec3,
    /// Radii of the penumbra and the umbra on the plane, in Earth radii. The umbra's is
    /// negative while its cone has not yet come to a point: a total eclipse.
    penumbra: f64,
    umbra: f64,
    /// Tangents of the half-angles of the two cones.
    tan_penumbra: f64,
    tan_umbra: f64,
}

impl MoonShadow {
    fn at(eph: &Ephemeris, jd: f64) -> Result<Self, CalcError> {
        let geo = GeoPos::default();
        let sun = place(eph, Body::Sun, jd, geo, Perspective::Geocentric)?;
        let moon = place(eph, Body::Moon, jd, geo, Perspective::Geocentric)?;
        let apart = minus(moon, sun);
        let distance = norm(apart);
        let axis = scaled(apart, 1.0 / distance);
        // How far the plane is beyond the Moon.
        let beyond = -dot(moon, axis);
        let foot = minus(moon, scaled(axis, dot(moon, axis)));
        let sin_penumbra = (SUN_RADIUS + MOON_RADIUS) / distance;
        let sin_umbra = (SUN_RADIUS - MOON_RADIUS) / distance;
        let (cos_penumbra, cos_umbra) = ((1.0 - sin_penumbra * sin_penumbra).sqrt(), (1.0 - sin_umbra * sin_umbra).sqrt());
        let (tan_penumbra, tan_umbra) = (sin_penumbra / cos_penumbra, sin_umbra / cos_umbra);
        Ok(Self {
            foot,
            axis,
            penumbra: (beyond * tan_penumbra + MOON_RADIUS / cos_penumbra) / EARTH_RADIUS,
            umbra: (beyond * tan_umbra - MOON_RADIUS / cos_umbra) / EARTH_RADIUS,
            tan_penumbra,
            tan_umbra,
        })
    }

    /// Distance of the axis from the Earth's centre in Earth radii, without its sign.
    fn miss(&self) -> f64 {
        norm(self.foot) / EARTH_RADIUS
    }
}

/// A solar eclipse as the whole Earth has it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolarEclipse {
    /// The moment the axis of the shadow passes nearest the Earth's centre, JD (UT).
    pub greatest: f64,
    pub kind: SolarEclipseType,
    /// Whether the axis of the shadow meets the Earth. A total or annular eclipse that is
    /// not central shows only part of its umbra, at one of the poles.
    pub central: bool,
    /// Least distance of the axis from the Earth's centre, in equatorial radii: positive
    /// when it passes north of the centre.
    pub gamma: f64,
    /// At the place of greatest eclipse: the part of the Sun's diameter covered, or for a
    /// total or annular eclipse the Moon's apparent diameter over the Sun's.
    pub magnitude: f64,
    /// Where the eclipse is greatest: where the axis meets the surface, or for an eclipse
    /// that is not central the place nearest the axis.
    pub place: GeoPoint,
}

impl SolarEclipse {
    /// The eclipse at a new moon, if there is one.
    pub fn at_new_moon(eph: &Ephemeris, new_moon: f64) -> Result<Option<Self>, CalcError> {
        let (greatest, miss) = least(new_moon - GREATEST_WINDOW, new_moon + GREATEST_WINDOW, |jd| Ok(MoonShadow::at(eph, jd)?.miss()))?;
        let shadow = MoonShadow::at(eph, greatest)?;
        if miss >= CENTRAL_LIMIT + shadow.penumbra {
            return Ok(None);
        }
        let central = miss < CENTRAL_LIMIT;
        // The surface under the axis is nearer the Moon than the plane is, by this much.
        let rise = (1.0 - miss * miss).max(0.0).sqrt();
        let (penumbra_there, umbra_there) = (shadow.penumbra + rise * shadow.tan_penumbra, shadow.umbra - rise * shadow.tan_umbra);
        let umbral = central || miss < CENTRAL_LIMIT + shadow.umbra.abs();
        let kind = if !umbral {
            SolarEclipseType::Partial
        } else if shadow.umbra < 0.0 {
            SolarEclipseType::Total
        } else if central && umbra_there < 0.0 {
            SolarEclipseType::Hybrid
        } else {
            SolarEclipseType::Annular
        };
        let magnitude = if central {
            (penumbra_there - umbra_there) / (penumbra_there + umbra_there)
        } else {
            (CENTRAL_LIMIT + shadow.penumbra - miss) / (shadow.penumbra + shadow.umbra)
        };
        let surface = if central {
            minus(shadow.foot, scaled(shadow.axis, rise * EARTH_RADIUS))
        } else {
            scaled(shadow.foot, EARTH_RADIUS / norm(shadow.foot))
        };
        let gamma = if shadow.foot[2] < 0.0 { -miss } else { miss };
        Ok(Some(Self { greatest, kind, central, gamma, magnitude, place: place_beneath(surface, greatest) }))
    }

    /// The eclipse as it is seen from one place, if it is seen there at all: the Moon must
    /// cross the Sun while the Sun is up for some of that time.
    pub fn seen_from(&self, eph: &Ephemeris, geo: GeoPos) -> Result<Option<LocalSolarEclipse>, CalcError> {
        LocalSolarEclipse::near(eph, geo, self.greatest)
    }
}

/// The Sun and the Moon from one place at one moment: their discs and how far apart they are, in radians.
struct Discs {
    apart: f64,
    sun: f64,
    moon: f64,
}

impl Discs {
    fn at(eph: &Ephemeris, geo: GeoPos, jd: f64) -> Result<Self, CalcError> {
        let sun = place(eph, Body::Sun, jd, geo, Perspective::Topocentric)?;
        let moon = place(eph, Body::Moon, jd, geo, Perspective::Topocentric)?;
        Ok(Self { apart: angle(sun, moon), sun: (SUN_RADIUS / norm(sun)).asin(), moon: (MOON_RADIUS / norm(moon)).asin() })
    }

    /// Negative while the discs overlap.
    fn outer_gap(&self) -> f64 {
        self.apart - (self.sun + self.moon)
    }

    /// Negative while one disc lies wholly within the other.
    fn inner_gap(&self) -> f64 {
        self.apart - (self.sun - self.moon).abs()
    }

    /// The part of the Sun's diameter the Moon covers.
    fn magnitude(&self) -> f64 {
        (self.sun + self.moon - self.apart) / (2.0 * self.sun)
    }

    /// The part of the Sun's disc the Moon covers, by area.
    fn obscuration(&self) -> f64 {
        let (s, m, d) = (self.sun, self.moon, self.apart);
        if d >= s + m {
            0.0
        } else if d <= (s - m).abs() {
            if m >= s { 1.0 } else { (m / s) * (m / s) }
        } else {
            let a = ((d * d + s * s - m * m) / (2.0 * d * s)).clamp(-1.0, 1.0).acos();
            let b = ((d * d + m * m - s * s) / (2.0 * d * m)).clamp(-1.0, 1.0).acos();
            let lens = s * s * (a - a.sin() * a.cos()) + m * m * (b - b.sin() * b.cos());
            lens / (std::f64::consts::PI * s * s)
        }
    }
}

/// One moment of an eclipse at a place, with how high the eclipsed body stands there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LocalMoment {
    /// JD (UT).
    pub jd: f64,
    /// Altitude of the eclipsed body in degrees, without refraction.
    pub alt: f64,
}

impl LocalMoment {
    fn of(eph: &Ephemeris, body: Body, geo: GeoPos, jd: f64) -> Result<Self, CalcError> {
        Ok(Self { jd, alt: eph.calc_position_hor(body, jd, geo, Perspective::Topocentric)?.alt })
    }

    /// Whether the body is over the horizon, allowing for refraction and its own radius.
    pub fn is_up(&self) -> bool {
        self.alt > -0.85
    }
}

/// A solar eclipse as one place has it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LocalSolarEclipse {
    /// What it is there at its greatest: partial unless the place is on the central path.
    pub kind: SolarEclipseType,
    /// The part of the Sun's diameter covered at the greatest.
    pub magnitude: f64,
    /// The part of the Sun's disc covered at the greatest, by area.
    pub obscuration: f64,
    /// First contact, the greatest and last contact.
    pub start: LocalMoment,
    pub greatest: LocalMoment,
    pub end: LocalMoment,
    /// The start and the end of totality or of the ring, on the central path.
    pub central: Option<(LocalMoment, LocalMoment)>,
}

impl LocalSolarEclipse {
    fn near(eph: &Ephemeris, geo: GeoPos, greatest: f64) -> Result<Option<Self>, CalcError> {
        // The discs are nearest at some time of the Earth's own eclipse: look every ten
        // minutes for it before refining, since the Earth's turning can make two dips.
        const STEP: f64 = 1.0 / 144.0;
        let steps = (2.0 * CONTACT_WINDOW / STEP).round() as usize;
        let from = greatest - CONTACT_WINDOW;
        let mut nearest = (from, f64::MAX);
        for i in 0..=steps {
            let jd = from + i as f64 * STEP;
            let apart = Discs::at(eph, geo, jd)?.apart;
            if apart < nearest.1 {
                nearest = (jd, apart);
            }
        }
        let (max, _) = least(nearest.0 - STEP, nearest.0 + STEP, |jd| Ok(Discs::at(eph, geo, jd)?.apart))?;
        let discs = Discs::at(eph, geo, max)?;
        if discs.outer_gap() >= 0.0 {
            return Ok(None);
        }
        let outer = |jd: f64| Ok(Discs::at(eph, geo, jd)?.outer_gap());
        let (Some(start), Some(end)) = (crossing(max - CONTACT_WINDOW, max, outer)?, crossing(max, max + CONTACT_WINDOW, outer)?) else {
            return Ok(None);
        };
        let sun = |jd: f64| LocalMoment::of(eph, Body::Sun, geo, jd);
        let (start, greatest, end) = (sun(start)?, sun(max)?, sun(end)?);
        // With the Sun down throughout, the Moon crosses it behind the Earth: no eclipse there.
        if !(start.is_up() || greatest.is_up() || end.is_up()) {
            return Ok(None);
        }
        let mut central = None;
        let mut kind = SolarEclipseType::Partial;
        if discs.inner_gap() < 0.0 {
            kind = if discs.moon >= discs.sun { SolarEclipseType::Total } else { SolarEclipseType::Annular };
            let inner = |jd: f64| Ok(Discs::at(eph, geo, jd)?.inner_gap());
            if let (Some(second), Some(third)) = (crossing(start.jd, max, inner)?, crossing(max, end.jd, inner)?) {
                central = Some((sun(second)?, sun(third)?));
            }
        }
        Ok(Some(Self { kind, magnitude: discs.magnitude(), obscuration: discs.obscuration(), start, greatest, end, central }))
    }
}

// ---- Lunar eclipses ----

/// What a lunar eclipse is at its greatest.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LunarEclipseType {
    /// The Moon enters only the penumbra.
    Penumbral,
    /// Part of the Moon enters the umbra.
    Partial,
    Total,
}

impl LunarEclipseType {
    pub const fn key(self) -> &'static str {
        match self {
            Self::Penumbral => "penumbral",
            Self::Partial => "partial",
            Self::Total => "total",
        }
    }
}

/// The Moon and the Earth's shadow at one moment; angles in radians.
struct EarthShadow {
    /// The Moon's centre from the axis of the shadow.
    apart: f64,
    umbra: f64,
    penumbra: f64,
    moon: f64,
    /// The Moon's distance in Earth radii.
    moon_distance: f64,
    /// Whether the Moon is north of the axis.
    north: bool,
}

impl EarthShadow {
    fn at(eph: &Ephemeris, jd: f64) -> Result<Self, CalcError> {
        let geo = GeoPos::default();
        let sun = place(eph, Body::Sun, jd, geo, Perspective::Geocentric)?;
        let moon = place(eph, Body::Moon, jd, geo, Perspective::Geocentric)?;
        let (sun_distance, moon_distance) = (norm(sun), norm(moon));
        let axis = scaled(sun, -1.0 / sun_distance);
        let moon_parallax = (EARTH_RADIUS / moon_distance).asin();
        let sun_parallax = (EARTH_RADIUS / sun_distance).asin();
        let sun_disc = (SUN_RADIUS / sun_distance).asin();
        let cone = MEAN_PARALLAX_FACTOR * moon_parallax + sun_parallax;
        Ok(Self {
            apart: angle(moon, axis),
            umbra: SHADOW_ENLARGEMENT * (cone - sun_disc),
            penumbra: SHADOW_ENLARGEMENT * (cone + sun_disc),
            moon: (MOON_RADIUS / moon_distance).asin(),
            moon_distance: moon_distance / EARTH_RADIUS,
            north: moon[2] > dot(moon, axis) * axis[2],
        })
    }
}

/// The moments the Moon's edge meets the edge of a shadow, coming in and going out.
pub type Contacts = Option<(f64, f64)>;

/// A lunar eclipse, the same for everyone who has the Moon in their sky.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LunarEclipse {
    /// The moment the Moon is nearest the axis of the shadow, JD (UT).
    pub greatest: f64,
    pub kind: LunarEclipseType,
    /// Least distance of the Moon's centre from the axis of the shadow, in Earth radii:
    /// positive when the Moon passes north of it.
    pub gamma: f64,
    /// The part of the Moon's diameter within the umbra; negative when it stays outside.
    pub umbral_magnitude: f64,
    /// The part of the Moon's diameter within the penumbra.
    pub penumbral_magnitude: f64,
    /// Entering and leaving the penumbra (P1, P4).
    pub penumbral: Contacts,
    /// Entering and leaving the umbra (U1, U4).
    pub partial: Contacts,
    /// The start and the end of totality (U2, U3).
    pub total: Contacts,
}

impl LunarEclipse {
    /// The eclipse at a full moon, if there is one.
    pub fn at_full_moon(eph: &Ephemeris, full_moon: f64) -> Result<Option<Self>, CalcError> {
        let (greatest, _) = least(full_moon - GREATEST_WINDOW, full_moon + GREATEST_WINDOW, |jd| Ok(EarthShadow::at(eph, jd)?.apart))?;
        let shadow = EarthShadow::at(eph, greatest)?;
        let penumbral_magnitude = (shadow.penumbra + shadow.moon - shadow.apart) / (2.0 * shadow.moon);
        if penumbral_magnitude <= 0.0 {
            return Ok(None);
        }
        let umbral_magnitude = (shadow.umbra + shadow.moon - shadow.apart) / (2.0 * shadow.moon);
        let kind = if umbral_magnitude >= 1.0 {
            LunarEclipseType::Total
        } else if umbral_magnitude > 0.0 {
            LunarEclipseType::Partial
        } else {
            LunarEclipseType::Penumbral
        };
        // The pair of moments at which `edge`, the Moon's distance from where it would touch, is nil.
        let contacts = |edge: &dyn Fn(&EarthShadow) -> f64| -> Result<Contacts, CalcError> {
            let gap = |jd: f64| Ok(edge(&EarthShadow::at(eph, jd)?));
            Ok(crossing(greatest - CONTACT_WINDOW, greatest, gap)?.zip(crossing(greatest, greatest + CONTACT_WINDOW, gap)?))
        };
        let gamma = shadow.apart.sin() * shadow.moon_distance * if shadow.north { 1.0 } else { -1.0 };
        Ok(Some(Self {
            greatest,
            kind,
            gamma,
            umbral_magnitude,
            penumbral_magnitude,
            penumbral: contacts(&|s| s.apart - (s.penumbra + s.moon))?,
            partial: if umbral_magnitude > 0.0 { contacts(&|s| s.apart - (s.umbra + s.moon))? } else { None },
            total: if umbral_magnitude >= 1.0 { contacts(&|s| s.apart - (s.umbra - s.moon))? } else { None },
        }))
    }

    /// The first and the last moment of the eclipse, penumbra included.
    pub fn span(&self) -> (f64, f64) {
        self.penumbral.unwrap_or((self.greatest, self.greatest))
    }

    /// How the Moon stands at one place as the eclipse starts, is greatest and ends.
    pub fn seen_from(&self, eph: &Ephemeris, geo: GeoPos) -> Result<LocalLunarEclipse, CalcError> {
        let moon = |jd: f64| LocalMoment::of(eph, Body::Moon, geo, jd);
        let (first, last) = self.span();
        let (start, greatest, end) = (moon(first)?, moon(self.greatest)?, moon(last)?);
        Ok(LocalLunarEclipse { start, greatest, end, visible: start.is_up() || greatest.is_up() || end.is_up() })
    }
}

/// A lunar eclipse at one place: only the Moon's height differs from place to place.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LocalLunarEclipse {
    pub start: LocalMoment,
    pub greatest: LocalMoment,
    pub end: LocalMoment,
    /// Whether the Moon is up at any of the three.
    pub visible: bool,
}

// ---- Searching ----

/// An eclipse of either body.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Eclipse {
    Solar(SolarEclipse),
    Lunar(LunarEclipse),
}

impl Eclipse {
    /// The moment of greatest eclipse, JD (UT).
    pub fn greatest(&self) -> f64 {
        match self {
            Self::Solar(e) => e.greatest,
            Self::Lunar(e) => e.greatest,
        }
    }
}

/// Which eclipses a search looks for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum EclipseChoice {
    #[default]
    All,
    Solar,
    Lunar,
}

impl EclipseChoice {
    /// `all` (or nothing), `solar` or `lunar`.
    pub fn parse(key: Option<&str>) -> Result<Self, String> {
        match key.map(|k| k.trim().to_ascii_lowercase()).as_deref() {
            None | Some("" | "all") => Ok(Self::All),
            Some("solar" | "sun" | "su") => Ok(Self::Solar),
            Some("lunar" | "moon" | "mo") => Ok(Self::Lunar),
            Some(other) => Err(format!("unknown kind: {other} (use all, solar or lunar)")),
        }
    }

    pub const fn key(self) -> &'static str {
        match self {
            Self::All => "all",
            Self::Solar => "solar",
            Self::Lunar => "lunar",
        }
    }
}

/// A search for eclipses in an ephemeris.
pub struct EclipseSearch<'a> {
    eph: &'a Ephemeris,
    choice: EclipseChoice,
}

impl<'a> EclipseSearch<'a> {
    pub fn new(eph: &'a Ephemeris, choice: EclipseChoice) -> Self {
        Self { eph, choice }
    }

    /// Every eclipse whose greatest moment falls from `from` to `to`, in order of time.
    pub fn between(&self, from: f64, to: f64) -> Result<Vec<Eclipse>, CalcError> {
        let mut found = Vec::new();
        // The greatest eclipse can be some hours from the syzygy itself.
        for phase in self.eph.moon_phases(from - 1.0, to + 1.0)? {
            let jd = phase.jd.value();
            let wanted = match phase.phase {
                MoonPhase::New => self.choice != EclipseChoice::Lunar,
                MoonPhase::Full => self.choice != EclipseChoice::Solar,
                _ => false,
            };
            if !wanted || self.eph.calc_position_ecl(Body::Moon, jd, GeoPos::default(), Perspective::Geocentric)?.lat.abs() > LATITUDE_LIMIT {
                continue;
            }
            let eclipse = if phase.phase == MoonPhase::New {
                SolarEclipse::at_new_moon(self.eph, jd)?.map(Eclipse::Solar)
            } else {
                LunarEclipse::at_full_moon(self.eph, jd)?.map(Eclipse::Lunar)
            };
            found.extend(eclipse.filter(|e| (from..=to).contains(&e.greatest())));
        }
        Ok(found)
    }

    /// The first `count` eclipses from `from` on.
    pub fn next(&self, from: f64, count: usize) -> Result<Vec<Eclipse>, CalcError> {
        // Every year has at least two eclipses of each kind, so this many years always hold enough.
        const YEAR: f64 = 365.25;
        let mut found = Vec::new();
        let mut start = from;
        while found.len() < count {
            let end = start + YEAR * ((count - found.len()) as f64 / 2.0).clamp(1.0, 20.0);
            found.extend(self.between(start, end)?);
            start = end + TIME_TOL;
        }
        found.truncate(count);
        Ok(found)
    }

    /// The last `count` eclipses before `before`, in order of time.
    pub fn previous(&self, before: f64, count: usize) -> Result<Vec<Eclipse>, CalcError> {
        const YEAR: f64 = 365.25;
        let mut found: Vec<Eclipse> = Vec::new();
        let mut end = before - TIME_TOL;
        while found.len() < count {
            let start = end - YEAR * ((count - found.len()) as f64 / 2.0).clamp(1.0, 20.0);
            let mut earlier = self.between(start, end)?;
            earlier.append(&mut found);
            found = earlier;
            end = start - TIME_TOL;
        }
        Ok(found.split_off(found.len() - count))
    }
}

// ---- Bodies crossing the Sun, from the Earth, the Moon or a planet ----

/// A body crossing the Sun's disc as seen from the centre of another: a transit where the
/// body looks smaller than the Sun, an eclipse where it looks as large or larger.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolarTransit {
    /// The body that crosses the Sun.
    pub body: Body,
    /// Where it is seen from.
    pub vantage: Perspective,
    /// The moment the two centres are nearest, JD (UT).
    pub greatest: f64,
    /// How far apart the centres are then, in degrees.
    pub separation: f64,
    /// The apparent radii of the Sun and of the body then, in degrees.
    pub sun_radius: f64,
    pub body_radius: f64,
    /// When the two discs first and last touch.
    pub outer: Contacts,
    /// When the smaller disc is first and last wholly within the larger: none if it never is.
    pub inner: Contacts,
}

impl SolarTransit {
    /// Whether the body looks at least as large as the Sun, and so can hide it.
    pub fn is_eclipse(&self) -> bool {
        self.body_radius >= self.sun_radius
    }

    /// Whether at the greatest the smaller disc is wholly within the larger: the whole
    /// body on the Sun, or the whole Sun behind the body.
    pub fn is_complete(&self) -> bool {
        self.separation <= (self.sun_radius - self.body_radius).abs()
    }

    /// `transit` or `eclipse`.
    pub fn kind_key(&self) -> &'static str {
        if self.is_eclipse() { "eclipse" } else { "transit" }
    }

    /// A transit is `full` or `grazing`; an eclipse `total` or `partial`.
    pub fn type_key(&self) -> &'static str {
        match (self.is_eclipse(), self.is_complete()) {
            (false, true) => "full",
            (false, false) => "grazing",
            (true, true) => "total",
            (true, false) => "partial",
        }
    }

    fn discs(&self) -> Discs {
        Discs { apart: self.separation, sun: self.sun_radius, moon: self.body_radius }
    }

    /// The part of the Sun's diameter the body covers at the greatest: for a full transit,
    /// the body's diameter over the Sun's; 1 or more when the Sun is hidden.
    pub fn magnitude(&self) -> f64 {
        let discs = self.discs();
        if self.is_complete() { discs.moon / discs.sun } else { discs.magnitude() }
    }

    /// The part of the Sun's disc the body covers at the greatest, by area.
    pub fn obscuration(&self) -> f64 {
        self.discs().obscuration()
    }
}

/// A search for bodies crossing the Sun as seen from the centre of the Earth, the Moon or a planet.
pub struct TransitSearch<'a> {
    eph: &'a Ephemeris,
    vantage: Perspective,
    observer: Body,
}

impl<'a> TransitSearch<'a> {
    /// The bodies that can cross the Sun from somewhere, in order from the Sun.
    const ORDER: [Body; 7] = [Body::Mercury, Body::Venus, Body::Earth, Body::Moon, Body::Mars, Body::Jupiter, Body::Saturn];
    /// The longest a search for contacts reaches from the greatest, in days.
    const LONGEST_CROSSING: f64 = 60.0;

    /// A search from the centre of the Earth, the Moon or a planet from Mercury to Saturn;
    /// none from anywhere else.
    pub fn new(eph: &'a Ephemeris, vantage: Perspective) -> Option<Self> {
        let observer = vantage.center().filter(|body| !vantage.needs_location() && Self::ORDER.contains(body))?;
        Some(Self { eph, vantage, observer })
    }

    pub fn vantage(&self) -> Perspective {
        self.vantage
    }

    /// Whether a body can come between this vantage point and the Sun. From the Earth the
    /// Moon is left out: that is a solar eclipse, which [`EclipseSearch`] finds as the
    /// whole Earth has it. From the Moon the Earth can.
    pub fn can_cross(&self, body: Body) -> bool {
        let place = |b: Body| Self::ORDER.iter().position(|o| *o == b);
        match (place(body), place(self.observer)) {
            (Some(inner), Some(outer)) => inner < outer,
            _ => false,
        }
    }

    /// Every body that can cross the Sun from here, nearest the Sun first.
    pub fn bodies(&self) -> Vec<Body> {
        Self::ORDER.into_iter().filter(|body| self.can_cross(*body)).collect()
    }

    /// Days between the samples taken to find a body's conjunctions with the Sun: a small
    /// part of the shortest time between two of them.
    fn step(&self, body: Body) -> f64 {
        let of = |b: Body| -> f64 { match b {
            Body::Moon => 0.5,
            Body::Mercury => 2.0,
            Body::Venus => 4.0,
            Body::Earth => 5.0,
            Body::Mars => 10.0,
            _ => 30.0,
        } };
        of(body).min(of(self.observer))
    }

    /// The Sun and a body from here at a moment, in degrees, and whether the body is the nearer.
    fn discs(&self, body: Body, jd: f64) -> Result<(Discs, bool), CalcError> {
        let geo = GeoPos::default();
        let sun = place(self.eph, Body::Sun, jd, geo, self.vantage)?;
        let other = place(self.eph, body, jd, geo, self.vantage)?;
        let discs = Discs {
            apart: angle(sun, other).to_degrees(),
            sun: (SUN_RADIUS / norm(sun)).asin().to_degrees(),
            moon: (radius_km(body) / norm(other)).asin().to_degrees(),
        };
        Ok((discs, norm(other) < norm(sun)))
    }

    /// The two moments round the greatest at which `gap` is nil: negative between them, positive outside.
    fn contacts(greatest: f64, gap: impl Fn(f64) -> Result<f64, CalcError>) -> Result<Contacts, CalcError> {
        let reach = |direction: f64| -> Result<Option<f64>, CalcError> {
            let mut span = 1.0 / 48.0;
            while span <= Self::LONGEST_CROSSING {
                if gap(greatest + direction * span)? > 0.0 {
                    return Ok(Some(greatest + direction * span));
                }
                span *= 2.0;
            }
            Ok(None)
        };
        let (Some(before), Some(after)) = (reach(-1.0)?, reach(1.0)?) else { return Ok(None) };
        Ok(crossing(before, greatest, &gap)?.zip(crossing(greatest, after, &gap)?))
    }

    /// The crossing of one body nearest a moment its centre is closest to the Sun's, if it is one.
    fn at_conjunction(&self, body: Body, from: f64, to: f64) -> Result<Option<SolarTransit>, CalcError> {
        let (greatest, _) = least(from, to, |jd| Ok(self.discs(body, jd)?.0.apart))?;
        let (discs, nearer) = self.discs(body, greatest)?;
        if !nearer || discs.outer_gap() >= 0.0 {
            return Ok(None);
        }
        let outer = Self::contacts(greatest, |jd| Ok(self.discs(body, jd)?.0.outer_gap()))?;
        let inner = if discs.inner_gap() < 0.0 { Self::contacts(greatest, |jd| Ok(self.discs(body, jd)?.0.inner_gap()))? } else { None };
        Ok(Some(SolarTransit { body, vantage: self.vantage, greatest, separation: discs.apart, sun_radius: discs.sun, body_radius: discs.moon, outer, inner }))
    }

    /// The span of the ephemeris, less a margin for the samples either side of a search.
    fn limits(&self) -> (f64, f64) {
        self.eph.date_range().map_or((f64::MIN, f64::MAX), |range| (range.start + 62.0, range.end - 62.0))
    }

    /// Every crossing of the Sun by one of `bodies` whose greatest moment falls from `from`
    /// to `to`, in order of time. Bodies that cannot cross the Sun from here are passed over,
    /// and the search stops at the ends of the ephemeris.
    pub fn between(&self, bodies: &[Body], from: f64, to: f64) -> Result<Vec<SolarTransit>, CalcError> {
        let (first, last) = self.limits();
        let (from, to) = (from.max(first), to.min(last));
        let mut found = Vec::new();
        if to <= from {
            return Ok(found);
        }
        for &body in bodies.iter().filter(|body| self.can_cross(**body)) {
            let step = self.step(body);
            let apart = |jd: f64| Ok::<_, CalcError>(self.discs(body, jd)?.0.apart);
            let steps = ((to - from) / step).ceil() as usize + 2;
            // Three samples in a row, the middle one the least: the centres are nearest within them.
            let (mut before, mut at) = (apart(from - step)?, apart(from)?);
            for i in 1..=steps {
                let jd = from + i as f64 * step;
                let after = apart(jd)?;
                if at <= before && at < after {
                    let transit = self.at_conjunction(body, jd - 2.0 * step, jd)?;
                    found.extend(transit.filter(|t| (from..=to).contains(&t.greatest)));
                }
                (before, at) = (at, after);
            }
        }
        found.sort_by(|a, b| a.greatest.total_cmp(&b.greatest));
        Ok(found)
    }

    /// The first `count` crossings from `from` on, looking no later than `until`.
    pub fn next(&self, bodies: &[Body], from: f64, count: usize, until: f64) -> Result<Vec<SolarTransit>, CalcError> {
        const SPAN: f64 = 25.0 * 365.25;
        let until = until.min(self.limits().1);
        let mut found = Vec::new();
        let mut start = from;
        while found.len() < count && start < until {
            let end = (start + SPAN).min(until);
            found.extend(self.between(bodies, start, end)?);
            start = end + TIME_TOL;
        }
        found.truncate(count);
        Ok(found)
    }

    /// The last `count` crossings before `before`, in order of time, looking no earlier than `since`.
    pub fn previous(&self, bodies: &[Body], before: f64, count: usize, since: f64) -> Result<Vec<SolarTransit>, CalcError> {
        const SPAN: f64 = 25.0 * 365.25;
        let since = since.max(self.limits().0);
        let mut found: Vec<SolarTransit> = Vec::new();
        let mut end = before - TIME_TOL;
        while found.len() < count && end > since {
            let start = (end - SPAN).max(since);
            let mut earlier = self.between(bodies, start, end)?;
            earlier.append(&mut found);
            found = earlier;
            end = start - TIME_TOL;
        }
        Ok(found.split_off(found.len().saturating_sub(count)))
    }
}
