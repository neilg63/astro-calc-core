//! Planetary phenomena: phase angle, illuminated fraction, elongation, apparent diameter and
//! apparent magnitude, and the axial tilt of the body to its own orbit.
//!
//! Geometry uses the apparent geocentric direction of the body and of the Sun and the body's
//! resulting Sun–body–Earth triangle. Magnitudes follow the *Astronomical Almanac* phase laws:
//! Hilton (2005) for Mercury and Venus, Harris (1961) for Mars–Pluto, Allen's law for the Moon,
//! and the ring term of Meeus, *Astronomical Algorithms* ch. 45, for Saturn. They reproduce the
//! AstroCalc reference API to 0.001 mag (Saturn to about 0.03 mag). Minor bodies use the IAU
//! H–G system with parameters from the JPL Small-Body Database.
//!
//! The axial tilt (obliquity) is the angle between the body's rotation axis and the pole of
//! its orbit round its parent at that moment: the Sun for a planet, the Earth for the Moon,
//! Saturn for Titan. It does not depend on where the body is seen from. The tilt can also
//! be taken towards an observer instead: see [`TiltReference`]. Rotation axes are the IAU
//! WGCCRE pole directions (Archinal et al. 2011 and 2018).
//!
//! Disc sizes use current IAU radii, so they differ from the reference API where its radii
//! are outdated (most visibly Pluto).

use crate::body::Body;
use crate::spk::CalcEngine;
use crate::error::CalcError;
use crate::geo::GeoPos;
use crate::math::{cross, dot, norm};
use crate::position::{Frame, Perspective};
use crate::rise_set::radius_km;
use crate::spk::{AU_KM, Ephemeris};
use crate::time::JdUt;

/// Phenomena of one body at one instant. Angles in degrees.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Phenomena {
    pub body: Body,
    /// Sun–body–Earth angle.
    pub phase_angle: f64,
    /// Illuminated fraction of the disc, 0–1.
    pub illuminated: f64,
    /// Angular distance of the body from the Sun.
    pub elongation: f64,
    /// Apparent diameter of the disc.
    pub diameter: f64,
    /// Apparent visual magnitude.
    pub magnitude: f64,
    /// Axial tilt: the angle between the body's rotation axis and the pole of its orbit
    /// round its parent ([`TiltReference::Parent`]; the Sun's is to the ecliptic). Over 90°
    /// for a body that spins backwards. `None` where no rotation axis is known.
    #[cfg_attr(feature = "serde", serde(default, skip_serializing_if = "Option::is_none"))]
    pub tilt: Option<f64>,
    /// The engine that produced the positions these are derived from.
    #[cfg_attr(feature = "serde", serde(default))]
    pub engine: CalcEngine,
}

impl Ephemeris {
    /// Geocentric phenomena of a body.
    pub fn phenomena(&self, body: Body, jd: impl Into<JdUt>) -> Result<Phenomena, CalcError> {
        Frame::new(self, jd.into().value(), &GeoPos::default(), Perspective::Geocentric)?.phenomena(self, body)
    }

    /// Phenomena of several bodies at one instant.
    pub fn phenomena_set(&self, bodies: &[Body], jd: impl Into<JdUt>) -> Result<Vec<Phenomena>, CalcError> {
        let jd = jd.into();
        bodies.iter().map(|&b| self.phenomena(b, jd)).collect()
    }

    /// Axial tilt of a body in degrees, measured as `reference` says. `None` for a body
    /// with no known rotation axis, for one the ephemeris cannot place at that time, and
    /// for a body seen from its own centre.
    pub fn axial_tilt(&self, body: Body, jd: impl Into<JdUt>, reference: TiltReference) -> Option<f64> {
        let jd = jd.into().value();
        match reference {
            TiltReference::Parent => axial_tilt(self, body, crate::models::ut_to_tt(self.delta_t_model(), jd)),
            TiltReference::Observer { perspective, geo } => {
                if perspective.center() == Some(body) {
                    return None;
                }
                let frame = Frame::new(self, jd, &geo, perspective).ok()?;
                let (ra, dec, _) = iau_pole(body, frame.tt)?;
                let (dir, _) = frame.apparent(self, crate::position::naif_id(body)?).ok()?;
                // The pole on the true equator of date, as the direction is.
                let pole = crate::math::mat_vec(&frame.eo.npb, pole_vector(ra, dec));
                Some((-dot(pole, dir)).clamp(-1.0, 1.0).asin().to_degrees())
            }
        }
    }
}

/// What an axial tilt is measured against.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum TiltReference {
    /// The body's orbit round its parent: the Sun for a planet, the Earth for the Moon, its
    /// planet for another moon. The angle between the rotation axis and the pole of that
    /// orbit, 0–180°, over 90° for a body that spins backwards. The Sun's is to the ecliptic.
    #[default]
    Parent,
    /// An observer: how far the body's north pole leans towards them, −90° to +90°, which
    /// is the latitude on the body that faces the observer. From the Earth this is the
    /// tilt of Saturn's rings or of the Sun's axis as seen at that moment; from the Sun it
    /// is the latitude where the Sun is overhead. North is the IAU pole, the one on the
    /// north side of the solar system's invariable plane, whichever way the body spins.
    /// `geo` matters only for an observer on the Earth's surface.
    Observer { perspective: Perspective, geo: GeoPos },
}

impl Frame {
    /// Phenomena of a body as seen in this frame.
    pub(crate) fn phenomena(&self, eph: &Ephemeris, body: Body) -> Result<Phenomena, CalcError> {
        let g = self.geometry(eph, body)?;
        let diameter = if g.dist > 0.0 { 2.0 * (radius_km(body) / (g.dist * AU_KM)).asin().to_degrees() } else { 0.0 };
        let tilt = axial_tilt(eph, body, self.tt);
        if body == Body::Sun {
            return Ok(Phenomena {
                body,
                phase_angle: 0.0,
                illuminated: 0.0,
                elongation: 0.0,
                diameter,
                magnitude: -26.86 + 5.0 * g.dist.log10(),
                tilt,
                engine: self.engine,
            });
        }
        let alpha = g.phase_angle;
        Ok(Phenomena {
            body,
            phase_angle: alpha,
            illuminated: (1.0 + alpha.to_radians().cos()) / 2.0,
            elongation: g.elongation,
            diameter,
            magnitude: magnitude(body, alpha, g.helio_dist, g.dist, g.ring_tilt_sin),
            tilt,
            engine: self.engine,
        })
    }
}

/// Right ascension and declination (degrees, ICRF) of a body's IAU pole at `tt`, and whether
/// the body spins backwards about it. The IAU pole of a planet is the one north of the
/// invariable plane, so Venus and Uranus turn clockwise about theirs; Pluto's and the
/// Moon's are given as the pole of positive rotation.
fn iau_pole(body: Body, tt: f64) -> Option<(f64, f64, bool)> {
    let d = tt - 2_451_545.0;
    let t = d / 36_525.0;
    Some(match body {
        Body::Sun => (286.13, 63.87, false),
        Body::Mercury => (281.0103 - 0.0328 * t, 61.4155 - 0.0049 * t, false),
        Body::Venus => (272.76, 67.16, true),
        Body::Earth => (-0.641 * t, 90.0 - 0.557 * t, false),
        // The linear form of the 2009 report: the 2015 one folds the precession into
        // long-period terms that this would otherwise need.
        Body::Mars => (317.681_43 - 0.1061 * t, 52.886_50 - 0.0609 * t, false),
        Body::Jupiter => (268.056_595 - 0.006_499 * t, 64.495_303 + 0.002_413 * t, false),
        Body::Saturn => (40.589 - 0.036 * t, 83.537 - 0.004 * t, false),
        Body::Uranus => (257.311, -15.175, true),
        Body::Neptune => {
            let n = (357.85 + 52.316 * t).to_radians();
            (299.36 + 0.70 * n.sin(), 43.46 - 0.51 * n.cos(), false)
        }
        Body::Pluto | Body::Charon => (132.993, -6.163, false),
        // Moons of other planets, without their small periodic terms.
        Body::Io => (268.05 - 0.009 * t, 64.50 + 0.003 * t, false),
        Body::Europa => (268.08 - 0.009 * t, 64.51 + 0.003 * t, false),
        Body::Ganymede => (268.20 - 0.009 * t, 64.57 + 0.003 * t, false),
        Body::Callisto => (268.72 - 0.009 * t, 64.83 + 0.003 * t, false),
        Body::Titan => (39.4827, 83.4279, false),
        Body::Moon => {
            // The leading term of the lunar series, which carries the pole round with the node.
            let e1 = (125.045 - 0.052_992_1 * d).to_radians();
            (269.9949 + 0.0031 * t - 3.8787 * e1.sin(), 66.5392 + 0.0130 * t + 1.5419 * e1.cos(), false)
        }
        _ => return None,
    })
}

fn pole_vector(ra: f64, dec: f64) -> [f64; 3] {
    let (ra, dec) = (ra.to_radians(), dec.to_radians());
    [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()]
}

/// NAIF ids of the body whose orbit a tilt is measured against, and of the parent it goes
/// round. The Sun and the Earth are both measured against the ecliptic, the path of the
/// Earth–Moon barycentre. A moon of another planet needs that planet's satellite file.
fn orbit_ids(body: Body) -> Option<(i32, i32)> {
    const SUN: i32 = 10;
    Some(match body {
        Body::Sun | Body::Earth => (3, SUN),
        Body::Moon => (301, 399),
        Body::Io => (501, 599),
        Body::Europa => (502, 599),
        Body::Ganymede => (503, 599),
        Body::Callisto => (504, 599),
        Body::Titan => (606, 699),
        Body::Charon => (901, 999),
        _ => (crate::position::naif_id(body)?, SUN),
    })
}

/// The angle between a body's rotation axis and the pole of its orbit round its parent at
/// `tt`, in degrees.
fn axial_tilt(eph: &Ephemeris, body: Body, tt: f64) -> Option<f64> {
    let (ra, dec, backwards) = iau_pole(body, tt)?;
    let (target, parent) = orbit_ids(body)?;
    let tdb = tt + crate::models::tdb_minus_tt(tt) / 86_400.0;
    let (r, v) = eph.relative(target, parent, tdb).ok()?;
    let angle = angle_between(pole_vector(ra, dec), cross(r, v));
    Some(if backwards { 180.0 - angle } else { angle })
}

/// Geometry needed for phenomena.
pub(crate) struct Geometry {
    pub phase_angle: f64,
    pub elongation: f64,
    /// Earth–body distance (AU).
    pub dist: f64,
    /// Sun–body distance (AU).
    pub helio_dist: f64,
    /// sin of the Saturnicentric latitude of the Earth referred to the ring plane (Saturn only).
    pub ring_tilt_sin: f64,
}

pub(crate) fn angle_between(a: [f64; 3], b: [f64; 3]) -> f64 {
    (dot(a, b) / (norm(a) * norm(b))).clamp(-1.0, 1.0).acos().to_degrees()
}

/// Apparent visual magnitude from phase angle α (degrees), heliocentric distance r and
/// geocentric distance Δ (AU).
fn magnitude(body: Body, alpha: f64, r: f64, delta: f64, ring_tilt_sin: f64) -> f64 {
    let dist_term = 5.0 * (r * delta).log10();
    let a = alpha / 100.0;
    match body {
        Body::Moon => {
            // Allen: 0.026|α| + 4·10⁻⁹ α⁴ phase law, scaled with the geocentric distance only
            // (zero point calibrated against the reference API).
            0.2312 + 5.0 * delta.log10() + 0.026 * alpha.abs() + 4e-9 * alpha.powi(4)
        }
        // Hilton (2005)
        Body::Mercury => -0.60 + dist_term + 4.98 * a - 4.88 * a * a + 3.02 * a * a * a,
        Body::Venus if alpha < 163.6 => -4.47 + dist_term + 1.03 * a + 0.57 * a * a + 0.13 * a * a * a,
        Body::Venus => 0.98 + dist_term - 1.02 * a,
        Body::Mars => -1.52 + dist_term + 0.016 * alpha,
        Body::Jupiter => -9.40 + dist_term + 0.005 * alpha,
        Body::Saturn => {
            let s = ring_tilt_sin.abs();
            -8.88 + dist_term + 0.044 * alpha - 2.60 * s + 1.25 * s * s
        }
        Body::Uranus => -7.19 + dist_term,
        Body::Neptune => -6.87 + dist_term,
        Body::Pluto => -1.00 + dist_term,
        other => match hg_parameters(other) {
            Some((h, g)) => hg_magnitude(h, g, alpha, r, delta),
            None => f64::NAN,
        },
    }
}

/// Absolute magnitude H and slope parameter G of the built-in minor bodies, from the JPL
/// Small-Body Database. Chiron and Pholus have no published G; the standard 0.15 is assumed.
pub const fn hg_parameters(body: Body) -> Option<(f64, f64)> {
    Some(match body {
        Body::Ceres => (3.34, 0.12),
        Body::Pallas => (4.12, 0.11),
        Body::Juno => (5.19, 0.32),
        Body::Vesta => (3.25, 0.32),
        Body::Chiron => (5.54, 0.15),
        Body::Pholus => (7.07, 0.15),
        _ => return None,
    })
}

/// Apparent visual magnitude of a minor body in the IAU H–G system (Bowell et al. 1989):
/// absolute magnitude `h`, slope parameter `g`, phase angle in degrees, and the distances
/// from the Sun and from the observer in AU. Use it with catalogue values for bodies that
/// are not built in.
pub fn hg_magnitude(h: f64, g: f64, phase_angle: f64, helio_dist: f64, dist: f64) -> f64 {
    let t = (phase_angle.to_radians() / 2.0).tan().abs();
    let phi1 = (-3.33 * t.powf(0.63)).exp();
    let phi2 = (-1.87 * t.powf(1.22)).exp();
    h + 5.0 * (helio_dist * dist).log10() - 2.5 * ((1.0 - g) * phi1 + g * phi2).log10()
}
