//! Observer location.

use std::fmt;
use std::str::FromStr;

use crate::error::GeoError;
use crate::math::{Vec3, add, norm};

/// Geographic position of an observer: degrees (north and east positive) and metres.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct GeoPos {
    pub lat: f64,
    pub lng: f64,
    pub alt: f64,
}

impl GeoPos {
    /// Creates a validated position.
    pub fn new(lat: f64, lng: f64, alt: f64) -> Result<Self, GeoError> {
        if !(-90.0..=90.0).contains(&lat) {
            return Err(GeoError::Latitude(lat));
        }
        if !(-180.0..=180.0).contains(&lng) {
            return Err(GeoError::Longitude(lng));
        }
        if !alt.is_finite() {
            return Err(GeoError::Altitude(alt));
        }
        Ok(Self { lat, lng, alt })
    }

    /// Local mean solar time offset from UT in seconds (1° = 240 s), as used for weekday
    /// calculations by `julian_day_converter`.
    pub fn solar_offset_secs(&self) -> i32 {
        (self.lng * 240.0).round() as i32
    }

    /// The place whose latitude, longitude and altitude are each the arithmetic mean of the
    /// two places'.
    ///
    /// The longitudes are averaged as plain numbers in `-180..=180`, with no wrapping at
    /// the 180° meridian: 170°E and 170°W give 0°, not 180°. This is not a point on the
    /// shortest path between the places; see [`great_circle_midpoint`](Self::great_circle_midpoint).
    pub fn mean(&self, other: &GeoPos) -> GeoPos {
        GeoPos {
            lat: (self.lat + other.lat) / 2.0,
            lng: (self.lng + other.lng) / 2.0,
            alt: (self.alt + other.alt) / 2.0,
        }
    }

    /// The place halfway along the shortest (great-circle) path between two places, on a
    /// spherical Earth. Altitude is the mean of the two altitudes.
    ///
    /// The midpoint is the direction of the sum of the two places' unit vectors. Returns
    /// `None` for antipodal places (within about 0.2 arcseconds), where every great circle
    /// through one passes through the other and no single midpoint exists. Longitude is in
    /// `(-180, 180]`; it is 0 when the midpoint is a pole.
    pub fn great_circle_midpoint(&self, other: &GeoPos) -> Option<GeoPos> {
        let sum = add(self.unit_vector(), other.unit_vector());
        // |sum| = 2·cos(half the angular separation): zero for antipodal places
        if norm(sum) < 1e-6 {
            return None;
        }
        let equatorial = sum[0].hypot(sum[1]);
        let lat = sum[2].atan2(equatorial).to_degrees();
        let lng = if equatorial < 1e-12 { 0.0 } else { sum[1].atan2(sum[0]).to_degrees() };
        Some(GeoPos { lat, lng, alt: (self.alt + other.alt) / 2.0 })
    }

    /// Unit vector of the place on a sphere: x towards 0°N 0°E, z towards the north pole.
    fn unit_vector(&self) -> Vec3 {
        let (sin_lat, cos_lat) = self.lat.to_radians().sin_cos();
        let (sin_lng, cos_lng) = self.lng.to_radians().sin_cos();
        [cos_lat * cos_lng, cos_lat * sin_lng, sin_lat]
    }
}

/// Parses the API's `loc` format: `lat,lng` or `lat,lng,alt`.
impl FromStr for GeoPos {
    type Err = GeoError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let parts: Vec<f64> = s
            .split(',')
            .map(|p| p.trim().parse::<f64>())
            .collect::<Result<_, _>>()
            .map_err(|_| GeoError::Format(s.to_string()))?;
        match parts.as_slice() {
            [lat, lng] => Self::new(*lat, *lng, 0.0),
            [lat, lng, alt] => Self::new(*lat, *lng, *alt),
            _ => Err(GeoError::Format(s.to_string())),
        }
    }
}

impl fmt::Display for GeoPos {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{},{},{}", self.lat, self.lng, self.alt)
    }
}
