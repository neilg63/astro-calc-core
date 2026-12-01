//! Paired charts: one moment and place made from two people's births.
//!
//! Both definitions take the mean of the two date-times. They differ in the place:
//!
//! * [`PairedMidpoint::Midpoint`]: the mean latitude and the mean longitude.
//! * [`PairedMidpoint::MeanTimeSpace`]: halfway along the shortest path on a sphere.
//!
//! The two places can be far apart. For births at 56°N 4°W and 22.5°N 88°E the first gives
//! 39.25°N 42°E and the second about 48.74°N 56.29°E.

use std::fmt;
use std::str::FromStr;

use crate::bulk::ChartInput;
use crate::geo::GeoPos;
use crate::time::JdUt;

/// How the moment and place between two births are defined.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
pub enum PairedMidpoint {
    /// Mean date-time, mean latitude and mean longitude ([`GeoPos::mean`]). The longitudes
    /// are averaged as plain numbers, with no wrapping at the 180° meridian.
    #[default]
    Midpoint,
    /// Mean date-time, and the place halfway along the great-circle path between the two
    /// places ([`GeoPos::great_circle_midpoint`]). Undefined for antipodal places.
    MeanTimeSpace,
}

impl PairedMidpoint {
    pub const ALL: [PairedMidpoint; 2] = [PairedMidpoint::Midpoint, PairedMidpoint::MeanTimeSpace];

    /// The option value: `midpoint` or `mean_time_space`.
    pub const fn key(self) -> &'static str {
        match self {
            PairedMidpoint::Midpoint => "midpoint",
            PairedMidpoint::MeanTimeSpace => "mean_time_space",
        }
    }

    /// The moment and place between two births. `None` only for
    /// [`MeanTimeSpace`](Self::MeanTimeSpace) with antipodal places.
    pub fn between(self, a: (JdUt, GeoPos), b: (JdUt, GeoPos)) -> Option<(JdUt, GeoPos)> {
        let geo = match self {
            PairedMidpoint::Midpoint => a.1.mean(&b.1),
            PairedMidpoint::MeanTimeSpace => a.1.great_circle_midpoint(&b.1)?,
        };
        Some((a.0.mean(b.0), geo))
    }

    /// As [`between`](Self::between), for two bulk records; `key` labels the result.
    pub fn of_charts<K, A, B>(self, key: K, a: &ChartInput<A>, b: &ChartInput<B>) -> Option<ChartInput<K>> {
        self.between((a.jd, a.geo), (b.jd, b.geo)).map(|(jd, geo)| ChartInput { key, jd, geo })
    }
}

impl fmt::Display for PairedMidpoint {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.key())
    }
}

impl FromStr for PairedMidpoint {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let s = s.trim();
        Self::ALL.into_iter().find(|m| m.key() == s).ok_or_else(|| format!("unknown paired midpoint: {s}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn geo(lat: f64, lng: f64) -> GeoPos {
        GeoPos::new(lat, lng, 0.0).unwrap()
    }

    fn assert_close(got: f64, want: f64, tol: f64) {
        assert!((got - want).abs() < tol, "got {got}, want {want}");
    }

    /// Angular separation in degrees, by the haversine formula (independent of the
    /// vector method under test).
    fn separation(a: &GeoPos, b: &GeoPos) -> f64 {
        let (la, lb) = (a.lat.to_radians(), b.lat.to_radians());
        let h = ((lb - la) / 2.0).sin().powi(2) + la.cos() * lb.cos() * ((b.lng - a.lng).to_radians() / 2.0).sin().powi(2);
        (2.0 * h.sqrt().asin()).to_degrees()
    }

    // The example from the requirement: 56°N 4°W and 22.5°N 88°E.
    const A: (f64, f64) = (56.0, -4.0);
    const B: (f64, f64) = (22.5, 88.0);

    #[test]
    fn mean_lat_lng_of_the_example() {
        let m = geo(A.0, A.1).mean(&geo(B.0, B.1));
        assert_close(m.lat, 39.25, 1e-12);
        assert_close(m.lng, 42.0, 1e-12);
    }

    #[test]
    fn great_circle_midpoint_of_the_example() {
        let (a, b) = (geo(A.0, A.1), geo(B.0, B.1));
        let m = a.great_circle_midpoint(&b).unwrap();
        // reference from the standard midpoint formula:
        // lat = atan2(sin φ1 + sin φ2, √((cos φ1 + Bx)² + By²)), lng = λ1 + atan2(By, cos φ1 + Bx)
        assert_close(m.lat, 48.737_889_74, 1e-7);
        assert_close(m.lng, 56.285_983_29, 1e-7);
        // equidistant from both, and on the shortest path between them
        let (da, db) = (separation(&a, &m), separation(&m, &b));
        assert_close(da, db, 1e-9);
        assert_close(da + db, separation(&a, &b), 1e-9);
    }

    #[test]
    fn the_two_definitions_differ_clearly_for_the_example() {
        let (a, b) = (geo(A.0, A.1), geo(B.0, B.1));
        let mean = a.mean(&b);
        let mid = a.great_circle_midpoint(&b).unwrap();
        assert!(mid.lat - mean.lat > 9.0, "great-circle midpoint is over 9° further north");
        assert!(mid.lng - mean.lng > 14.0, "and over 14° further east");
        assert!(separation(&mean, &mid) > 13.0);
    }

    #[test]
    fn both_definitions_share_the_mean_date_time() {
        let a = (JdUt(2_443_121.25), geo(A.0, A.1));
        let b = (JdUt(2_440_408.75), geo(B.0, B.1));
        let (jd1, g1) = PairedMidpoint::Midpoint.between(a, b).unwrap();
        let (jd2, g2) = PairedMidpoint::MeanTimeSpace.between(a, b).unwrap();
        assert_eq!(jd1, JdUt(2_441_765.0));
        assert_eq!(jd1, jd2);
        assert_eq!(g1, a.1.mean(&b.1));
        assert_eq!(g2, a.1.great_circle_midpoint(&b.1).unwrap());
        // order of the two people does not matter
        assert_eq!(PairedMidpoint::Midpoint.between(b, a).unwrap().0, jd1);
        let g2r = PairedMidpoint::MeanTimeSpace.between(b, a).unwrap().1;
        assert_close(g2r.lat, g2.lat, 1e-12);
        assert_close(g2r.lng, g2.lng, 1e-12);
    }

    #[test]
    fn mean_longitude_does_not_wrap_but_great_circle_does() {
        let (a, b) = (geo(10.0, 170.0), geo(20.0, -170.0));
        let mean = a.mean(&b);
        assert_close(mean.lat, 15.0, 1e-12);
        assert_close(mean.lng, 0.0, 1e-12);
        let mid = a.great_circle_midpoint(&b).unwrap();
        assert_close(mid.lat, 15.220_616_74, 1e-7);
        assert_close(mid.lng, 179.763_166_48, 1e-7);
    }

    #[test]
    fn great_circle_simple_cases() {
        let m = geo(0.0, 0.0).great_circle_midpoint(&geo(0.0, 90.0)).unwrap();
        assert_close(m.lat, 0.0, 1e-12);
        assert_close(m.lng, 45.0, 1e-12);
        // same place
        let p = geo(56.0, -4.0);
        let m = p.great_circle_midpoint(&p).unwrap();
        assert_close(m.lat, 56.0, 1e-12);
        assert_close(m.lng, -4.0, 1e-12);
        // same meridian over the pole: 60°N 0° and 60°N 180° meet at the pole
        let m = geo(60.0, 0.0).great_circle_midpoint(&geo(60.0, 180.0)).unwrap();
        assert_close(m.lat, 90.0, 1e-9);
        assert_eq!(m.lng, 0.0);
        // altitude is averaged
        let m = GeoPos::new(0.0, 0.0, 100.0).unwrap().great_circle_midpoint(&GeoPos::new(0.0, 10.0, 300.0).unwrap()).unwrap();
        assert_close(m.alt, 200.0, 1e-12);
    }

    #[test]
    fn antipodal_places_have_no_great_circle_midpoint() {
        assert_eq!(geo(56.0, -4.0).great_circle_midpoint(&geo(-56.0, 176.0)), None);
        assert_eq!(geo(90.0, 0.0).great_circle_midpoint(&geo(-90.0, 0.0)), None);
        assert_eq!(geo(0.0, 0.0).great_circle_midpoint(&geo(0.0, 180.0)), None);
        // nearly antipodal still works
        assert!(geo(56.0, -4.0).great_circle_midpoint(&geo(-56.0, 175.9)).is_some());
        // the plain mean is always defined, and only the mean-time-space pairing fails
        let a = (JdUt(2_443_121.0), geo(56.0, -4.0));
        let b = (JdUt(2_440_408.0), geo(-56.0, 176.0));
        assert!(PairedMidpoint::Midpoint.between(a, b).is_some());
        assert!(PairedMidpoint::MeanTimeSpace.between(a, b).is_none());
    }

    #[test]
    fn keys_are_snake_case_and_round_trip() {
        assert_eq!(PairedMidpoint::Midpoint.key(), "midpoint");
        assert_eq!(PairedMidpoint::MeanTimeSpace.key(), "mean_time_space");
        for m in PairedMidpoint::ALL {
            assert_eq!(m.key().parse::<PairedMidpoint>().unwrap(), m);
            assert_eq!(m.to_string(), m.key());
        }
        assert!("mean-time-space".parse::<PairedMidpoint>().is_err());
    }

    #[cfg(feature = "serde")]
    #[test]
    fn serde_uses_the_same_keys() {
        for m in PairedMidpoint::ALL {
            assert_eq!(serde_json::to_string(&m).unwrap(), format!("\"{}\"", m.key()));
            assert_eq!(serde_json::from_str::<PairedMidpoint>(&format!("\"{}\"", m.key())).unwrap(), m);
        }
    }

    #[test]
    fn of_charts_carries_the_key() {
        let a = ChartInput::new("a", 2_443_121.25, geo(A.0, A.1));
        let b = ChartInput::new("b", 2_440_408.75, geo(B.0, B.1));
        let m = PairedMidpoint::MeanTimeSpace.of_charts("a+b", &a, &b).unwrap();
        assert_eq!(m.key, "a+b");
        assert_eq!(m.jd, JdUt(2_441_765.0));
        assert_close(m.geo.lat, 48.737_889_74, 1e-7);
    }
}
