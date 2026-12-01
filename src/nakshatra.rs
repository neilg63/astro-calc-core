//! Nakshatras, the lunar mansions of the sidereal zodiac, in the two schemes in use: the 27
//! equal divisions of 13°20′, and the 28 that add Abhijit between Uttara Ashadha and Shravana.
//!
//! Abhijit takes the last quarter of Uttara Ashadha and the first fifteenth of Shravana, so
//! those three are of unequal extent in the 28 scheme: Uttara Ashadha 10°, Abhijit 4°13′20″
//! and Shravana 12°26′40″. The other 25 are the same in both.
//!
//! A nakshatra is identified by the [`Nakshatra`] enum, the same in both schemes; its number
//! depends on the scheme. Display names are left to the caller.

use crate::ayanamsha::Ayanamsha;
use crate::body::Body;
use crate::error::CalcError;
use crate::ingress::{LongitudeCrossing, LongitudeStay};
use crate::spk::{Calc, CalcEngine, Ephemeris};
use crate::time::JdUt;

/// The lunar mansions in the order of the zodiac, Abhijit among them.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
pub enum Nakshatra {
    Ashwini,
    Bharani,
    Krittika,
    Rohini,
    Mrigashira,
    Ardra,
    Punarvasu,
    Pushya,
    Ashlesha,
    Magha,
    PurvaPhalguni,
    UttaraPhalguni,
    Hasta,
    Chitra,
    Swati,
    Vishakha,
    Anuradha,
    Jyeshtha,
    Mula,
    PurvaAshadha,
    UttaraAshadha,
    /// The 28th, counted only in [`NakshatraScheme::WithAbhijit`].
    Abhijit,
    Shravana,
    Dhanishta,
    Shatabhisha,
    PurvaBhadrapada,
    UttaraBhadrapada,
    Revati,
}

impl Nakshatra {
    /// All 28 in the order of the zodiac.
    pub const ALL: [Nakshatra; 28] = [
        Nakshatra::Ashwini,
        Nakshatra::Bharani,
        Nakshatra::Krittika,
        Nakshatra::Rohini,
        Nakshatra::Mrigashira,
        Nakshatra::Ardra,
        Nakshatra::Punarvasu,
        Nakshatra::Pushya,
        Nakshatra::Ashlesha,
        Nakshatra::Magha,
        Nakshatra::PurvaPhalguni,
        Nakshatra::UttaraPhalguni,
        Nakshatra::Hasta,
        Nakshatra::Chitra,
        Nakshatra::Swati,
        Nakshatra::Vishakha,
        Nakshatra::Anuradha,
        Nakshatra::Jyeshtha,
        Nakshatra::Mula,
        Nakshatra::PurvaAshadha,
        Nakshatra::UttaraAshadha,
        Nakshatra::Abhijit,
        Nakshatra::Shravana,
        Nakshatra::Dhanishta,
        Nakshatra::Shatabhisha,
        Nakshatra::PurvaBhadrapada,
        Nakshatra::UttaraBhadrapada,
        Nakshatra::Revati,
    ];

    /// Degrees in one of the 27 equal nakshatras: 13°20′.
    pub const SPAN: f64 = 360.0 / 27.0;
    /// Degrees in a pada, a quarter of an equal nakshatra: 3°20′.
    pub const PADA_SPAN: f64 = 360.0 / 108.0;
    /// Where Abhijit begins: 276°40′, the start of Uttara Ashadha's last quarter.
    pub const ABHIJIT_START: f64 = 20.75 * Self::SPAN;
    /// Where Abhijit ends: 280°53′20″, a fifteenth of the way through Shravana.
    pub const ABHIJIT_END: f64 = (21.0 + 1.0 / 15.0) * Self::SPAN;

    /// Its place among the 27 equal nakshatras, 0 (Ashwini) to 26 (Revati). `None` for Abhijit.
    const fn equal_index(self) -> Option<u8> {
        match self as u8 {
            21 => None,
            i if i < 21 => Some(i),
            i => Some(i - 1),
        }
    }
}

/// Which nakshatras are counted.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
pub enum NakshatraScheme {
    /// The 27 equal divisions of 13°20′.
    #[default]
    Equal,
    /// The 28, with Abhijit from 276°40′ to 280°53′20″.
    WithAbhijit,
}

/// Where a sidereal longitude falls among the nakshatras of a scheme.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct NakshatraPosition {
    pub nakshatra: Nakshatra,
    /// Its number in the scheme, from 1: up to 27, or up to 28 with Abhijit as 22.
    pub num: u8,
    /// The longitude at which it begins, in degrees.
    pub start: f64,
    /// Its extent in degrees: 13°20′ except for the three that Abhijit alters.
    pub span: f64,
    /// Degrees travelled within it.
    pub degrees: f64,
    /// The part of it travelled, from 0.0 up to 1.0: what a dasha's first period is cut by.
    pub fraction: f64,
    /// The pada, 1 to 4: the quarter of 3°20′ the longitude is in, counted within the equal
    /// nakshatra that holds it. It is the same in both schemes, so Abhijit covers the 4th
    /// pada of Uttara Ashadha and the first 53′20″ of Shravana's 1st.
    pub pada: u8,
}

impl NakshatraScheme {
    /// How many nakshatras it counts: 27 or 28.
    pub const fn count(self) -> u8 {
        match self {
            NakshatraScheme::Equal => 27,
            NakshatraScheme::WithAbhijit => 28,
        }
    }

    /// The nakshatra at a place in the scheme, counted from 0 (Ashwini) and wrapping round.
    pub const fn nth(self, index: u32) -> Nakshatra {
        let i = (index % self.count() as u32) as usize;
        match self {
            NakshatraScheme::Equal if i >= 21 => Nakshatra::ALL[i + 1],
            _ => Nakshatra::ALL[i],
        }
    }

    /// A nakshatra's number in the scheme, from 1. `None` for Abhijit among the equal 27.
    pub const fn number(self, nakshatra: Nakshatra) -> Option<u8> {
        match self {
            NakshatraScheme::Equal => match nakshatra.equal_index() {
                Some(i) => Some(i + 1),
                None => None,
            },
            NakshatraScheme::WithAbhijit => Some(nakshatra as u8 + 1),
        }
    }

    /// The longitude at which a nakshatra begins, in degrees. `None` for Abhijit among the
    /// equal 27.
    pub fn start(self, nakshatra: Nakshatra) -> Option<f64> {
        match (self, nakshatra) {
            (NakshatraScheme::Equal, Nakshatra::Abhijit) => None,
            (NakshatraScheme::WithAbhijit, Nakshatra::Abhijit) => Some(Nakshatra::ABHIJIT_START),
            (NakshatraScheme::WithAbhijit, Nakshatra::Shravana) => Some(Nakshatra::ABHIJIT_END),
            _ => nakshatra.equal_index().map(|i| i as f64 * Nakshatra::SPAN),
        }
    }

    /// The longitude at which a nakshatra ends, in degrees: 360 for Revati.
    pub fn end(self, nakshatra: Nakshatra) -> Option<f64> {
        let num = self.number(nakshatra)?;
        if num == self.count() { Some(360.0) } else { self.start(self.nth(num as u32)) }
    }

    /// A nakshatra's extent in degrees.
    pub fn span(self, nakshatra: Nakshatra) -> Option<f64> {
        Some(self.end(nakshatra)? - self.start(nakshatra)?)
    }

    /// Where each nakshatra begins, in order from 0°: the boundaries to hand to
    /// [`Ephemeris::boundary_crossings`] and its kin.
    pub fn boundaries(self) -> Vec<f64> {
        (0..self.count() as u32).filter_map(|i| self.start(self.nth(i))).collect()
    }

    /// Where a sidereal longitude falls. A longitude exactly on a boundary is in the
    /// nakshatra that begins there.
    pub fn at(self, sidereal_lng: f64) -> NakshatraPosition {
        let lng = sidereal_lng.rem_euclid(360.0);
        let index = (0..self.count() as u32).rev().find(|&i| self.start(self.nth(i)).is_some_and(|start| start <= lng)).unwrap_or(0);
        let nakshatra = self.nth(index);
        let start = self.start(nakshatra).unwrap_or(0.0);
        let span = self.span(nakshatra).unwrap_or(Nakshatra::SPAN);
        let degrees = (lng - start).clamp(0.0, span);
        // Multiplying first keeps the quarters exact: 180° is quarter 54 of 108, not 53.99….
        let pada = ((lng * 108.0 / 360.0) as u8).min(107) % 4 + 1;
        NakshatraPosition { nakshatra, num: index as u8 + 1, start, span, degrees, fraction: (degrees / span).clamp(0.0, 1.0), pada }
    }
}

/// A body's passage into a nakshatra.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct NakshatraCrossing {
    /// The nakshatra entered.
    pub nakshatra: Nakshatra,
    /// Its number in the scheme, from 1.
    pub num: u8,
    pub jd: JdUt,
    /// The sidereal longitude of the boundary crossed, in degrees.
    pub lng: f64,
    /// Whether the body was moving forwards. A retrograde body enters a nakshatra at its end.
    pub direct: bool,
    /// The engine that produced the time.
    #[cfg_attr(feature = "serde", serde(default))]
    pub engine: CalcEngine,
}

/// A body's stay in the nakshatra it is in at some moment.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct NakshatraStay {
    pub nakshatra: Nakshatra,
    /// Its number in the scheme, from 1.
    pub num: u8,
    /// How the body last came into it. `None` if that is further back than the search went.
    pub entered: Option<NakshatraCrossing>,
    /// How it next leaves, into the nakshatra named. `None` if that is further ahead than
    /// the search went.
    pub left: Option<NakshatraCrossing>,
}

impl NakshatraScheme {
    fn crossing(self, c: LongitudeCrossing) -> NakshatraCrossing {
        NakshatraCrossing { nakshatra: self.nth(c.into), num: c.into as u8 + 1, jd: c.jd, lng: c.lng, direct: c.direct, engine: c.engine }
    }
}

impl Ephemeris {
    /// The nakshatra a body is in at a moment, from its geocentric longitude on the sidereal
    /// zodiac of `ayanamsha`.
    pub fn nakshatra_at(&self, body: Body, jd: impl Into<JdUt>, scheme: NakshatraScheme, ayanamsha: Ayanamsha) -> Result<Calc<NakshatraPosition>, CalcError> {
        let jd = jd.into().value();
        let lng = self.calc_longitude(body, jd, crate::GeoPos::default(), crate::Perspective::Geocentric, Some(ayanamsha))?.value;
        Ok(self.calc(jd, scheme.at(lng)))
    }

    /// A body's stay in the nakshatra it is in at `jd`: when it last came in and when it
    /// next leaves, each looked for over at most `max_days`. In the 28 scheme the times for
    /// Uttara Ashadha, Abhijit and Shravana follow Abhijit's own boundaries.
    pub fn nakshatra_stay(&self, body: Body, jd: impl Into<JdUt>, scheme: NakshatraScheme, ayanamsha: Ayanamsha, max_days: f64) -> Result<NakshatraStay, CalcError> {
        let stay: LongitudeStay = self.boundary_stay(body, jd, &scheme.boundaries(), Some(ayanamsha), max_days)?.expect("a scheme has 27 or 28 boundaries");
        Ok(NakshatraStay {
            nakshatra: scheme.nth(stay.division),
            num: stay.division as u8 + 1,
            entered: stay.entered.map(|c| scheme.crossing(c)),
            left: stay.left.map(|c| scheme.crossing(c)),
        })
    }

    /// The next `count` nakshatras a body enters after `jd`, in order; fewer if the rest lie
    /// more than `max_days` on or beyond the end of the ephemeris. A retrograde body's
    /// re-entries count among them.
    pub fn next_nakshatras(
        &self,
        body: Body,
        jd: impl Into<JdUt>,
        count: usize,
        scheme: NakshatraScheme,
        ayanamsha: Ayanamsha,
        max_days: f64,
    ) -> Result<Vec<NakshatraCrossing>, CalcError> {
        let crossings = self.next_boundary_crossings(body, jd, count, &scheme.boundaries(), Some(ayanamsha), max_days)?;
        Ok(crossings.into_iter().map(|c| scheme.crossing(c)).collect())
    }

    /// Every nakshatra a body enters between two times, in order.
    pub fn nakshatras(&self, body: Body, from: impl Into<JdUt>, to: impl Into<JdUt>, scheme: NakshatraScheme, ayanamsha: Ayanamsha) -> Result<Vec<NakshatraCrossing>, CalcError> {
        let crossings = self.boundary_crossings(body, from, to, &scheme.boundaries(), Some(ayanamsha))?;
        Ok(crossings.into_iter().map(|c| scheme.crossing(c)).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_two_schemes_differ_only_around_abhijit() {
        let (equal, with) = (NakshatraScheme::Equal, NakshatraScheme::WithAbhijit);
        assert_eq!((equal.count(), with.count()), (27, 28));
        assert_eq!((equal.boundaries().len(), with.boundaries().len()), (27, 28));
        assert_eq!((equal.nth(21), with.nth(21), with.nth(22), equal.nth(26), with.nth(27)), (Nakshatra::Shravana, Nakshatra::Abhijit, Nakshatra::Shravana, Nakshatra::Revati, Nakshatra::Revati));
        assert_eq!((equal.number(Nakshatra::Abhijit), with.number(Nakshatra::Abhijit)), (None, Some(22)));
        assert_eq!((equal.number(Nakshatra::Shravana), with.number(Nakshatra::Shravana)), (Some(22), Some(23)));
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        // 276°40′ and 280°53′20″.
        assert!(near(Nakshatra::ABHIJIT_START, 276.0 + 40.0 / 60.0) && near(Nakshatra::ABHIJIT_END, 280.0 + 53.0 / 60.0 + 20.0 / 3600.0));
        assert!(near(with.span(Nakshatra::UttaraAshadha).unwrap(), 10.0));
        assert!(near(with.span(Nakshatra::Abhijit).unwrap(), 4.0 + 13.0 / 60.0 + 20.0 / 3600.0));
        assert!(near(with.span(Nakshatra::Shravana).unwrap(), 12.0 + 26.0 / 60.0 + 40.0 / 3600.0));
        assert!(near(with.end(Nakshatra::Revati).unwrap(), 360.0) && near(equal.end(Nakshatra::Revati).unwrap(), 360.0));
        // Every other nakshatra has the same bounds in both; the spans of each fill the circle.
        for n in Nakshatra::ALL {
            if !matches!(n, Nakshatra::UttaraAshadha | Nakshatra::Abhijit | Nakshatra::Shravana) {
                assert_eq!((equal.start(n), equal.end(n)), (with.start(n), with.end(n)), "{n:?}");
                assert!(near(equal.span(n).unwrap(), Nakshatra::SPAN));
            }
        }
        for scheme in [equal, with] {
            let total: f64 = (0..scheme.count() as u32).map(|i| scheme.span(scheme.nth(i)).unwrap()).sum();
            assert!(near(total, 360.0));
        }
    }

    #[test]
    fn longitudes_fall_in_the_right_nakshatra() {
        let (equal, with) = (NakshatraScheme::Equal, NakshatraScheme::WithAbhijit);
        // 278°: Uttara Ashadha among the 27, Abhijit among the 28; the pada is the same.
        let (a, b) = (equal.at(278.0), with.at(278.0));
        assert_eq!((a.nakshatra, a.num, a.pada), (Nakshatra::UttaraAshadha, 21, 4));
        assert_eq!((b.nakshatra, b.num, b.pada), (Nakshatra::Abhijit, 22, 4));
        assert!((b.degrees - (278.0 - Nakshatra::ABHIJIT_START)).abs() < 1e-9 && (b.fraction - b.degrees / b.span).abs() < 1e-12);
        // 280°30′: Shravana among the 27, still Abhijit among the 28.
        assert_eq!((equal.at(280.5).nakshatra, with.at(280.5).nakshatra), (Nakshatra::Shravana, Nakshatra::Abhijit));
        assert_eq!((equal.at(281.0).num, with.at(281.0).num, with.at(281.0).nakshatra), (22, 23, Nakshatra::Shravana));
        // A boundary belongs to the nakshatra that begins there, in both schemes.
        for scheme in [equal, with] {
            for (i, start) in scheme.boundaries().into_iter().enumerate() {
                let found = scheme.at(start);
                assert_eq!((found.nakshatra, found.num as usize, found.degrees), (scheme.nth(i as u32), i + 1, 0.0), "{scheme:?} {start}");
            }
            assert_eq!(scheme.at(-0.5).nakshatra, Nakshatra::Revati);
            assert_eq!(scheme.at(360.0).nakshatra, Nakshatra::Ashwini);
        }
        // Half-way through Ashwini, in its third pada.
        let p = equal.at(Nakshatra::SPAN / 2.0 + 0.01);
        assert!((p.fraction - 0.50075).abs() < 1e-9 && p.pada == 3);
        assert_eq!(equal.at(180.0).pada, 3);
    }
}
