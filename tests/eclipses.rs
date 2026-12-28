//! Eclipses of the Sun and the Moon against the published circumstances of recent ones,
//! and bodies crossing the Sun as seen from the Earth, the Moon and the planets.

mod common;

use astro_calc_core::*;

fn eph() -> Option<Ephemeris> {
    common::planetary()
}

/// 2022-01-01 to 2025-01-01, as UT Julian Days.
const SPAN: (f64, f64) = (2_459_580.5, 2_460_676.5);

fn jd_of(day: f64, h: f64, m: f64, s: f64) -> f64 {
    day + (h + m / 60.0 + s / 3600.0) / 24.0
}

/// The eclipses of three years against NASA's catalogue values (Espenak): kind, the time of
/// the greatest in UT, gamma and magnitude. Times agree within a few seconds and gamma to
/// the fourth decimal. Lunar magnitudes are not compared closely: the catalogue enlarges the
/// Earth's shadow by Danjon's rule, this by the traditional fiftieth.
#[test]
fn three_years_of_eclipses_match_the_catalogue() {
    let Some(eph) = eph() else { return };
    let found = EclipseSearch::new(&eph, EclipseChoice::All).between(SPAN.0, SPAN.1).unwrap();
    let kinds: Vec<&str> = found
        .iter()
        .map(|e| match e {
            Eclipse::Solar(e) => e.kind.key(),
            Eclipse::Lunar(e) => e.kind.key(),
        })
        .collect();
    assert_eq!(kinds, ["partial", "total", "partial", "total", "hybrid", "penumbral", "annular", "partial", "penumbral", "total", "partial", "annular"]);
    assert!(found.windows(2).all(|w| w[0].greatest() < w[1].greatest()));

    // (0h of the day, time of the greatest in UT, gamma, magnitude)
    let solar = [
        (2_459_877.5, (11.0, 0.0, 9.0), 1.0701, 0.8623),   // 2022-10-25, partial
        (2_460_054.5, (4.0, 16.0, 47.0), -0.3952, 1.0132), // 2023-04-20, hybrid
        (2_460_231.5, (17.0, 59.0, 31.0), 0.3753, 0.9520), // 2023-10-14, annular
        (2_460_408.5, (18.0, 17.0, 20.0), 0.3431, 1.0566), // 2024-04-08, total
    ];
    for (day, (h, m, sec), gamma, magnitude) in solar {
        let e = found.iter().find_map(|e| if let Eclipse::Solar(e) = e { ((e.greatest - day - 0.5).abs() < 0.5).then_some(*e) } else { None }).unwrap();
        assert!((e.greatest - jd_of(day, h, m, sec)).abs() < 20.0 / 86_400.0, "{e:?}");
        assert!((e.gamma - gamma).abs() < 0.0005, "{e:?}");
        assert!((e.magnitude - magnitude).abs() < 0.002, "{e:?}");
    }
    // The total eclipse of 2024 was greatest over Mexico, near 25.3° N, 104.1° W.
    let Eclipse::Solar(total) = found[9] else { panic!() };
    assert!(total.central && (total.place.lat - 25.3).abs() < 0.1 && (total.place.lng + 104.1).abs() < 0.1, "{total:?}");

    // (0h of the day, time of the greatest in UT, gamma)
    let lunar = [
        (2_459_891.5, (10.0, 59.0, 11.0), 0.2570),  // 2022-11-08, total
        (2_460_069.5, (17.0, 22.0, 52.0), -1.0350), // 2023-05-05, penumbral
        (2_460_245.5, (20.0, 14.0, 5.0), 0.9472),   // 2023-10-28, partial
    ];
    for (day, (h, m, sec), gamma) in lunar {
        let e = found.iter().find_map(|e| if let Eclipse::Lunar(e) = e { ((e.greatest - day - 0.5).abs() < 0.5).then_some(*e) } else { None }).unwrap();
        assert!((e.greatest - jd_of(day, h, m, sec)).abs() < 30.0 / 86_400.0, "{e:?}");
        assert!((e.gamma - gamma).abs() < 0.0005, "{e:?}");
    }
    // The total lunar eclipse of 2022-11-08: umbral magnitude 1.359 in the catalogue, totality 85 minutes.
    let Eclipse::Lunar(total) = found[3] else { panic!() };
    assert!((total.umbral_magnitude - 1.359).abs() < 0.01 && (total.penumbral_magnitude - 2.414).abs() < 0.04, "{total:?}");
    let (second, third) = total.total.unwrap();
    assert!(((third - second) * 1440.0 - 85.0).abs() < 1.5);
    let ((p1, p4), (u1, u4)) = (total.penumbral.unwrap(), total.partial.unwrap());
    assert!(p1 < u1 && u1 < second && second < total.greatest && total.greatest < third && third < u4 && u4 < p4);
    // A penumbral eclipse has no umbral contacts.
    let Eclipse::Lunar(penumbral) = found[5] else { panic!() };
    assert!(penumbral.umbral_magnitude < 0.0 && penumbral.partial.is_none() && penumbral.total.is_none() && penumbral.penumbral.is_some());
}

#[test]
fn a_search_can_be_for_one_kind_or_a_number_of_eclipses() {
    let Some(eph) = eph() else { return };
    let all = EclipseSearch::new(&eph, EclipseChoice::All).between(SPAN.0, SPAN.1).unwrap();
    let solar = EclipseSearch::new(&eph, EclipseChoice::Solar).between(SPAN.0, SPAN.1).unwrap();
    let lunar = EclipseSearch::new(&eph, EclipseChoice::Lunar).between(SPAN.0, SPAN.1).unwrap();
    assert_eq!((solar.len(), lunar.len(), all.len()), (6, 6, 12));
    assert!(solar.iter().all(|e| matches!(e, Eclipse::Solar(_))) && lunar.iter().all(|e| matches!(e, Eclipse::Lunar(_))));
    let next = EclipseSearch::new(&eph, EclipseChoice::All).next(SPAN.0, 5).unwrap();
    assert_eq!(next, all[..5]);
    assert_eq!(EclipseSearch::new(&eph, EclipseChoice::Lunar).next(SPAN.0, 9).unwrap().len(), 9);
    assert_eq!(EclipseChoice::parse(Some("Lunar")), Ok(EclipseChoice::Lunar));
    assert!(EclipseChoice::parse(Some("both")).is_err());
}

/// The total eclipse of 2024-04-08 from Dallas, where totality ran from about 18:40:43 to
/// 18:44:35 UT, and from places that saw less of it or none.
#[test]
fn a_solar_eclipse_as_one_place_sees_it() {
    let Some(eph) = eph() else { return };
    let Eclipse::Solar(eclipse) = EclipseSearch::new(&eph, EclipseChoice::Solar).between(2_460_400.0, 2_460_420.0).unwrap()[0] else { panic!() };
    let dallas = eclipse.seen_from(&eph, GeoPos::new(32.7767, -96.797, 130.0).unwrap()).unwrap().unwrap();
    assert_eq!(dallas.kind, SolarEclipseType::Total);
    assert!(dallas.magnitude > 1.0 && dallas.obscuration == 1.0 && dallas.greatest.alt > 60.0);
    let (second, third) = dallas.central.unwrap();
    let day = 2_460_408.5;
    assert!((second.jd - jd_of(day, 18.0, 40.0, 43.0)).abs() < 5.0 / 86_400.0 && (third.jd - jd_of(day, 18.0, 44.0, 35.0)).abs() < 5.0 / 86_400.0, "{dallas:?}");
    assert!(dallas.start.jd < second.jd && third.jd < dallas.end.jd);
    assert!((dallas.start.jd - jd_of(day, 17.0, 23.0, 18.0)).abs() < 30.0 / 86_400.0, "{dallas:?}");
    // The Sun had set on London before the Moon reached it, and it was night in Sydney.
    assert_eq!(eclipse.seen_from(&eph, GeoPos::new(51.5, -0.12, 0.0).unwrap()).unwrap(), None);
    assert_eq!(eclipse.seen_from(&eph, GeoPos::new(-33.87, 151.21, 0.0).unwrap()).unwrap(), None);
    // New York had a deep partial eclipse, about nine tenths of the Sun's diameter.
    let new_york = eclipse.seen_from(&eph, GeoPos::new(40.7128, -74.006, 10.0).unwrap()).unwrap().unwrap();
    assert!(new_york.kind == SolarEclipseType::Partial && new_york.central.is_none() && (new_york.magnitude - 0.91).abs() < 0.02, "{new_york:?}");
    assert!(new_york.obscuration > 0.85 && new_york.obscuration < new_york.magnitude);
}

fn utc(day: f64, h: f64, m: f64, s: f64) -> f64 {
    jd_of(day, h, m, s)
}

/// The transits of Mercury of 2019-11-11 and Venus of 2012-06-06 from the centre of the
/// Earth, against the published geocentric circumstances.
#[test]
fn transits_of_mercury_and_venus_from_the_earth() {
    let Some(eph) = eph() else { return };
    let search = TransitSearch::new(&eph, Perspective::Geocentric).unwrap();
    assert_eq!(search.bodies(), [Body::Mercury, Body::Venus]);
    // 2000-01-01 to 2020-01-01: Mercury crossed in 2003, 2006, 2016 and 2019, Venus in 2004 and 2012.
    let found = search.between(&search.bodies(), 2_451_544.5, 2_458_849.5).unwrap();
    let list: Vec<(Body, i32)> = found.iter().map(|t| (t.body, ((t.greatest - 2_451_544.5) / 365.25).floor() as i32 + 2000)).collect();
    assert_eq!(list, [(Body::Mercury, 2003), (Body::Venus, 2004), (Body::Mercury, 2006), (Body::Venus, 2012), (Body::Mercury, 2016), (Body::Mercury, 2019)]);
    for t in &found {
        assert!(t.vantage == Perspective::Geocentric && !t.is_eclipse() && t.is_complete() && (t.kind_key(), t.type_key()) == ("transit", "full"), "{t:?}");
        let ((c1, c4), (c2, c3)) = (t.outer.unwrap(), t.inner.unwrap());
        assert!(c1 < c2 && c2 < t.greatest && t.greatest < c3 && c3 < c4, "{t:?}");
    }
    // Mercury, 2019-11-11: greatest 15:19:48 UT at 75.9", contacts 12:35:27 and 18:04:14.
    let mercury = found[5];
    let day = 2_458_798.5;
    assert!((mercury.greatest - utc(day, 15.0, 19.0, 48.0)).abs() < 30.0 / 86_400.0, "{mercury:?}");
    assert!((mercury.separation * 3600.0 - 75.9).abs() < 1.0, "{mercury:?}");
    let (c1, c4) = mercury.outer.unwrap();
    assert!((c1 - utc(day, 12.0, 35.0, 27.0)).abs() < 30.0 / 86_400.0 && (c4 - utc(day, 18.0, 4.0, 14.0)).abs() < 30.0 / 86_400.0, "{mercury:?}");
    // Its disc is 10" across on a Sun of 32': a 194th of the diameter.
    assert!((mercury.magnitude() - 1.0 / 194.0).abs() < 0.0002 && (mercury.obscuration() - mercury.magnitude().powi(2)).abs() < 1e-9);
    // Venus, 2012-06-06: greatest 01:29:36 UT at 554.4", on the Sun from 22:09:38 the day before to 04:49:35.
    let venus = found[3];
    let day = 2_456_084.5;
    assert!((venus.greatest - utc(day, 1.0, 29.0, 36.0)).abs() < 30.0 / 86_400.0 && (venus.separation * 3600.0 - 554.4).abs() < 1.5, "{venus:?}");
    let (c1, c4) = venus.outer.unwrap();
    assert!((c1 - utc(day - 1.0, 22.0, 9.0, 38.0)).abs() < 40.0 / 86_400.0 && (c4 - utc(day, 4.0, 49.0, 35.0)).abs() < 40.0 / 86_400.0, "{venus:?}");
    assert!((venus.magnitude() - 0.0306).abs() < 0.0005);
    // The next few from 2020: Mercury in 2032 and 2039.
    let next = search.next(&[Body::Mercury], 2_458_849.5, 2, 2_458_849.5 + 36_525.0).unwrap();
    assert_eq!(next.len(), 2);
    assert!((next[0].greatest - 2_463_549.87).abs() < 0.5 && (next[1].greatest - 2_466_099.87).abs() < 0.5, "{next:?}");
}

#[test]
fn crossings_of_the_sun_from_other_worlds() {
    let Some(eph) = eph() else { return };
    // From Mars the Earth and the Moon crossed the Sun together on 1984-05-11, and will on 2084-11-10.
    let mars = TransitSearch::new(&eph, Perspective::Areocentric).unwrap();
    assert_eq!(mars.bodies(), [Body::Mercury, Body::Venus, Body::Earth, Body::Moon]);
    let earth = mars.between(&[Body::Earth, Body::Moon], 2_444_239.5, 2_484_050.5).unwrap();
    let days: Vec<(Body, f64)> = earth.iter().map(|t| (t.body, (t.greatest - 0.5).floor() + 0.5)).collect();
    assert!(days.contains(&(Body::Earth, 2_445_831.5)) && days.contains(&(Body::Earth, 2_482_539.5)), "{days:?}");
    assert!(days.iter().filter(|(body, _)| *body == Body::Moon).count() >= 2, "{days:?}");
    assert!(earth.iter().all(|t| t.kind_key() == "transit" && t.outer.is_some()));
    // Mercury crosses the Sun far more often from Mars than from the Earth.
    let century = (2_451_544.5, 2_451_544.5 + 36_525.0);
    let from_mars = mars.between(&[Body::Mercury], century.0, century.1).unwrap().len();
    let from_earth = TransitSearch::new(&eph, Perspective::Geocentric).unwrap().between(&[Body::Mercury], century.0, century.1).unwrap().len();
    assert_eq!(from_earth, 14);
    assert!(from_mars > from_earth, "{from_mars}");

    // From the Moon the Earth hides the Sun whenever the Moon is in the Earth's shadow:
    // the total lunar eclipse of 2022-11-08 is a total eclipse of the Sun there.
    let moon = TransitSearch::new(&eph, Perspective::Selenocentric).unwrap();
    assert_eq!(moon.bodies(), [Body::Mercury, Body::Venus, Body::Earth]);
    let year = moon.between(&[Body::Earth], 2_459_580.5, 2_459_945.5).unwrap();
    assert_eq!(year.len(), 2, "{year:?}");
    let november = year[1];
    assert!((november.kind_key(), november.type_key()) == ("eclipse", "total") && november.magnitude() > 1.0 && november.obscuration() == 1.0, "{november:?}");
    let Eclipse::Lunar(lunar) = EclipseSearch::new(&eph, EclipseChoice::Lunar).between(2_459_880.5, 2_459_900.5).unwrap()[0] else { panic!() };
    assert!((november.greatest - lunar.greatest).abs() < 120.0 / 86_400.0, "{november:?} {lunar:?}");
    let (hidden, shown) = november.inner.unwrap();
    // The Moon's centre is in the umbra for longer than the whole Moon is: between totality's 85 minutes and the 220 of the partial phase.
    let minutes = (shown - hidden) * 1440.0;
    assert!(minutes > 85.0 && minutes < 220.0, "{minutes}");
    // The Moon sees the transits of Mercury the Earth does, within the hour.
    let mercury = moon.between(&[Body::Mercury], 2_458_780.5, 2_458_810.5).unwrap();
    assert!(mercury.len() == 1 && (mercury[0].greatest - 2_458_799.14).abs() < 0.05, "{mercury:?}");

    // Nothing crosses the Sun from Mercury, and there is no search from the Sun or from a place on the Earth.
    let mercury = TransitSearch::new(&eph, Perspective::Hermeocentric).unwrap();
    assert!(mercury.bodies().is_empty() && mercury.between(&[Body::Venus], century.0, century.0 + 3650.0).unwrap().is_empty());
    for nowhere in [Perspective::Heliocentric, Perspective::Barycentric, Perspective::Topocentric] {
        assert!(TransitSearch::new(&eph, nowhere).is_none());
    }
    // From Saturn every planet within it can, Jupiter very seldom.
    let saturn = TransitSearch::new(&eph, Perspective::Cronocentric).unwrap();
    assert_eq!(saturn.bodies().len(), 6);
    let inner = saturn.between(&[Body::Mercury, Body::Venus, Body::Mars], century.0, century.0 + 7305.0).unwrap();
    assert!(!inner.is_empty() && inner.iter().all(|t| !t.is_eclipse() && t.sun_radius < 0.04), "{inner:?}");
}

#[test]
fn the_last_few_before_a_date() {
    let Some(eph) = eph() else { return };
    let search = EclipseSearch::new(&eph, EclipseChoice::All);
    let all = search.between(SPAN.0, SPAN.1).unwrap();
    // The three before 2024-01-01 are the 6th to the 8th of the twelve; with those after, they run on without a gap.
    let mid = 2_460_310.5;
    let before = search.previous(mid, 3).unwrap();
    assert_eq!(before, all[5..8]);
    assert_eq!(search.next(mid, 2).unwrap(), all[8..10]);
    assert_eq!(search.previous(mid, 30).unwrap().len(), 30);
    // Mercury last crossed the Sun, from the Earth, in 2019 and 2016.
    let transits = TransitSearch::new(&eph, Perspective::Geocentric).unwrap();
    let last = transits.previous(&[Body::Mercury, Body::Venus], 2_461_402.5, 2, 2_461_402.5 - 36_525.0).unwrap();
    assert_eq!(last.len(), 2);
    assert!((last[0].greatest - 2_457_518.12).abs() < 0.1 && (last[1].greatest - 2_458_799.14).abs() < 0.1, "{last:?}");
    // No further back than asked.
    assert!(transits.previous(&[Body::Venus], 2_461_402.5, 2, 2_461_402.5 - 3_652.5).unwrap().is_empty());
}
