//! Solar noon, apparent solar time, the equation of time, and a day's Sun and Moon transits.

mod common;

use astro_calc_core::*;

fn eph() -> Option<Ephemeris> {
    common::planetary()
}

const SECOND: f64 = 1.0 / 86_400.0;

fn jd(iso: &str) -> f64 {
    JdUt::from_iso(iso).unwrap().value()
}

#[test]
fn equation_of_time_through_the_year() {
    let Some(eph) = eph() else { return };
    let at = |iso: &str| eph.equation_of_time(jd(iso)).unwrap().value;
    // The almanac's extremes for 2024, to the nearest minute, and the four zeros.
    assert!((at("2024-02-11T12:00:00") + 14.2).abs() < 0.2, "{}", at("2024-02-11T12:00:00"));
    assert!((at("2024-05-14T12:00:00") - 3.7).abs() < 0.2, "{}", at("2024-05-14T12:00:00"));
    assert!((at("2024-07-26T12:00:00") + 6.5).abs() < 0.2, "{}", at("2024-07-26T12:00:00"));
    assert!((at("2024-11-03T12:00:00") - 16.4).abs() < 0.2, "{}", at("2024-11-03T12:00:00"));
    for zero in ["2024-04-15T12:00:00", "2024-06-13T12:00:00", "2024-09-01T12:00:00", "2024-12-25T12:00:00"] {
        assert!(at(zero).abs() < 0.5, "{zero}: {}", at(zero));
    }
    // It never leaves the range a sundial's correction table gives.
    for day in 0..366 {
        let value = eph.equation_of_time(jd("2024-01-01T12:00:00") + day as f64).unwrap().value;
        assert!((-14.5..16.6).contains(&value), "day {day}: {value}");
    }
}

#[test]
fn solar_noon_is_the_upper_transit() {
    let Some(eph) = eph() else { return };
    let places = [
        GeoPos::new(51.5074, -0.1278, 0.0).unwrap(),
        GeoPos::new(28.6139, 77.209, 216.0).unwrap(),
        GeoPos::new(-33.8688, 151.2093, 0.0).unwrap(),
        GeoPos::new(64.1466, -21.9426, 0.0).unwrap(),
        GeoPos::new(-17.5, -179.5, 0.0).unwrap(),
        GeoPos::new(0.0, 180.0, 0.0).unwrap(),
    ];
    for geo in places {
        for day in (0..366).step_by(13) {
            let moment = jd("2024-01-01T07:00:00") + day as f64;
            let noon = eph.solar_noon(moment, geo).unwrap().value.value();
            // The same moment as the day's upper transit found by searching.
            let transits = eph.day_transits(Body::Sun, moment, geo, RiseSetOptions::default()).unwrap();
            assert!((noon - transits.mc.unwrap().value()).abs() < SECOND, "{geo:?} day {day}");
            // It lies in the local day, at 12:00 local mean time less the equation of time.
            let start = local_day_start(moment, geo.lng);
            assert!(noon > start && noon < start + 1.0);
            let equation = eph.equation_of_time(noon).unwrap().value;
            assert!(((noon - start - 0.5) * 1_440.0 + equation).abs() < 0.01, "{geo:?} day {day}");
            // A sundial reads twelve, and the Sun is as high as it gets.
            let sundial = eph.apparent_solar_time(noon, geo).unwrap().value;
            assert!((sundial - 12.0).abs() < 1e-5, "{sundial}");
            let alt = |t: f64| eph.altitude(Body::Sun, t, geo).unwrap().value;
            assert!(alt(noon) > alt(noon - 0.01) && alt(noon) > alt(noon + 0.01));
        }
    }
    // London on 3 November 2024: 11:44 UTC, a quarter of an hour before mean noon.
    let london = eph.solar_noon(jd("2024-11-03T09:00:00"), places[0]).unwrap().value;
    assert_eq!(&london.to_iso().unwrap()[..16], "2024-11-03T11:44");
}

#[test]
fn solar_noon_below_the_horizon() {
    let Some(eph) = eph() else { return };
    // Tromsø in the polar night: the Sun culminates below the horizon, and still has a noon.
    let tromso = GeoPos::new(69.6492, 18.9553, 0.0).unwrap();
    let moment = jd("2024-12-21T03:00:00");
    let noon = eph.solar_noon(moment, tromso).unwrap().value.value();
    let alt = |t: f64| eph.altitude(Body::Sun, t, tromso).unwrap().value;
    assert!(alt(noon) < 0.0 && alt(noon) > alt(noon - 0.02) && alt(noon) > alt(noon + 0.02));
    assert!((eph.apparent_solar_time(noon, tromso).unwrap().value - 12.0).abs() < 1e-5);
    let day = eph.sun_moon_transits(moment, tromso, RiseSetOptions::default()).unwrap();
    assert!(!day.is_day_time(noon));
    // And in the midnight sun it is day all round the clock.
    let summer = eph.sun_moon_transits(jd("2024-06-21T03:00:00"), tromso, RiseSetOptions::default()).unwrap();
    assert!(summer.is_day_time(summer.day_start().value() + 0.01) && summer.is_day_time(summer.day_start().value() + 0.99));
}

#[test]
fn apparent_solar_time_runs_through_the_day() {
    let Some(eph) = eph() else { return };
    let delhi = GeoPos::new(28.6139, 77.209, 216.0).unwrap();
    let noon = eph.solar_noon(jd("2024-08-15T06:00:00"), delhi).unwrap().value.value();
    let at = |t: f64| eph.apparent_solar_time(t, delhi).unwrap().value;
    // An hour of the clock is an hour of the Sun to within a second or so.
    assert!((at(noon + 3.0 / 24.0) - 15.0).abs() < 1e-3 && (at(noon - 6.0 / 24.0) - 6.0).abs() < 1e-3);
    assert!(at(noon + 0.499) > 23.9 && at(noon - 0.499) < 0.1);
    // Mean time and the equation of time give the same reading.
    let moment = noon + 0.2;
    let mean = ((moment + 0.5 + delhi.lng / 360.0).rem_euclid(1.0)) * 24.0;
    let equation = eph.equation_of_time(moment).unwrap().value;
    assert!((at(moment) - (mean + equation / 60.0)).abs() < 1e-3);
}

#[test]
fn sun_and_moon_transits_together() {
    let Some(eph) = eph() else { return };
    let london = GeoPos::new(51.5074, -0.1278, 0.0).unwrap();
    let moment = jd("2024-03-20T15:00:00");
    let opts = RiseSetOptions::upper_limb();
    let both = eph.sun_moon_transits(moment, london, opts).unwrap();
    // The same as asking for each alone.
    assert_eq!(both.sun, eph.day_transits(Body::Sun, moment, london, opts).unwrap());
    assert_eq!(both.moon, eph.day_transits(Body::Moon, moment, london, opts).unwrap());
    assert_eq!((both.sun.body, both.moon.body), (Body::Sun, Body::Moon));
    assert_eq!(both.day_start().value(), local_day_start(moment, london.lng));
    // Sunrise 06:02 and sunset 18:14 UTC on the day of the equinox.
    let (rise, set) = (both.sun.rise.unwrap(), both.sun.set.unwrap());
    assert_eq!((&rise.to_iso().unwrap()[..15], &set.to_iso().unwrap()[..15]), ("2024-03-20T06:0", "2024-03-20T18:1"));
    assert!(both.is_day_time(moment) && !both.is_day_time(rise.value() - 0.01) && !both.is_day_time(set.value() + 0.01));
    let noon = both.solar_noon().unwrap().value();
    assert!((noon - eph.solar_noon(moment, london).unwrap().value.value()).abs() < SECOND);
}

#[test]
fn last_and_next_noon_and_midnight() {
    let Some(eph) = eph() else { return };
    let value = |c: Calc<JdUt>| c.value.value();
    for geo in [GeoPos::new(51.5074, -0.1278, 0.0).unwrap(), GeoPos::new(28.6139, 77.209, 216.0).unwrap(), GeoPos::new(-17.5, 179.9, 0.0).unwrap()] {
        for step in 0..400 {
            // Every 5 hours 37 minutes through a quarter of the year, to meet every part of the day.
            let moment = jd("2024-10-01T00:00:00") + step as f64 * 0.234;
            let (noon, next_noon) = (value(eph.last_solar_noon(moment, geo).unwrap()), value(eph.next_solar_noon(moment, geo).unwrap()));
            let (midnight, next_midnight) = (value(eph.last_solar_midnight(moment, geo).unwrap()), value(eph.next_solar_midnight(moment, geo).unwrap()));
            // The moment lies between each pair, which are one solar day apart: 24 hours
            // give or take half a minute.
            assert!(noon <= moment && moment < next_noon && midnight <= moment && moment < next_midnight, "{geo:?} {step}");
            assert!((next_noon - noon - 1.0).abs() < 40.0 * SECOND && (next_midnight - midnight - 1.0).abs() < 40.0 * SECOND);
            // A sundial reads 12 and 0 (or 24) at them.
            assert!((eph.apparent_solar_time(noon, geo).unwrap().value - 12.0).abs() < 1e-5);
            let at_midnight = eph.apparent_solar_time(midnight, geo).unwrap().value;
            assert!(at_midnight.min(24.0 - at_midnight) < 1e-5, "{at_midnight}");
            // Noon and midnight alternate, about half a day apart.
            let gap = (noon - midnight).abs();
            assert!((gap - 0.5).abs() < 40.0 * SECOND, "{gap}");
            // The same answer all through the solar day, and a new one once it has turned.
            let later = noon + (next_noon - noon) * 0.999;
            assert!((value(eph.last_solar_noon(later, geo).unwrap()) - noon).abs() < 1e-8);
            assert!((value(eph.last_solar_noon(next_noon + SECOND, geo).unwrap()) - next_noon).abs() < 1e-8);
            assert!((value(eph.last_solar_noon(noon, geo).unwrap()) - noon).abs() < 1e-8);
        }
    }
    // The midnight that starts the local day comes half a day before its noon.
    let london = GeoPos::new(51.5074, -0.1278, 0.0).unwrap();
    let moment = jd("2024-11-03T09:00:00");
    let (midnight, noon) = (value(eph.solar_midnight(moment, london).unwrap()), value(eph.solar_noon(moment, london).unwrap()));
    assert!((noon - midnight - 0.5).abs() < 40.0 * SECOND && (midnight - value(eph.last_solar_midnight(moment, london).unwrap())).abs() < 1e-8);
    assert_eq!(&JdUt(midnight).to_iso().unwrap()[..16], "2024-11-02T23:44");
}

#[test]
fn places_near_the_date_line() {
    let Some(eph) = eph() else { return };
    let value = |c: Calc<JdUt>| c.value.value();
    // Auckland and Honolulu are most of a day apart on the calendar and two hours apart by
    // the Sun; the Chatham Islands' noon falls either side of midnight UTC through the year.
    let auckland = GeoPos::new(-36.8485, 174.7633, 0.0).unwrap();
    let honolulu = GeoPos::new(21.3069, -157.8583, 0.0).unwrap();
    let chatham = GeoPos::new(-43.95, -176.56, 0.0).unwrap();
    for geo in [auckland, honolulu, chatham] {
        for step in 0..200 {
            let moment = jd("2024-01-01T00:00:00") + step as f64 * 1.83;
            // No calendar date comes into it: the anchor is the last crossing, less than a
            // solar day back, and the next is one solar day on.
            let (noon, next) = (value(eph.last_solar_noon(moment, geo).unwrap()), value(eph.next_solar_noon(moment, geo).unwrap()));
            assert!(moment - noon >= 0.0 && moment - noon < 1.001 && next > moment && (next - noon - 1.0).abs() < 40.0 * SECOND, "{geo:?} {step}");
            let midnight = value(eph.last_solar_midnight(moment, geo).unwrap());
            assert!(moment - midnight >= 0.0 && moment - midnight < 1.001);
            // The day's own noon is the search's upper transit, and lies in the local mean day.
            let day_noon = value(eph.solar_noon(moment, geo).unwrap());
            let start = local_day_start(moment, geo.lng);
            assert!(day_noon > start + 0.48 && day_noon < start + 0.52);
            let searched = eph.day_transits(Body::Sun, moment, geo, RiseSetOptions::default()).unwrap().mc.unwrap().value();
            assert!((day_noon - searched).abs() < SECOND, "{geo:?} {step}");
        }
    }
    // The UTC date of a local noon. Auckland's falls just after midnight UTC, Honolulu's late
    // in the evening before it by the local calendar's reckoning.
    let utc_date = |t: f64| JdUt(t).to_iso().unwrap()[..13].to_string();
    assert_eq!(utc_date(value(eph.last_solar_noon(jd("2024-11-04T05:00:00"), auckland).unwrap())), "2024-11-04T00");
    assert_eq!(utc_date(value(eph.last_solar_noon(jd("2024-11-03T05:00:00"), auckland).unwrap())), "2024-11-03T00");
    assert_eq!(utc_date(value(eph.last_solar_noon(jd("2024-11-04T05:00:00"), honolulu).unwrap())), "2024-11-03T22");
    // Chatham: before midnight UTC in November, at or after it in February.
    assert_eq!(utc_date(value(eph.solar_noon(jd("2024-11-03T22:00:00"), chatham).unwrap())), "2024-11-03T23");
    assert_eq!(utc_date(value(eph.solar_noon(jd("2024-02-11T22:00:00"), chatham).unwrap())), "2024-02-12T00");
    // Each is 12:00 local mean time less the equation of time, to the second.
    for (geo, iso) in [(auckland, "2024-11-04T05:00:00"), (honolulu, "2024-11-04T05:00:00"), (chatham, "2024-02-11T22:00:00")] {
        let noon = value(eph.solar_noon(jd(iso), geo).unwrap());
        let expected = local_day_start(jd(iso), geo.lng) + 0.5 - eph.equation_of_time(noon).unwrap().value / 1_440.0;
        assert!((noon - expected).abs() < SECOND, "{geo:?}");
    }
}
