//! Behaviour of the public position API. Needs a planetary file in `data/`; skipped otherwise.

mod common;

use astro_calc_core::*;

fn eph() -> Option<Ephemeris> {
    common::planetary()
}

const ROME: GeoPos = GeoPos { lat: 41.9, lng: 12.5, alt: 20.0 };

#[test]
fn single_and_bulk_agree() {
    let Some(eph) = eph() else { return };
    let bodies = Body::LUMINARIES_AND_PLANETS.to_vec();
    let all = eph.calc_positions(&bodies, 2451545.0, ROME, CoordSystem::Ecliptic, Perspective::Topocentric).unwrap();
    for (b, p) in bodies.iter().zip(&all) {
        let one = eph.calc_position(*b, 2451545.0, ROME, CoordSystem::Ecliptic, Perspective::Topocentric).unwrap();
        assert_eq!(&one, p);
    }
}

#[test]
fn progress_sampling() {
    let Some(eph) = eph() else { return };
    let items = eph
        .calc_progress(Body::Mars, 2460310.5, 28.0, 0.5, ROME, CoordSystem::Ecliptic, Perspective::Geocentric)
        .unwrap();
    assert_eq!(items.len(), 56);
    assert_eq!(items[1].jd.value(), 2460311.0);
    let sets = eph
        .calc_progress_positions(&[Body::Sun, Body::Moon], 2460310.5, 1.0, 0.25, ROME, CoordSystem::Equatorial, Perspective::Topocentric)
        .unwrap();
    assert_eq!(sets.len(), 2);
    assert!(sets.iter().all(|s| s.items.len() == 4));
    assert!(matches!(
        eph.calc_progress(Body::Sun, 2460310.5, 1.0, 0.0, ROME, CoordSystem::Ecliptic, Perspective::Geocentric),
        Err(CalcError::InvalidInterval { .. })
    ));
}

#[test]
fn unsupported_inputs_are_errors() {
    let Some(eph) = eph() else { return };
    assert!(matches!(
        eph.calc_position(Body::Io, 2451545.0, ROME, CoordSystem::Ecliptic, Perspective::Geocentric),
        Err(CalcError::UnsupportedBody(Body::Io))
    ));
    // a supported body whose data file is not loaded
    assert!(matches!(
        eph.calc_position(Body::Chiron, 2451545.0, ROME, CoordSystem::Ecliptic, Perspective::Geocentric),
        Err(CalcError::Ephem(EphemError::NoData { target: 20_002_060, .. }))
    ));
    // A date outside the files: an error, unless the analytical series are built in.
    // (A year before whichever planetary file is installed.)
    let before = eph.date_range().unwrap().start - 365.0;
    let early = eph.calc_position(Body::Sun, before, ROME, CoordSystem::Ecliptic, Perspective::Geocentric);
    #[cfg(not(feature = "analytic"))]
    assert!(matches!(early, Err(CalcError::Ephem(EphemError::NoData { .. }))));
    #[cfg(feature = "analytic")]
    assert_eq!(early.unwrap().engine, astro_calc_core::CalcEngine::Analytic);
}

#[test]
fn observed_delta_t_is_sane() {
    use astro_calc_core::models::{delta_t, delta_t_with};
    assert!((delta_t(2451544.5) - 63.83).abs() < 0.05); // 2000-01-01
    assert!((delta_t(2461041.5) - 69.1).abs() < 0.2); // 2026-01-01
    let api = delta_t_with(DeltaTModel::AstroCalcApi, 2461041.5);
    assert!((api - 72.5).abs() < 0.1);
    assert!(delta_t(2506147.5) > 100.0 && delta_t(2506147.5) < 160.0); // 2149
}

#[test]
fn an_ephemeris_converts_between_the_time_scales() {
    let Some(eph) = eph() else { return };
    let ut = JdUt::from_iso("2020-01-01").unwrap();
    let tt = eph.terrestrial_time(ut);
    assert!((tt.days_ahead_of(ut) * 86_400.0 - eph.delta_t(ut)).abs() < 1e-4);
    assert!((69.0..70.0).contains(&eph.delta_t(ut)));
    assert!((eph.universal_time(tt).unwrap().value() - ut.value()).abs() * 86_400.0 < 1e-3);
    // by the model the ephemeris was given
    let Some(other) = self::eph().map(|e| e.with_delta_t_model(DeltaTModel::AstroCalcApi)) else { return };
    let old = JdUt::from_iso("1880-01-01").unwrap();
    assert!((other.delta_t(old) - eph.delta_t(old)).abs() > 0.01);
    assert!((other.universal_time(other.terrestrial_time(old)).unwrap().value() - old.value()).abs() * 86_400.0 < 1e-3);
    // what a value rests on
    let model = eph.delta_t_model();
    assert_eq!(model.basis(JdUt::from_iso("1000-01-01").unwrap()), DeltaTBasis::Historical);
    assert_eq!(model.basis(ut), DeltaTBasis::Observed);
    assert_eq!(model.basis(JdUt::from_iso("2100-01-01").unwrap()), DeltaTBasis::Forecast);
    assert_eq!(model.basis(model.observed_until().add_days(1.0)), DeltaTBasis::Forecast);
    assert_eq!(model.basis(JdUt::from_iso("-0700-01-01").unwrap()), DeltaTBasis::Historical);
    assert_eq!(model.basis(JdUt::from_iso("2300-01-01").unwrap()), DeltaTBasis::Extrapolated);
    // A moment in Terrestrial Time outside the range is not given a Universal Time, though
    // one in Universal Time is still taken to Terrestrial Time, as the calculations need.
    let (start, end) = model.range();
    for ut in [start.add_days(-400.0), end.add_days(400.0)] {
        let refused = eph.universal_time(eph.terrestrial_time(ut));
        assert!(matches!(refused, Err(TimeError::OutsideDeltaTRange { .. })), "{refused:?}");
    }
    assert!(eph.universal_time(eph.terrestrial_time(start.add_days(1.0))).is_ok());
    assert!(eph.universal_time(eph.terrestrial_time(end.add_days(-1.0))).is_ok());
}
