//! Yogas, nakshatras in both schemes, unequal divisions and the arrival at one longitude.
//! Run from the crate root with the ephemeris files in `data/`:
//! `cargo run --release --example panchanga`
use astro_calc_core::*;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let eph = Ephemeris::open_dir("data")?;
    let jd = JdUt::from_iso("2024-03-01T06:00:00")?;
    let aya = Ayanamsha::Lahiri;

    // The yoga in force, how far through it is, and when it ends.
    let yoga = eph.yoga_at(jd, aya)?.value;
    let (sum, rate) = eph.yoga_sum(jd, aya)?.value;
    let next = eph.next_yoga(jd, aya)?;
    println!("Yoga {}, {:.1}% passed (sum {sum:.4}°, gaining {rate:.2}° a day)", yoga.num(), Yoga::fraction(sum) * 100.0);
    println!("Yoga {} begins {}", next.yoga.num(), next.jd.to_iso()?);
    println!("{} yogas begin in the 30 days after", eph.yogas(jd, jd.add_days(30.0), aya)?.len());

    // The Moon's nakshatra among the 27 and among the 28, at a moment when they differ.
    let jd = eph.nakshatras(Body::Moon, jd, jd.add_days(30.0), NakshatraScheme::WithAbhijit, aya)?
        .into_iter()
        .find(|c| c.nakshatra == Nakshatra::Abhijit)
        .map_or(jd, |c| c.jd.add_days(0.1));
    for scheme in [NakshatraScheme::Equal, NakshatraScheme::WithAbhijit] {
        let at = eph.nakshatra_at(Body::Moon, jd, scheme, aya)?.value;
        println!("{scheme:?}: {:?}, number {} of {}, pada {}, {:.1}% travelled", at.nakshatra, at.num, scheme.count(), at.pada, at.fraction * 100.0);
        let stay = eph.nakshatra_stay(Body::Moon, jd, scheme, aya, 3.0)?;
        if let (Some(entered), Some(left)) = (stay.entered, stay.left) {
            println!("  from {} until {}, then {:?}", entered.jd.to_iso()?, left.jd.to_iso()?, left.nakshatra);
        }
    }

    // A longitude that is already sidereal needs no ephemeris.
    let abhijit = NakshatraScheme::WithAbhijit.at(278.0);
    println!("278° is in {:?}; among the 27 it is in {:?}", abhijit.nakshatra, NakshatraScheme::Equal.at(278.0).nakshatra);

    assert_eq!((abhijit.nakshatra, abhijit.num), (Nakshatra::Abhijit, 22));
    let next = eph.next_nakshatras(Body::Moon, jd, 5, NakshatraScheme::WithAbhijit, aya, 30.0)?;
    println!("Next five: {:?}", next.iter().map(|c| c.nakshatra).collect::<Vec<_>>());

    // The Moon's passages through Abhijit in a year.
    let year = eph.nakshatras(Body::Moon, jd, jd.add_days(365.25), NakshatraScheme::WithAbhijit, aya)?;
    println!("The Moon enters Abhijit {} times in the year after", year.iter().filter(|c| c.nakshatra == Nakshatra::Abhijit).count());

    // Divisions of any widths: here three tropical ones beginning at 0°, 100° and 250°.
    let bounds = [0.0, 100.0, 250.0];
    if let Some(stay) = eph.boundary_stay(Body::Sun, jd, &bounds, None, 400.0)? {
        println!("The Sun is in division {} of {}", stay.division, bounds.len());
    }
    for crossing in eph.next_boundary_crossings(Body::Sun, jd, 3, &bounds, None, 400.0)? {
        println!("  crosses {:.0}° into division {} on {}", crossing.lng, crossing.into, crossing.jd.to_iso()?);
    }

    println!("{} crossings in a year", eph.boundary_crossings(Body::Sun, jd, jd.add_days(365.25), &bounds, None)?.len());

    // The next time Saturn reaches one tropical longitude, moving either way.
    if let Some(arrival) = eph.next_arrival_at(Body::Saturn, jd, 15.0, None, 3_000.0)? {
        println!("Saturn reaches 15° on {}, {}", arrival.jd.to_iso()?, if arrival.direct { "direct" } else { "retrograde" });
    }
    Ok(())
}
