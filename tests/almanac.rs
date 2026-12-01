//! Yogas and nakshatras against ending times printed in almanacs, read from
//! `tests/fixtures/almanac_panchanga.json`. Each entry gives its time as local clock time
//! with an offset, the ayanamsha the almanac uses and, for a nakshatra, the scheme: the 27,
//! or the 28 with Abhijit.

mod common;

use astro_calc_core::*;
use serde_json::{Value, json};

/// The minutes by which the library's ending time differs from an entry's, having checked
/// that it is the same yoga or nakshatra that ends.
fn minutes_off(eph: &Ephemeris, entry: &Value) -> Result<f64, String> {
    let text = |key: &str| entry[key].as_str();
    let ends = text("ends").ok_or("no ending time")?;
    let tzo = entry["tzo"].as_f64().ok_or("no offset from UTC")?;
    let num = entry["num"].as_u64().ok_or("no number")? as u8;
    let ayanamsha: Ayanamsha = text("ayanamsha").unwrap_or("lahiri").parse().map_err(|_| "unknown ayanamsha")?;
    // The printed time is local: the offset taken away gives UT.
    let printed = JdUt::from_iso(ends).map_err(|e| e.to_string())?.value() - tzo / 86_400.0;
    // Look from a few hours before, within the stay of the one that ends: the shortest,
    // the Moon's in Abhijit, is over six hours.
    let before = printed - 0.2;
    let (count, next, found) = match text("kind") {
        Some("yoga") => {
            let event = eph.next_yoga(before, ayanamsha).map_err(|e| e.to_string())?;
            (27, event.yoga.num(), event.jd.value())
        }
        Some("nakshatra") => {
            let scheme = match entry["scheme"].as_u64().unwrap_or(27) {
                27 => NakshatraScheme::Equal,
                28 => NakshatraScheme::WithAbhijit,
                _ => return Err("the scheme is 27 or 28".into()),
            };
            let body: Body = text("body").unwrap_or("mo").parse().map_err(|_| "unknown body")?;
            let crossings = eph.next_nakshatras(body, before, 1, scheme, ayanamsha, 2.0).map_err(|e| e.to_string())?;
            let first = crossings.first().ok_or("no nakshatra begins within two days")?;
            (scheme.count(), first.num, first.jd.value())
        }
        _ => return Err("the kind is yoga or nakshatra".into()),
    };
    // What begins is the one after the one that ends.
    if next != num % count + 1 {
        return Err(format!("number {} ends then, not {num}", (next + count - 2) % count + 1));
    }
    Ok((found - printed) * 1440.0)
}

#[test]
fn yogas_and_nakshatras_end_when_almanacs_say() {
    let Some(eph) = common::planetary() else { return };
    let path = common::root().join("tests/fixtures/almanac_panchanga.json");
    let fixture: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let entries = fixture["entries"].as_array().unwrap();
    let mut failures = Vec::new();
    for entry in entries {
        let allowed = entry["tolerance_min"].as_f64().unwrap_or(2.0);
        match minutes_off(&eph, entry) {
            Ok(off) if off.abs() <= allowed => {}
            Ok(off) => failures.push(format!("{entry}: {off:+.1} minutes")),
            Err(why) => failures.push(format!("{entry}: {why}")),
        }
    }
    assert!(failures.is_empty(), "{} of {} almanac entries disagree:\n{}", failures.len(), entries.len(), failures.join("\n"));
}

/// The reading of an entry, proved on times the library itself gives, written as an almanac
/// would print them: local clock time to the minute, in several zones, ayanamshas and both
/// nakshatra schemes.
#[test]
fn almanac_entries_are_read_as_local_time() {
    let Some(eph) = common::planetary() else { return };
    let from = JdUt::from_iso("2024-03-01").unwrap().value();
    let local = |jd: f64, tzo: f64| {
        // To the nearest minute, as printed.
        let rounded = ((jd + tzo / 86_400.0) * 1440.0).round() / 1440.0;
        JdUt(rounded).to_iso().unwrap()[..16].replace('T', " ")
    };
    for (key, ayanamsha, tzo) in [("lahiri", Ayanamsha::Lahiri, 19_800.0), ("raman", Ayanamsha::Raman, 0.0), ("true_citra", Ayanamsha::TrueCitra, -18_000.0)] {
        let yoga = eph.yogas(from, from + 3.0, ayanamsha).unwrap()[1];
        let ended = (yoga.yoga.num() + 25) % 27 + 1;
        let entry = json!({ "kind": "yoga", "num": ended, "ends": local(yoga.jd.value(), tzo), "tzo": tzo, "ayanamsha": key });
        assert!(minutes_off(&eph, &entry).unwrap().abs() <= 0.5, "{entry}");
        // The same clock time read in another zone is hours out, or another yoga altogether.
        let shifted = json!({ "kind": "yoga", "num": ended, "ends": local(yoga.jd.value(), tzo), "tzo": tzo + 7200.0, "ayanamsha": key });
        assert!(minutes_off(&eph, &shifted).map_or(true, |off| off.abs() > 100.0), "{shifted}");
        for (scheme, count) in [(NakshatraScheme::Equal, 27), (NakshatraScheme::WithAbhijit, 28)] {
            for crossing in eph.nakshatras(Body::Moon, from, from + 28.0, scheme, ayanamsha).unwrap() {
                let ended = (crossing.num + count - 2) % count + 1;
                let entry = json!({ "kind": "nakshatra", "num": ended, "scheme": count, "ends": local(crossing.jd.value(), tzo), "tzo": tzo, "ayanamsha": key });
                assert!(minutes_off(&eph, &entry).unwrap().abs() <= 0.5, "{entry}");
            }
        }
    }
    // Abhijit ends where Shravana begins among the 28; among the 27 nothing ends there.
    let abhijit = eph.nakshatras(Body::Moon, from, from + 28.0, NakshatraScheme::WithAbhijit, Ayanamsha::Lahiri).unwrap().into_iter().find(|c| c.nakshatra == Nakshatra::Shravana).unwrap();
    let entry = |scheme: u8, num: u8| json!({ "kind": "nakshatra", "num": num, "scheme": scheme, "ends": local(abhijit.jd.value(), 19_800.0), "tzo": 19_800 });
    assert!(minutes_off(&eph, &entry(28, 22)).unwrap().abs() <= 0.5);
    assert!(minutes_off(&eph, &entry(27, 22)).map_or(true, |off| off.abs() > 30.0));
    assert!(minutes_off(&eph, &json!({ "kind": "karana", "num": 1, "ends": "2024-03-01 10:00", "tzo": 0 })).is_err());
}
