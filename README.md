# astro-calc-core

[![mirror](https://img.shields.io/badge/mirror-github-blue)](https://github.com/neilg63/astro-calc-core)
[![crates.io](https://img.shields.io/crates/v/astro-calc-core.svg)](https://crates.io/crates/astro-calc-core)
[![docs.rs](https://docs.rs/astro-calc-core/badge.svg)](https://docs.rs/astro-calc-core)

A pure-Rust astronomical calculation library for astrology software. It computes
positions, houses, ayanamshas, rise and set times, stations and aspects directly from
NASA JPL ephemeris files, with no C dependencies.

This crate, `astro-calc-core`, is the library. Applications are built on top of it as
separate projects:

- [`astro-calc-api`](https://github.com/neilg63/astro-calc-api): a REST API that exposes the
  library's calculations over HTTP. A live demo is at
  [astrodemo.multifaceted.info](https://astrodemo.multifaceted.info).
- `astro-calc-ui`: a desktop GUI (planned).

## Status: alpha

This is an alpha release. Most planned features are in place and the library is ready for
wider testing.

- The public API is settling but may still change between minor versions before 1.0.
- Results have been checked against JPL's own test data, published almanac values and an
  independent reference implementation, and the library now powers a public demo through
  `astro-calc-api`. It has not yet had extensive production use.
- A few features are still to come; see [Not yet implemented](#not-yet-implemented).

Do not rely on it where an error would matter without checking the results yourself.

## Core features

All times are Julian Days in Universal Time (`f64`, wrapped as `JdUt`). ISO-8601-like
strings such as `1990-08-23T12` are accepted by wrapper methods and converted once.

**Positions**

- Sun, Moon, Mercury to Pluto and the Earth, plus Ceres, Pallas, Juno, Vesta, Chiron and
  Pholus when their data files are present.
- Mean and true lunar nodes. Ketu is derived from Rahu when both are asked for.
- The ascendant as a body (`as`), so it can be listed with the planets.
- Body sets: `default` (ascendant, Sun to Pluto, Ketu, Rahu) and `basic` (the same without
  Uranus, Neptune and Pluto), adapted automatically to the perspective.
- Longitude-only methods, tropical or sidereal, about twice as fast as full positions.
- Lunar apogee: mean and osculating (Black Moon Lilith), plus the interpolated apogee and
  perigee.
- Fixed stars: the 410 stars with an IAU-approved name and a Hipparcos number, addressed
  by name or as `hip:65474`, with proper motion and parallax. Other stars can be supplied
  from catalogue data.
- Hypothetical bodies from Keplerian elements: the eight Uranian points (Cupido to
  Poseidon) and Isis-Transpluto. `OrbitalElements` is public for defining others.
- Ecliptic, equatorial or horizontal coordinates, with fields named after the system:
  `lng`/`lat` (`BodyPos`), `ras`/`dcl` (`BodyPosEqu`) or `azi`/`alt` (`BodyPosHor`), and
  `BodyPosExt` for all three from a single calculation. A shared `BodyPosition` trait
  reads any of them through `lng()`, `lat()`, their speeds and `dist()`.
- Eleven perspectives: geocentric, topocentric, heliocentric, selenocentric (Moon),
  hermeocentric (Mercury), cytherocentric (Venus), areocentric (Mars), jovicentric
  (Jupiter), cronocentric (Saturn), barycentric, and Local Space (azimuth and altitude on
  the observer's horizon). From other centres the Earth becomes a body, and coordinates
  stay on the Earth's ecliptic or equator of date.
- Longitude, latitude, distance and their daily speeds.
- Bulk methods: many bodies at one time, or many bodies over a series of times.

**Angles and houses**

- Ascendant, MC, ARMC, vertex, equatorial ascendant, co-ascendants and polar ascendant.
- House systems: Whole Sign, Equal, Vehlow, Porphyry, Placidus, Koch, Alcabitius, Campanus,
  Regiomontanus, Topocentric (Polich/Page), Morinus, Meridian, Horizontal and
  Krusinski-Pisa-Goelzer.
- The 36 Gauquelin sectors (`gauquelin_sectors`), as ecliptic cusps numbered clockwise from
  the ascendant.

**Ayanamshas**

- Seventeen sidereal reference systems selected by an enum, including Lahiri, Krishnamurti,
  Raman, Yukteshwar and several star-based definitions (Citra, Revati, Pushya, Mula,
  Galactic Centre).
- Calculated separately and applied as offsets, so any position can be made sidereal.

**Rise, set and transit**

- Rise, set, upper and lower meridian transit for any supported body.
- Disc alignment (upper limb, centre or lower limb), with the actual or a fixed disc size.
- Refraction on, off, or scaled for a given air pressure and temperature.
- Civil, nautical and astronomical twilight.
- A raised or lowered horizon, and the dip of the horizon for an elevated observer.
- Geocentric positions and bodies projected onto the ecliptic, including the traditional
  Hindu rising.
- A whole local day's rise, set and transits of the Sun and Moon in one call.

**Solar time**

- Solar noon for any place and day: the Sun's upper meridian transit, whether or not it is
  above the horizon.
- Solar midnight, and the last or next solar noon or midnight from any moment: steady
  reference points for a day's series.
- The equation of time, and apparent (sundial) solar time at a place.

**Transposed positions and transits**

- A transposed point is the place a body held in a source chart, typically a birth, kept
  at that ecliptic longitude and latitude as a fixed point of the tropical zodiac and
  carried into the sky of another time and place.
- `calc_transposed_positions` gives such points in all three coordinate systems
  (`BodyPosExt`). The ecliptic values are the source's; right ascension and declination use
  the obliquity of the new date; azimuth and altitude are for the new place and moment.
- `transposed_transits` gives their rise, set and upper and lower meridian transit for a
  local day, with the lowest and highest altitude. The times are solved directly from the
  sidereal time, without sampling. Horizon, refraction and dip options apply.
- Each result is labelled as a transposed body (`tp:ma`, of kind `BodyKind::Transposed`),
  and `Body::source` names the body it came from.

**Planetary stations**

- Retrograde start and end, and the fastest direct and retrograde motion of each cycle.
- Current speed and retrograde state.
- An optional pre-computed `StationTable`: a compact binary file (about 175 KB for eight
  planets over 300 years) that answers lookups in nanoseconds and can be rebuilt from any
  ephemeris file.

**Moon phases**

- New, first quarter, full and last quarter, geocentric or topocentric.

**Tithis and karanas**

- The thirty lunar days (tithis) of the Indian calendar and their sixty halves (karanas):
  the one in force at a moment, and the times each begins, with number, paksha and name.
- Both follow the same Moon − Sun elongation as the phases, in 12° and 6° steps, so the new
  and full moon are tithi boundaries and all four phases are karana boundaries.

**Yogas**

- The 27 yogas of the Indian calendar, equal 13°20′ steps of the sum of the Sun's and the
  Moon's sidereal longitudes: the one in force at a moment, the part of it that has passed,
  and the times each begins, for any ayanamsha.

**Ingresses**

- The moments a body moves from one equal division of the zodiac into the next, tropical or
  sidereal: signs (30°), nakshatras (13°20′), padas or any other span that divides the circle.
- A body's present stay in a division (when it came in, when it leaves), the next crossing,
  the next so many, or every crossing between two times. Retrograde re-entries are found and marked.
- The same for unequal divisions, given as a list of the longitudes at which they begin, and
  the next time a body reaches one chosen longitude, moving either way.

**Nakshatras**

- The lunar mansions in two schemes: the 27 equal ones, and the 28 with Abhijit (276°40′ to
  280°53′20″), which shortens Uttara Ashadha and Shravana.
- Where a sidereal longitude falls in either: the nakshatra, its number in the scheme, the
  degrees and the part of it travelled, and the pada.
- A body's stay in its nakshatra and the times it enters each, in either scheme.

**Indian solar day**

- Sunrise-to-sunrise days with muhurta, ghati, vighati and lipta, and positions at sunrise
  or sunset.

**Aspects**

- Aspect angles and orbs are supplied by the caller; none are built in.
- Instant matching between two longitudes or two sets of positions.
- A period search between two people's natal or secondary-progressed charts, returning when
  each aspect entered its orb, became exact and left it.

**Paired charts**

- One moment and place made from two births (`PairedMidpoint`): the mean date-time with
  either the mean latitude and longitude or the point halfway along the great circle.

**Phenomena**

- Phase angle, illuminated fraction, elongation, apparent diameter and magnitude.
- Minor bodies use the IAU H–G magnitude system; `hg_magnitude` accepts catalogue values
  for bodies that are not built in.
- Axial tilt of the Sun, Moon and planets to their orbit round their parent, from the IAU rotation axes;
  over 90° for a body that spins backwards. `axial_tilt` can also give the tilt towards an
  observer (`TiltReference::Observer`), from any perspective.
- `calc_positions_ext_pheno` gives positions in all three coordinate systems with each
  body's phenomena attached, where it has any.

**Design**

- No global state: an `Ephemeris` is `Send + Sync` and can be shared between threads.
- Synchronous and CPU-bound, so it can be called from async code without a runtime dependency.
- Data files are memory-mapped by default. With the `mmap` feature off, data can be loaded
  from bytes, which allows a WebAssembly build.
- Optional `serde` support for the public types.

## Example

```rust
use astro_calc_core::*;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let eph = Ephemeris::open_dir("data")?;
    let jd = JdUt::from_iso("1996-01-12T11:25:00")?;
    let geo = GeoPos::new(56.1, -3.6, 0.0)?;

    let bodies = parse_body_list("su,mo,me,ve,ma,ju,sa")?;
    for p in eph.calc_positions(&bodies, jd, geo, CoordSystem::Ecliptic, Perspective::Topocentric)? {
        println!("{} {:.4} ({:+.4} deg/day)", p.body, p.lng, p.lng_speed);
    }

    let lahiri = eph.ayanamsha(jd, Ayanamsha::Lahiri)?;
    println!("Lahiri ayanamsha {lahiri:.4}");

    let mercury = eph.next_stations(Body::Mercury, jd, 4, 0)?;
    println!("Mercury retrograde: {}", mercury.is_retrograde());
    Ok(())
}
```

## Bulk calculation

For large sets of records (births, events) the `bulk` module calculates in one call. Every
record carries a key of the caller's choosing, which is handed back untouched, so records
can be filtered beforehand and results matched to them afterwards.

```rust
let records = vec![
    ChartInput::new("UniqueNameA", 2_443_121.236, GeoPos::new(44.8993, 12.39373, 0.0)?),
    ChartInput::new("UniqueNameB", 2_440_408.892, GeoPos::new(48.1462, 11.38975, 0.0)?),
];

// A chart for each record: the default bodies, ascendant included.
let found = eph.bulk_charts(&records, &ChartOptions::default());

// Records with a body quincunx (150° ± 2°1') the first record's Mars.
let criteria = AspectCriteria::new(&[Body::Mars], &Body::LUMINARIES_AND_PLANETS, &aspect_orbs(&[(150.0, 2.0 + 1.0 / 60.0)]));
let found = eph.aspects_one_to_many(&records[0], &records[1..], &criteria)?;
for m in &found.matches {
    println!("{}: {:?} is {:+.3}° from exact", m.b, m.hits[0].body_b, m.hits[0].deviation);
}
```

| Function | Compares |
|---|---|
| `bulk_charts` | nothing: positions of the chosen bodies for every record |
| `aspects_in_pairs` | the two records of each given pair |
| `aspects_one_to_many` | one record with each record of a list |
| `aspects_many_to_many` | every two records of one list |

The aspect searches return only the pairs that match, each with the bodies involved and the
deviation from exact. `AspectCriteria::progressed_to` compares secondary-progressed charts
(a day for a year) as they stand on a given date. Records need not be sorted: they are worked
through in date order internally and returned in input order. A record that cannot be
calculated is listed under `errors` with its key and does not fail the batch.

With the `parallel` feature the work is spread over all cores with `rayon`. On an 18-core
Apple M5 Pro, DE440s, release build:

| Task | One thread | `parallel` |
|---|---|---|
| 10,000 charts of 13 bodies with speeds | 145 ms | 16–20 ms |
| One record against 9,999 (1 × 10 bodies) | 54 ms | 5 ms |
| 5,000 pairs (10 × 10 bodies) | 65 ms | 8–19 ms |
| 2,000 records, every pair both ways (4 million) | 94 ms | 13 ms |

## Yogas, nakshatras and unequal divisions

These follow the pattern of the tithis and the equal-span ingresses: ask what is in force at
a moment, or search for the times at which it changes. All of them are geocentric, and the
sidereal ones take the ayanamsha as an argument. `examples/panchanga.rs` runs everything
shown here.

### Yogas

A yoga is one of 27 equal steps (13°20′) of the sum of the Sun's and the Moon's sidereal
longitudes.

```rust
let jd = JdUt::from_iso("2024-03-01T06:00:00")?;
let aya = Ayanamsha::Lahiri;

let yoga = eph.yoga_at(jd, aya)?.value;            // Yoga, numbered 1 to 27
let (sum, rate) = eph.yoga_sum(jd, aya)?.value;    // degrees, and degrees a day
let passed = Yoga::fraction(sum);                  // 0.0 up to 1.0
let next = eph.next_yoga(jd, aya)?;                // YogaEvent: the yoga that begins, and when
let month = eph.yogas(jd, jd.add_days(30.0), aya)?;
```

For that moment the yoga is the 12th, 72.1% passed, and the 13th begins at 12:44:32 UT.
The library numbers the yogas and does not name them: names, like all display text, are
left to the caller.

### Nakshatras, with or without Abhijit

`NakshatraScheme` chooses between the 27 equal nakshatras (`Equal`, the default) and the 28
that include Abhijit (`WithAbhijit`). In the second, Abhijit runs from 276°40′ to 280°53′20″,
taking the last quarter of Uttara Ashadha and the first fifteenth of Shravana, and every
nakshatra after it is numbered one higher. The other 25 are the same in both.

```rust
let scheme = NakshatraScheme::WithAbhijit;

// From a sidereal longitude alone: no ephemeris needed.
let p = scheme.at(278.0);
assert_eq!((p.nakshatra, p.num), (Nakshatra::Abhijit, 22));

// For a body at a moment.
let p = eph.nakshatra_at(Body::Moon, jd, scheme, aya)?.value;
println!("{:?}, pada {}, {:.1}% travelled", p.nakshatra, p.pada, p.fraction * 100.0);

// When the body came in and when it leaves, each looked for over at most three days.
let stay = eph.nakshatra_stay(Body::Moon, jd, scheme, aya, 3.0)?;

// The next five entries, and every entry in a year.
let next = eph.next_nakshatras(Body::Moon, jd, 5, scheme, aya, 30.0)?;
let year = eph.nakshatras(Body::Moon, jd, jd.add_days(365.25), scheme, aya)?;
```

| `NakshatraPosition` field | Meaning |
|---|---|
| `nakshatra` | The `Nakshatra` enum value |
| `num` | Its number in the scheme, from 1 |
| `start`, `span` | Where it begins and how wide it is in this scheme, in degrees |
| `degrees`, `fraction` | How far into it the longitude lies, in degrees and as 0.0 up to 1.0 |
| `pada` | The quarter, 1 to 4, on the fixed 3°20′ grid |

Two points to know about the scheme with Abhijit:

- `fraction` is measured over the nakshatra's own width in that scheme, so it differs from
  the equal scheme's value inside Uttara Ashadha, Abhijit and Shravana.
- `pada` is always read from the fixed grid of 108 quarters, in both schemes. A longitude in
  Abhijit therefore reports pada 4 (of Uttara Ashadha's grid) or pada 1 (of Shravana's).
  Abhijit is not divided into four parts of its own.

`NakshatraScheme` also gives `count()`, `nth(index)`, `number(nakshatra)`, `start`, `end`,
`span` and `boundaries()`. The Moon passes through Abhijit in roughly seven to eight
hours, 13 or 14 times a year.

### Divisions of any widths

The equal-span searches (`longitude_stay`, `next_longitude_crossings`, `longitude_crossings`)
have counterparts that take a list of the longitudes at which the divisions begin. The list
may be in any order and needs at least two distinct values. Divisions are numbered from 0 at
the lowest boundary, and the last one runs on through 360° to the first. Pass an ayanamsha
for sidereal boundaries, or `None` for tropical ones.

```rust
let bounds = [0.0, 100.0, 250.0];

let stay = eph.boundary_stay(Body::Sun, jd, &bounds, None, 400.0)?;                 // Option<LongitudeStay>
let next = eph.next_boundary_crossings(Body::Sun, jd, 3, &bounds, None, 400.0)?;    // Vec<LongitudeCrossing>
let all = eph.boundary_crossings(Body::Sun, jd, jd.add_days(365.25), &bounds, None)?;
```

Each `LongitudeCrossing` has the time (`jd`), the boundary crossed (`lng`), the division
entered (`into`) and whether the body was moving forwards (`direct`). A retrograde body's
re-crossings are included. The nakshatra searches above are built on these.

### Arrival at one longitude

`next_arrival_at` finds the next time a body reaches a single longitude, moving either way:
a return to a natal degree, for instance.

```rust
if let Some(arrival) = eph.next_arrival_at(Body::Saturn, jd, 15.0, None, 3_000.0)? {
    println!("{} {}", arrival.jd.to_iso()?, if arrival.direct { "direct" } else { "retrograde" });
}
```

It returns `None` if the body does not arrive within the given number of days.

## Data files

The library reads JPL ephemeris files in the SPK (`.bsp`) format. They are not included in
the crate or this repository. Without them, calculations use the analytical series (with the
`analytic` feature, below) or fail with an error naming the dates covered.

### Installing the data: `astro-calc-build`

`astro-calc-build` is a companion command-line tool, a separate crate in this repository
(`crates/astro-calc-build`). It downloads the files into any folder you choose, checks each one,
and builds the station table:

```bash
cargo install astro-calc-build          # from this repository: cargo install --path crates/astro-calc-build
astro-calc-build                        # overview: tiers, commands, the state of ASTRO_DATA_DIR
astro-calc-build install -d /srv/astro/data --tier 1
```

Choose a tier by the dates you need:

| Tier | Sun, Moon and planets | Planetary file | Small bodies | Download |
|---|---|---|---|---|
| 1 `modern` | 1849-12-26 to 2150-01-22 | `de440s.bsp`, 31 MiB | 1850 to 2150 | ~62 MiB |
| 2 `historical` | 1549-12-31 to 2650-01-25 | `de440.bsp`, 114 MiB | 1600 to 2500 | ~207 MiB |
| 3 `ancient` | 1000 BCE to 3000 CE | `de441_-999_3000.bsp`, 415 MiB, cut from DE441 | 1600 to 2500 | ~508 MiB |
| 4 `long-range` | 13201 BCE to 17191 CE | `de441.bsp`, 3.08 GiB | 1600 to 2500 | ~3.2 GiB |

Tiers can be named by number or by name (`--tier ancient`). The planetary file comes from
JPL's server. JPL Horizons generates the small-body files (Ceres, Pallas, Juno, Vesta, Chiron,
Pholus) on request, but only between 1600 and 2500.

Tier 3 is an excerpt of DE441: the installer reads DE441's index, fetches only the records
covering 1000 BCE to 3000 CE with HTTP range requests, and writes them as a smaller SPK file
with a new index. The records are copied byte for byte, so positions are exactly DE441's. It
is about as far as the ΔT and precession models stay sound. In tier 4, dates thousands of
years from today are limited by those models rather than by the ephemeris, so its station
table defaults to 3000 BCE to 3000 CE. Any span can be cut the same way with
`--planets-from` / `--planets-to`, from JPL or from a local copy (`--from-file`).

**Commands**

| Command | What it does |
|---|---|
| `install -d PATH` | Shows a plan (files, dates, sizes, anything to be removed), asks, then downloads, verifies and builds `stations.bin`. Without `--tier` on a terminal it asks for one |
| `info -d PATH` | The files in a folder, the dates each covers, the span for the Sun, Moon and planets, every small body with its body key, and whether `stations.bin` matches |
| `stations -d PATH` | Rebuilds `stations.bin`; `--from` / `--to` years, `--bodies` |
| `tiers` | Tiers, planetary files, small bodies and body sets in detail |
| `config` | The effective configuration as TOML |

`-d` / `--data-dir` takes any path (relative, absolute or `~/…`); the folder can also be
given as a plain argument, and `ASTRO_DATA_DIR` supplies it when omitted. Point the apps that
read the data at the same folder: `Ephemeris::open_dir(path)` here, `ASTRO_DATA_DIR` for
astro-calc-api.

**`install` options**

| Option | Effect |
|---|---|
| `-t, --tier T` | `1`-`4`, a tier name (`modern`, `historical`, `ancient`, `long-range`) or one in the config file |
| `--planets KEY` | Another planetary file: `de440s`, `de440`, `de441`, `de442` (2026, DE440's successor), `de441-ancient` |
| `--planets-from YEAR`, `--planets-to YEAR` | Cut the planetary file to these years (astronomical: -999 is 1000 BCE), fetching only those records |
| `--from-file PATH` | Cut the excerpt from a local copy of the full file instead of using range requests |
| `--bodies LIST` | `all`, `none`, set names (`default`, `main`, `centaurs`) and body keys, comma-separated |
| `--bodies-from DATE`, `--bodies-to DATE` | Span of the Horizons small-body files, `YYYY-MM-DD` |
| `--stations-from YEAR`, `--stations-to YEAR` | Span of the station table, astronomical years (-2999 is 3000 BC) |
| `--station-bodies LIST` | Planets in the station table (default `me,ve,ma,ju,sa,ur,ne,pl`) |
| `--no-stations` | Skip the station table |
| `--keep-other-planets` | Keep other planetary files in the folder (removed by default, so ephemerides are not mixed) |
| `--dry-run` | Show the plan only |
| `--force` | Download and rebuild even what is already installed |
| `-y, --yes` | Do not ask for confirmation |

Each file is written as `<name>.part`, checked (an SPK index holding the expected bodies, and
SHA-256 when one is configured) and only then renamed, so an interrupted run never leaves a
broken file for `open_dir`. Re-running skips what is in place and resumes a partial download.

**Config file.** `astro-calc-build.toml` in the current folder or
`~/.config/astro-calc-build/config.toml` (or `--config FILE`) overrides the download URLs and
file names (a mirror, say), and adds planetary files, small bodies, body sets and named tiers.
A small body can be added by its Minor Planet Center number (`mpc = 136199` for Eris), which
this library then calculates as `mpc:136199`. `astro-calc-build config` prints the complete
effective configuration to start from; see `crates/astro-calc-build/README.md` for the format.

### What the library does with them

The date range the library supports is the range of the files loaded.
`scan_dir(dir)` lists the `.bsp` files in a directory with the dates and bodies each holds,
without loading them for calculation; `Ephemeris::files()` gives the same for a loaded
ephemeris. `Ephemeris::date_range()` reports the span shared by the Sun, Moon and planets,
and `body_range(body)` the span for one body (the minor-body files are often shorter).

Every calculation that uses the ephemeris reports the engine behind it, as a `CalcEngine`:
in an `engine` field on result structs, or in a `Calc<T>` wrapper (`engine` and `value`,
dereferencing to the value) where the result is a bare number or list. A date outside the
data fails with an error naming the body and the dates covered; `CalcError::is_out_of_range()`
picks those out. The engine is `CalcEngine::Jpl` unless the `analytic` feature is on (below). Functions that are pure
mathematics (houses, angles, aspects between given positions, formula-based ayanamshas) do
not report one.

## Analytical fallback (feature `analytic`)

With the optional `analytic` feature, a date outside the JPL files is calculated from
built-in series instead of failing, and the result reports `CalcEngine::Analytic`.
`Ephemeris::analytic()` builds an ephemeris with no files at all, which suits WebAssembly.

```toml
astro-calc-core = { version = "0.1", features = ["analytic"] }
```

- **Covered:** the Sun and Mercury to Neptune from the VSOP87 theory, and the Moon from the
  lunar theory ELP/MPP02, for 4000 years either side of J2000. Everything built on them
  works: the lunar nodes and apsides, all perspectives, rise and set, stations, moon
  phases, phenomena, stars, hypothetical bodies, houses and ayanamshas.
- **Not covered:** Pluto and the minor bodies. Outside the files these fail with an error
  naming the dates the files hold.
- **Accuracy inside 1850 to 2150**, against the JPL files, in apparent geocentric longitude:
  0.1″ for the Sun and Moon, 0.2″ for Mercury and Venus, 0.7″ for Mars and Jupiter, 0.4″
  for Saturn, 1.7″ for Uranus and 2.5″ for Neptune.
- **Accuracy before 1850**, from four spot checks against the AstroCalc reference API at
  AD 500, 1200, 1585 and 1700, after removing the difference in ΔT: Mercury and Venus within
  0.4″, Mars and Jupiter within 1″, Saturn within 3″, the Moon 1.5″ at 1700 growing to 6″ at
  AD 500. Uranus and Neptune drift much more, 3″ to 8″ around 1600 and about 40″ at AD 500,
  because the theory was fitted to an older JPL ephemeris in which their orbits were less
  well known.
- **Accuracy at remote dates**, from spot checks against a long JPL file (DE441) with the
  same ΔT on both sides. At AD 1000: the Sun, Mercury and Venus within 0.4″, Jupiter 0.8″,
  Mars 1.7″, the Moon 2.3″, Saturn 2.9″, Uranus 13″ and Neptune 15″. At 1000 BC: the Sun
  1.5″, Mercury and Venus 2″, Mars and Saturn 5″, Jupiter 9.5″, Uranus 46″, Neptune 51″
  and the Moon 85″. Nothing earlier than 1000 BC has been checked.
- **ΔT matters more than the series at remote dates.** Published reconstructions of the
  Earth's rotation differ by tens of seconds before 1700 and by a minute or two in the
  Middle Ages, and each second moves the Moon by half an arcsecond.
- **Speed and size:** about two hundred times slower than the JPL files (about 2 ms for ten
  bodies) and 0.9 MB larger. The embedded tables are truncations of the published series;
  `tools/build_analytic_tables.py` rebuilds them at any level.
- **One engine per moment:** a date outside the span the files share for the Sun, Moon and
  planets is served entirely by the series, never pieced together from both.

## Data sources and references

| Source | Used for |
|---|---|
| [JPL Planetary and Lunar Ephemerides, DE440](https://ssd.jpl.nasa.gov/planets/eph_export.html) (Park et al. 2021) | Positions of the Sun, Moon and planets |
| [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) | Ephemeris files for asteroids and centaurs |
| [NAIF SPK and DAF Required Reading](https://naif.jpl.nasa.gov/naif/documentation.html) | The ephemeris file format |
| [ERFA](https://github.com/liberfa/erfa), derived from IAU SOFA (BSD 3-clause) | IAU 2006 precession, IAU 2000B nutation, Earth rotation, light deflection and aberration |
| IERS Conventions (2010) | Earth orientation models |
| US Naval Observatory ΔT tables | Difference between Terrestrial Time and Universal Time |
| Morrison & Stephenson (2004) | Long-term ΔT outside the observed range |
| Bretagnon & Francou (1988), VSOP87, as distributed by IMCCE | Analytical series for the Sun and planets (feature `analytic`) |
| Chapront & Francou (2003), ELP/MPP02, as distributed by Paris Observatory | Analytical series for the Moon (feature `analytic`) |
| Morrison, Stephenson, Hohenkerk & Zawilski (2021), Addendum 2020 to "Measurement of the Earth's rotation: 720 BC to AD 2015", Proc. R. Soc. A 477 | ΔT from 720 BC to 1657 |
| Hipparcos, the New Reduction (van Leeuwen 2007), via NASA HEASARC | Star positions, proper motions and parallaxes |
| [IAU Catalog of Star Names](https://www.iau.org/public/themes/naming_stars/) (IAU Working Group on Star Names) | Star names and visual magnitudes |
| Reid & Brunthaler (2004) | Position of the Galactic Centre (Sgr A*) |
| Hilton (2005); Harris (1961); Meeus, *Astronomical Algorithms* ch. 45 | Planetary magnitudes and Saturn's rings |
| [JPL Small-Body Database](https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html); Bowell et al. (1989) | Asteroid H and G values, radii and the H–G magnitude law |
| Chapront et al., as given in Meeus ch. 47 and 50 | Mean lunar node, perigee and anomaly |
| Neely (1988) | Orbital elements of the Uranian points |
| Krusinski (1995) | The Krusinski-Pisa-Goelzer house system |
| Gauquelin, *L'influence des astres* (1955) and later works | The sectors of the diurnal circle |
| *Explanatory Supplement to the Astronomical Almanac*, 3rd ed. | The apparent-position pipeline |
| Holden, *The Elements of House Division*; Meeus, *Astronomical Algorithms* | House systems and general reference |

Licence terms for the transcribed tables and formulae are in [NOTICE](NOTICE).

## Known limits of the newer features

- The interpolated lunar apogee and perigee follow this library's own construction (a curve
  through the Moon's actual apsides). Other publishers construct theirs differently, so
  values between apsides will not agree exactly.
- Of the hypothetical bodies, Kronos and Isis have been checked against an independent
  reference. The other seven use the same method with published elements but have not been
  independently checked.
- The Krusinski house system has been tested for its defining properties only.
- The Gauquelin sectors are cusps on the ecliptic. A body with ecliptic latitude belongs, in
  Gauquelin's own sense, to the sector given by its own rising, culmination and setting,
  which is not calculated. Beyond the polar circles, where the semi-arcs are undefined, each
  quadrant is divided into nine equal parts of longitude; this fallback has no independent
  reference.

- The times of yogas and nakshatra changes are tested for internal consistency (each change
  falls where the longitude or sum reaches its boundary) but have not yet been compared with
  a printed almanac. `tests/fixtures/almanac_panchanga.json` is ready to take such entries:
  local clock time, offset from UTC, ayanamsha and scheme. `tests/almanac.rs` checks every
  entry to a tolerance of two minutes unless the entry sets its own.
- The bounds of Abhijit are the commonly published ones. Traditions that place it elsewhere,
  or that divide it into padas of its own, are not covered; the unequal-division searches can
  be given other bounds.
- Yoga, nakshatra and boundary searches are geocentric only.

## Not yet implemented

- Async wrappers for the bulk functions.
- Pluto in the analytical fallback (see *Analytical fallback*).

## Examples

```bash
cargo run --release --example positions
```

`positions` is a quick start. `panchanga` shows yogas, nakshatras in both schemes and the
unequal-division searches. `bulk` shows the bulk functions with timings, `timing` and `stations_timing` report speeds, and
`build_station_table` generates the station table file (as does `astro-calc-build stations`). The other examples and the Python
scripts in `tools/` are maintenance aids: they regenerate test fixtures and data, and are
not part of the published crate.

## Tests

```bash
cargo test --release
```

Tests that need ephemeris files are skipped when the files are absent. They use whichever
planetary file `data/` holds, from any `astro-calc-build` tier. The tests in
`tests/long_range.rs` cover dates beyond DE440 (1550–2650) and run only when a longer file
is installed (tier 3 or 4); otherwise they report that they were skipped.

## Licence

Licensed under either of

- the MIT licence ([LICENSE-MIT](LICENSE-MIT)), or
- the Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE)),

at your option. Third-party attributions are in [NOTICE](NOTICE).

Unless you explicitly state otherwise, any contribution intentionally submitted for
inclusion in this work shall be dual licensed as above, without any additional terms or
conditions.