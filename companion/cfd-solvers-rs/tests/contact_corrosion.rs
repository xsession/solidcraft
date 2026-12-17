//! `contact_corrosion`: the published rates worked out by hand, splitting the years into pieces,
//! a surface warmer or colder than the air, pores in gold, a sliding contact and one that is
//! parked, a voltage that breaks the film, and refusals.
use cfd_solvers::case::contact_corrosion::{first_year, indoor_film, surface_humidity, Air, Metal};
use cfd_solvers::case::Case;
use serde_json::{json, Value};

fn run(case: Value, tag: &str) -> Value {
    let case: Case = serde_json::from_value(case).unwrap();
    let dir = std::env::temp_dir().join(format!("cfd_corrosion_{}_{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let m = case.run(&dir).unwrap();
    assert!(m.execution_completed && m.capabilities.iter().any(|c| c == "contact_corrosion_v1"));
    let report = serde_json::from_str(&std::fs::read_to_string(dir.join("corrosion_report.json")).unwrap()).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    report
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

fn last(v: &Value) -> f64 {
    num(v.as_array().unwrap().last().unwrap())
}

fn close(a: f64, b: f64, part: f64) {
    assert!((a - b).abs() <= part * b.abs(), "{a} against {b}");
}

fn bare(metal: &str) -> Value {
    json!({"name": metal, "layers": [{"metal": metal}]})
}

/// Room air with 2 ppb of hydrogen sulphide.
fn room() -> Value {
    json!({"name": "room", "days": 365.25, "temperature_c": 20.0, "relative_humidity_pct": 50.0, "air": {"h2s_ppb": 2.0}})
}

/// A gold-plated pair over nickel over copper with `pores` through the gold and `under` through the nickel.
fn plated(pores: f64, under: f64) -> Value {
    let layers = json!([{"metal": "gold", "thickness_m": 4e-7, "pores_per_cm2": pores},
                        {"metal": "nickel", "thickness_m": 2e-6, "pores_per_cm2": under}, {"metal": "copper"}]);
    json!({"solver": "contact_corrosion", "years": 10.0, "periods": [room()],
        "surfaces": [{"name": "pin", "layers": layers}, {"name": "socket", "layers": layers}],
        "contact": {"surfaces": ["pin", "socket"], "force_n": 1.0}})
}

#[test]
fn the_published_rates_come_out_as_worked_by_hand() {
    let air = Air { h2s_ppb: 2.0, so2_ppb: 1.0, ..Default::default() };
    // 45.30 * 2 + 3.90 + 1.04 * 50 + 0.79 * 20 = 162.3 and 5.71 * 2 + 7.30 + 0.17 * 50 + 20 = 47.22 angstroms.
    close(indoor_film(Metal::Silver, &air, 50.0, 20.0), 162.3e-10, 1e-9);
    close(indoor_film(Metal::Copper, &air, 50.0, 20.0), 47.22e-10, 1e-9);
    // Zinc at 10 °C, 80 %, Pd = 10 (so2 4.771 ppb) and Sd = 10 mg/(m2 day):
    // 0.0129 * 10^0.44 * e^3.68 + 0.0175 * 10^0.57 * e^(0.64 + 0.85) = 1.4085 + 0.2884 um.
    let air = Air { so2_ppb: 10.0 / (2.62 * 0.8), chloride_mg_per_m2_day: 10.0, ..Default::default() };
    let (loss, b) = first_year(Metal::Zinc, &air, 80.0, 10.0).unwrap();
    close(loss, 1.697e-6, 2e-3);
    assert_eq!(b, 0.813);
    // Steel is at its worst near 10 °C when only sulphur dioxide is there.
    let dry = Air { so2_ppb: 5.0, ..Default::default() };
    let steel = |t| first_year(Metal::Steel, &dry, 80.0, t).unwrap().0;
    assert!(steel(10.0) > steel(0.0) && steel(10.0) > steel(25.0));
    assert!(first_year(Metal::Gold, &dry, 80.0, 10.0).is_none());
}

#[test]
fn a_film_grows_by_the_law_however_the_years_are_split() {
    let outdoors = |days: f64| {
        json!({"name": "coast", "days": days, "temperature_c": 12.0, "relative_humidity_pct": 78.0, "outdoor": true,
               "air": {"so2_ppb": 3.0, "chloride_mg_per_m2_day": 40.0}})
    };
    let case = |periods: Value, years: f64| json!({"solver": "contact_corrosion", "years": years, "periods": periods, "surfaces": [bare("copper"), bare("zinc")]});
    let first = run(case(json!([outdoors(365.25)]), 1.0), "first");
    let eight = run(case(json!([outdoors(365.25)]), 8.0), "eight");
    let split = run(case(json!([outdoors(10.0), outdoors(33.3)]), 8.0), "split");
    for (i, b) in [(0, 0.667), (1, 0.813)] {
        let lost = |r: &Value| last(&r["surfaces"][i]["metal_lost_m"]);
        close(lost(&eight) / lost(&first), 8f64.powf(b), 1e-6);
        close(lost(&split), lost(&eight), 1e-6);
    }
    // Indoors the film grows evenly: ten years of silver at 158.4 angstroms in 30 days.
    let silver = run(json!({"solver": "contact_corrosion", "years": 10.0, "periods": [room()], "surfaces": [bare("silver")]}), "silver");
    close(last(&silver["surfaces"][0]["film_m"]), 158.4e-10 * 3652.5 / 30.0, 1e-6);
    assert_eq!(silver["periods"][0]["severity"], "G1");
    assert_eq!(silver["contact"], Value::Null);
}

#[test]
fn a_warm_surface_is_drier_and_a_cold_one_gathers_dew() {
    // Air at 20 °C and 50 % has its dew point near 9.3 °C.
    assert!(surface_humidity(20.0, 50.0, 9.2) > 100.0 && surface_humidity(20.0, 50.0, 9.4) < 100.0);
    let at = |rise: f64| {
        let mut air = room();
        air["surface_rise_k"] = json!(rise);
        air["outdoor"] = json!(true);
        air["air"] = json!({"so2_ppb": 5.0});
        run(json!({"solver": "contact_corrosion", "years": 1.0, "periods": [air], "surfaces": [bare("copper")]}), &format!("rise{rise}"))
    };
    let (cold, same, warm) = (at(-12.0), at(0.0), at(15.0));
    let film = |r: &Value| last(&r["surfaces"][0]["film_m"]);
    assert!(film(&cold) > 3.0 * film(&same) && film(&warm) < 0.5 * film(&same), "{} {} {}", film(&cold), film(&same), film(&warm));
    close(num(&cold["dew_days"]), 365.25, 1e-6);
    assert!(cold["periods"][0]["dew"] == true && cold["notes"].to_string().contains("Dew") && num(&same["dew_days"]) == 0.0);
}

#[test]
fn pores_through_the_gold_and_the_nickel_spoil_a_plated_contact() {
    let r = |case: Value, tag: &str| {
        let c = run(case, tag);
        let ohms = c["contact"]["resistance_ohm"].as_array().unwrap().clone();
        (num(&ohms[0]), last(&c["contact"]["resistance_ohm"]), last(&c["surfaces"][0]["pore_cover"]))
    };
    // A clean gold spot: 2 a / rho with area 1 N / 1.5 GPa.
    let (clean, kept, cover) = r(plated(0.0, 500.0), "tight");
    let a = (1.0 / 1.5e9 / std::f64::consts::PI).sqrt();
    close(clean, 2.21e-8 / (2.0 * a), 1e-6);
    assert!(kept == clean && cover == 0.0);
    // Pores that stop at sound nickel do nothing; those that reach the copper spread.
    let (_, stopped, cover) = r(plated(500.0, 0.0), "nickel");
    assert!(stopped == clean && cover == 0.0);
    let (_, spoiled, cover) = r(plated(500.0, 500.0), "porous");
    // Film 34.3... angstroms in 30 days (2 ppb, 50 %, 20 °C: 39.92), 300 times that out from each pore.
    let reach = 39.92e-10 * 3652.5 / 30.0 * 300.0;
    close(cover, 1.0 - (-std::f64::consts::PI * reach * reach * 500e4f64).exp(), 1e-6);
    assert!(spoiled > clean, "{spoiled} against {clean}");
    let (_, fewer, _) = r(plated(500.0, 50.0), "fewer");
    assert!(fewer > clean && fewer < spoiled);
}

/// A silver slip ring and its brush, turning or parked.
fn ring(passes: f64, wear: f64, current: f64) -> Value {
    let mut air = room();
    air["passes_per_day"] = json!(passes);
    air["current_a"] = json!(current);
    json!({"solver": "contact_corrosion", "years": 5.0, "periods": [air],
        "surfaces": [{"name": "ring", "layers": [{"metal": "silver", "thickness_m": 1e-5}, {"metal": "copper"}], "wear_m_per_pass": wear}, bare("silver")],
        "contact": {"surfaces": ["ring", "silver"], "force_n": 0.5, "limit_ohm": 0.05}})
}

#[test]
fn sliding_keeps_a_ring_clean_until_its_silver_is_worn_through() {
    let turning = run(ring(1000.0, 0.0, 0.0), "turning");
    let parked = run(ring(0.0, 0.0, 0.0), "parked");
    let ohm = |r: &Value| last(&r["contact"]["resistance_ohm"]);
    assert!(ohm(&turning) < 1e-3 && ohm(&parked) > 100.0 * ohm(&turning), "{} {}", ohm(&turning), ohm(&parked));
    assert!(turning["contact"]["limit_reached_after_days"].is_null());
    close(num(&parked["contact"]["highest_ohm"]), ohm(&parked), 1e-9);
    assert!(num(&parked["contact"]["limit_reached_after_days"]) > 30.0);
    // 10 um go by 1000 passes a day of 1e-11 m and by tarnishing, 0.6 of 158.4 angstroms in 30 days:
    // 10.317 nm a day, 969.3 days; then the copper is outside.
    let worn = run(ring(1000.0, 1e-11, 0.0), "worn");
    let gone = num(&worn["surfaces"][0]["layers_gone_after_days"][0]);
    assert!((969.2..=970.4).contains(&gone), "{gone}");
    assert_eq!(worn["surfaces"][0]["outside_now"], "copper");
    close(num(&worn["contact"]["galvanic_v"]), 0.20, 1e-9);
}

#[test]
fn enough_voltage_breaks_the_film_and_the_contact_heats_itself() {
    let mut case = ring(0.0, 0.0, 5.0);
    case["contact"]["heating_k_per_w"] = json!(5.0);
    let r = run(case, "loaded");
    let c = &r["contact"];
    // Five years of film would insulate; 5 A breaks through it and drops 0.4 V: 2 W, 10 K.
    assert!(last(&c["resistance_ohm"]) > 1.0);
    close(last(&c["resistance_with_current_ohm"]), 0.08, 1e-6);
    close(last(&c["temperature_c"]), 30.0, 1e-6);
    assert!(num(&c["film_broken_through_days"]) > 365.0, "{c}");
}

#[test]
fn other_vapours_and_heat_count_where_given() {
    let mut case = plated(0.0, 0.0);
    case["other_vapours"] = json!([{"name": "acetic acid", "ppb": 100.0, "film_m_per_month_per_ppb": {"gold": 0.0, "nickel": 1e-11}}]);
    case["surfaces"][0]["layers"] = json!([{"metal": "nickel"}]);
    let r = run(case.clone(), "acid");
    close(last(&r["surfaces"][0]["film_m"]), 1e-9 * 3652.5 / 30.0, 1e-6);
    case["activation_kj_per_mol"] = json!(50.0);
    case["periods"][0]["temperature_c"] = json!(40.0);
    let hot = run(case, "hot");
    let faster = (50e3 / 8.314 * (1.0f64 / 293.15 - 1.0 / 313.15)).exp();
    close(last(&hot["surfaces"][0]["film_m"]), faster * 1e-9 * 3652.5 / 30.0, 1e-6);
}

#[test]
fn refusals_name_what_is_wrong() {
    for (pointer, value, words) in [
        ("/years", json!(0.0), "years"),
        ("/periods", json!([]), "periods"),
        ("/periods/0/relative_humidity_pct", json!(130.0), "humidity"),
        ("/surfaces/1/name", json!("pin"), "different names"),
        ("/surfaces/0/layers/2/thickness_m", json!(1e-3), "thickness"),
        ("/surfaces/0/layers/0/thickness_m", Value::Null, "thickness"),
        ("/contact/surfaces/1", json!("ghost"), "ghost"),
        ("/contact/force_n", json!(0.0), "force"),
    ] {
        let mut case = plated(1.0, 1.0);
        match case.pointer_mut(pointer) {
            Some(v) => *v = value,
            None => case["surfaces"][0]["layers"][2]["thickness_m"] = value,
        }
        let case: Case = serde_json::from_value(case).unwrap();
        let dir = std::env::temp_dir().join(format!("cfd_corrosion_{}_bad{}", std::process::id(), pointer.replace('/', "_")));
        let why = case.run(&dir).unwrap_err().to_string();
        assert!(why.contains(words), "{pointer}: {why}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
