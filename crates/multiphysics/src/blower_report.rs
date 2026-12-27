//! A blower study's report: text, tables and charts as plain drawing marks, written as a web page
//! here ([`html`]) and as a PDF by the file crate. Every number comes from a finished run; what was
//! not run is said to be missing.
use crate::blower;
use crate::blower_study::{self as study, Equal, Plan, Row};
use cad_geom::det::DetMath;
use serde_json::Value;

/// Colours by role; the first four series follow the order that stays apart for colour-blind
/// readers.
pub const INK: [u8; 3] = [0x19, 0x19, 0x19];
pub const DIM: [u8; 3] = [0x66, 0x66, 0x66];
pub const GRID: [u8; 3] = [0xE4, 0xE4, 0xE4];
pub const SERIES: [[u8; 3]; 4] = [[0x25, 0x7D, 0xE0], [0xF4, 0x72, 0x30], [0x00, 0xB8, 0x94], [0x6A, 0x4C, 0xE2]];

/// A chart's drawing, in points, y downwards.
#[derive(Clone, Debug, PartialEq)]
pub enum Mark {
    Line { points: Vec<[f64; 2]>, colour: [u8; 3], width: f64 },
    Fill { points: Vec<[f64; 2]>, colour: [u8; 3] },
    /// `align`: 0 starts, 0.5 is centred on, 1 ends at the point.
    Text { at: [f64; 2], text: String, size: f64, colour: [u8; 3], align: f64 },
}

#[derive(Clone, Debug, PartialEq)]
pub struct Chart {
    pub title: String,
    pub size: [f64; 2],
    pub marks: Vec<Mark>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Block {
    Heading(String),
    Text(String),
    Table { head: Vec<String>, rows: Vec<Vec<String>> },
    Chart(Chart),
}

pub struct Report {
    pub title: String,
    pub blocks: Vec<Block>,
}

/// One line or set of points of a chart.
pub struct Series {
    pub name: String,
    pub points: Vec<[f64; 2]>,
    pub colour: [u8; 3],
    pub dots: bool,
    pub line: bool,
}

const WIDE: f64 = 500.0;
const HIGH: f64 = 250.0;

fn log10(x: f64) -> f64 {
    x.max(1e-300).det_log10()
}

/// Round steps that cut a range into four to eight parts.
fn ticks(low: f64, high: f64) -> Vec<f64> {
    let span = (high - low).max(1e-12);
    let size = (log10(span / 5.0).floor() * std::f64::consts::LN_10).det_exp();
    let step = [1.0, 2.0, 5.0, 10.0].into_iter().map(|k| k * size).find(|s| span / s <= 8.0).unwrap_or(size * 10.0);
    let first = (low / step).ceil() as i64;
    (first..first + 20).map(|i| i as f64 * step).take_while(|v| *v <= high + 1e-9 * span).collect()
}

fn number(v: f64) -> String {
    let places = if v.abs() >= 100.0 || v.fract().abs() < 1e-9 {
        0
    } else if v.abs() >= 10.0 || (v * 10.0).fract().abs() < 1e-6 {
        1
    } else {
        2
    };
    let text = format!("{v:.places$}");
    if text.trim_start_matches(['-', '0', '.']).is_empty() { "0".into() } else { text }
}

/// Lines or points over two axes; `logarithmic` for the frequency axis.
pub fn plot(title: &str, across: &str, up: &str, series: &[Series], logarithmic: bool) -> Option<Chart> {
    let turn = |x: f64| if logarithmic { log10(x) } else { x };
    let all = || series.iter().flat_map(|s| &s.points).filter(|p| p.iter().all(|v| v.is_finite()) && (!logarithmic || p[0] > 0.0));
    let range = |axis: usize| all().map(|p| if axis == 0 { turn(p[0]) } else { p[1] }).fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v), b.max(v)));
    let ((x0, x1), (y0, y1)) = (range(0), range(1));
    if x0 > x1 {
        return None;
    }
    let widen = |a: f64, b: f64| if b - a < 1e-9 { (a - 0.5 * a.abs().max(1.0), b + 0.5 * b.abs().max(1.0)) } else { (a - 0.05 * (b - a), b + 0.05 * (b - a)) };
    let (x0, x1) = if logarithmic { (x0, x1.max(x0 + 0.1)) } else { widen(x0, x1) };
    let (y0, y1) = widen(y0, y1);
    let legend = if series.len() > 1 { 16.0 * series.len().div_ceil(3) as f64 } else { 0.0 };
    let (left, right, top, bottom) = (46.0, WIDE - 10.0, 22.0 + legend, HIGH + legend - 34.0);
    let place = |p: &[f64; 2]| [left + (turn(p[0]) - x0) / (x1 - x0) * (right - left), bottom - (p[1] - y0) / (y1 - y0) * (bottom - top)];
    let mut marks = Vec::new();
    let text = |at: [f64; 2], text: String, size: f64, align: f64, colour: [u8; 3]| Mark::Text { at, text, size, colour, align };
    for v in ticks(y0, y1) {
        let y = bottom - (v - y0) / (y1 - y0) * (bottom - top);
        marks.push(Mark::Line { points: vec![[left, y], [right, y]], colour: GRID, width: 0.6 });
        marks.push(text([left - 5.0, y + 3.0], number(v), 8.5, 1.0, DIM));
    }
    let steps = if logarithmic {
        [20.0, 50.0, 100.0, 200.0, 500.0, 1000.0, 2000.0, 5000.0, 10_000.0, 20_000.0].into_iter().filter(|f| (x0..=x1).contains(&log10(*f))).collect()
    } else {
        ticks(x0, x1)
    };
    for v in steps {
        let x = left + (turn(v) - x0) / (x1 - x0) * (right - left);
        marks.push(Mark::Line { points: vec![[x, bottom], [x, bottom + 3.0]], colour: DIM, width: 0.6 });
        marks.push(text([x, bottom + 13.0], number(v), 8.5, 0.5, DIM));
    }
    marks.push(Mark::Line { points: vec![[left, bottom], [right, bottom]], colour: DIM, width: 0.8 });
    marks.push(text([0.5 * (left + right), bottom + 27.0], across.into(), 9.0, 0.5, DIM));
    marks.push(text([4.0, 12.0], up.into(), 9.0, 0.0, DIM));
    for (i, s) in series.iter().enumerate() {
        let points: Vec<[f64; 2]> = s.points.iter().filter(|p| p.iter().all(|v| v.is_finite()) && (!logarithmic || p[0] > 0.0)).map(place).collect();
        if s.line && points.len() > 1 {
            marks.push(Mark::Line { points: points.clone(), colour: s.colour, width: if points.len() > 100 { 1.0 } else { 1.8 } });
        }
        if s.dots || points.len() == 1 {
            for p in &points {
                marks.push(Mark::Fill { points: disc(*p, 4.5), colour: [255; 3] });
                marks.push(Mark::Fill { points: disc(*p, 3.5), colour: s.colour });
            }
        }
        if series.len() > 1 {
            let at = [left + (i % 3) as f64 * 150.0, 26.0 + 16.0 * (i / 3) as f64];
            marks.push(Mark::Fill { points: disc([at[0] + 4.0, at[1] - 3.0], 4.0), colour: s.colour });
            marks.push(text([at[0] + 12.0, at[1]], s.name.clone(), 9.0, 0.0, INK));
        }
    }
    Some(Chart { title: title.into(), size: [WIDE, HIGH + legend], marks })
}

fn disc(c: [f64; 2], r: f64) -> Vec<[f64; 2]> {
    (0..16).map(|i| f64::from(i) * std::f64::consts::TAU / 16.0).map(|a| [c[0] + r * a.det_cos(), c[1] + r * a.det_sin()]).collect()
}

/// Bars to either side of nought, one for each name.
pub fn bars(title: &str, unit: &str, values: &[(String, f64)]) -> Option<Chart> {
    let most = values.iter().map(|(_, v)| v.abs()).fold(0.0, f64::max);
    if values.is_empty() || !most.is_finite() {
        return None;
    }
    let most = most.max(0.5);
    let (middle, reach) = (330.0, 120.0);
    let high = 26.0 + 22.0 * values.len() as f64;
    let mut marks = vec![Mark::Text { at: [4.0, 12.0], text: unit.into(), size: 9.0, colour: DIM, align: 0.0 }];
    for (i, (name, v)) in values.iter().enumerate() {
        let y = 30.0 + 22.0 * i as f64;
        let x = middle + v / most * reach;
        marks.push(Mark::Fill { points: vec![[middle, y - 6.0], [x, y - 6.0], [x, y + 6.0], [middle, y + 6.0]], colour: if *v <= 0.0 { SERIES[0] } else { SERIES[1] } });
        marks.push(Mark::Text { at: [4.0, y + 3.0], text: name.clone(), size: 9.0, colour: INK, align: 0.0 });
        marks.push(Mark::Text { at: [if *v < 0.0 { x - 5.0 } else { x + 5.0 }, y + 3.0], text: format!("{v:+.1}"), size: 9.0, colour: INK, align: if *v < 0.0 { 1.0 } else { 0.0 } });
    }
    marks.push(Mark::Line { points: vec![[middle, 18.0], [middle, high]], colour: DIM, width: 0.8 });
    Some(Chart { title: title.into(), size: [WIDE, high + 4.0], marks })
}

/// A finished run: its name, its row and the solver's report.
pub struct Finished {
    pub name: String,
    pub row: Row,
    pub report: Value,
}

/// The spectrum of a microphone: frequency (Hz) and level (dB) up to what the grid carries.
pub fn spectrum(report: &Value, microphone: &str) -> Vec<[f64; 2]> {
    let Some(mic) = report["microphones"].as_array().into_iter().flatten().find(|m| m["name"] == microphone) else { return Vec::new() };
    let list = |key: &str| mic["spectrum"][key].as_array().cloned().unwrap_or_default();
    let limit = report["valid_up_to_hz"].as_f64().unwrap_or(f64::MAX).min(20_000.0);
    list("frequency_hz").iter().zip(&list("level_db")).filter_map(|(f, l)| Some([f.as_f64()?, l.as_f64()?])).filter(|p| p[0] >= 20.0 && p[0] <= limit).collect()
}

/// Third-octave bands of a microphone.
pub fn bands(report: &Value, microphone: &str) -> Vec<[f64; 2]> {
    let mic = report["microphones"].as_array().into_iter().flatten().find(|m| m["name"] == microphone);
    mic.and_then(|m| m["bands"].as_array()).into_iter().flatten().filter_map(|b| Some([b["centre_hz"].as_f64()?, b["level_db"].as_f64()?])).filter(|p| p[0] >= 20.0).collect()
}

fn show(v: Option<f64>, places: usize) -> String {
    v.map_or_else(|| "–".into(), |v| format!("{v:.places$}"))
}

fn strings(list: &[&str]) -> Vec<String> {
    list.iter().map(|s| (*s).to_owned()).collect()
}

/// The report of a study from its finished runs.
pub fn report(plan: &Plan, runs: &[Finished], noise_exponent: f64) -> Report {
    let mut out = Vec::new();
    let name = |id: &str| plan.variants.iter().find(|v| v.id == id).map_or_else(|| id.to_owned(), |v| v.name.clone());
    let base = plan.base.as_str();
    let rows: Vec<Row> = runs.iter().map(|r| r.row.clone()).collect();
    let heading = |out: &mut Vec<Block>, t: &str| out.push(Block::Heading(t.into()));
    let text = |out: &mut Vec<Block>, t: String| out.push(Block::Text(t));

    heading(&mut out, "What was run");
    text(&mut out, format!(
        "{} of the study's {} runs are finished. Every figure below comes from one of them: a time-dependent simulation of the turning fan on a lattice (D3Q19, large-eddy simulation with a Smagorinsky model), with sound carried to the microphones by the Ffowcs Williams-Hawkings integral over a surface round the fan. Nothing here is a measurement. Motor, bearing and structure-borne noise are not in it.",
        runs.len(), plan.runs.len()
    ));
    heading(&mut out, "The fans");
    let mut table = Vec::new();
    for v in &plan.variants {
        let size = v.design.outer_size();
        let (shake, mass, _) = v.design.balance(1.3);
        table.push(vec![v.name.clone(), v.basis.clone(), format!("{:.1} × {:.1} × {:.1}", size[0], size[1], size[2]), format!("{shake:.3}"), format!("{mass:.2}"), format!("{:.2}", v.design.blade_stress(4000.0, 1.3, 125.0))]);
    }
    out.push(Block::Table { head: strings(&["Fan", "Based on", "Outer size, mm", "Imbalance, g·mm", "Impeller, g", "Blade stress, MPa"]), rows: table });

    let open = |r: &&Row| r.blockage.inlet == 0.0 && r.blockage.outlet == 0.0;
    // The changes at the original's own conditions: open, at its fastest measured speed with sound.
    let reference = rows.iter().filter(|r| r.variant == base && r.mean_dba().is_some()).filter(open).max_by(|a, b| a.rpm.total_cmp(&b.rpm)).cloned();
    if let Some(first) = &reference {
        heading(&mut out, "Each change against the original");
        let same: Vec<Row> = rows.iter().filter(|r| r.blockage == first.blockage && r.rpm == first.rpm && r.fin_loss == first.fin_loss && r.cell_mm == first.cell_mm).cloned().collect();
        let here = study::rank(base, &same, noise_exponent);
        out.extend(bars(
            "Noise at equal flow",
            "Change in dB(A), mean of all microphones; the fan turned at the speed that gives the original's flow",
            &here.iter().map(|r| (name(&r.variant), r.noise_at_equal_flow_db)).collect::<Vec<_>>(),
        ).map(Block::Chart));
        let doubt = same.iter().flat_map(|r| r.noise_dba.iter().map(|n| n.2.abs())).fold(0.0, f64::max);
        out.push(Block::Table {
            head: strings(&["Fan", "Noise at equal flow, dB(A)", "at equal speed, dB(A)", "Flow, %", "Static pressure, %", "Shaft power, %"]),
            rows: here.iter().map(|r| vec![name(&r.variant), format!("{:+.1}", r.noise_at_equal_flow_db), format!("{:+.1}", r.noise_db), format!("{:+.1}", r.flow_percent), format!("{:+.1}", r.static_pressure_percent), format!("{:+.1}", r.power_percent)]).collect(),
        });
        text(&mut out, format!(
            "All at {:.0} rpm with open inlets and outlet. Noise is carried to equal flow with {noise_exponent:.1} × 10 log10 of the speed. The two halves of the records differ by up to {doubt:.1} dB, so smaller differences between fans say nothing.",
            first.rpm
        ));
        // At equal pressure and cooling, at the user's place.
        let mut table = Vec::new();
        for other in same.iter().filter(|r| r.variant != base) {
            let at = |what| study::at_equal(first, other, what, "user", noise_exponent).map(|(db, rpm)| format!("{db:+.1} ({rpm:.0} rpm)")).unwrap_or_else(|| "–".into());
            table.push(vec![name(&other.variant), at(Equal::Speed), at(Equal::Flow), at(Equal::StaticPressure)]);
        }
        if !table.is_empty() {
            out.push(Block::Table { head: strings(&["Fan, at the user's place", "Equal speed, dB(A)", "Equal flow and cooling, dB(A)", "Equal static pressure, dB(A)"]), rows: table });
        }

        // Spectra: the original against the combined, or the best.
        let best = plan.variants.iter().rev().map(|v| v.id.as_str()).find(|id| *id == "combined" && same.iter().any(|r| r.variant == *id)).map(str::to_owned).or_else(|| here.first().map(|r| r.variant.clone()));
        if let Some(best) = best {
            let of = |id: &str| runs.iter().find(|r| r.row == *same.iter().find(|s| s.variant == id).unwrap_or(first));
            for (mic, _) in study::microphones().into_iter().filter(|(m, _)| ["user", "above the inlet"].contains(m)) {
                let line = |id: &str, colour| of(id).map(|r| Series { name: name(id), points: bands(&r.report, mic), colour, dots: false, line: true });
                let series: Vec<Series> = [line(base, SERIES[0]), line(&best, SERIES[1])].into_iter().flatten().collect();
                out.extend(plot(&format!("Third-octave bands, {mic}"), "Frequency, Hz", "Level, dB", &series, true).map(Block::Chart));
                let line = |id: &str, colour| of(id).map(|r| Series { name: name(id), points: spectrum(&r.report, mic), colour, dots: false, line: true });
                let series: Vec<Series> = [line(base, SERIES[0]), line(&best, SERIES[1])].into_iter().flatten().collect();
                out.extend(plot(&format!("Spectrum, {mic}"), "Frequency, Hz", "Level, dB", &series, true).map(Block::Chart));
            }
        }
    } else {
        text(&mut out, "No run of the original with sound and open inlets is finished, so the changes cannot be compared yet.".into());
    }

    // Two fans at most in the charts over conditions: the original and the last fan run in as many.
    let count = |id: &str| rows.iter().filter(|r| r.variant == id).count();
    let other = plan.variants.iter().filter(|v| v.id != base).max_by_key(|v| (count(&v.id), v.id == "combined")).map(|v| v.id.clone()).filter(|id| count(id) > 0);
    let pair: Vec<&str> = std::iter::once(base).chain(other.as_deref()).collect();
    let over = |pick: &dyn Fn(&Row) -> bool, x: &dyn Fn(&Row) -> Option<f64>, y: &dyn Fn(&Row) -> Option<f64>| -> Vec<Series> {
        pair.iter().enumerate().filter_map(|(i, id)| {
            let mut points: Vec<[f64; 2]> = rows.iter().filter(|r| r.variant == *id && pick(r)).filter_map(|r| Some([x(r)?, y(r)?])).collect();
            points.sort_by(|a, b| a[0].total_cmp(&b[0]));
            (points.len() > 1).then(|| Series { name: name(id), points, colour: SERIES[i], dots: true, line: true })
        }).collect()
    };
    // The condition most runs share.
    let common = |get: &dyn Fn(&Row) -> f64| {
        let mut values: Vec<f64> = rows.iter().map(get).collect();
        values.sort_by(f64::total_cmp);
        values.chunk_by(|a, b| a == b).max_by_key(|c| c.len()).map_or(0.0, |c| c[0])
    };
    let (rpm, fins, cell) = (common(&|r| r.rpm), common(&|r| r.fin_loss), common(&|r| r.cell_mm));
    let mut charts = Vec::new();
    charts.extend(plot(&format!("Pressure against flow at {rpm:.0} rpm, open"), "Flow, m³/h", "Static pressure, Pa", &over(&|r| open(&r) && r.rpm == rpm && r.cell_mm == cell, &|r| r.flow_m3_per_h, &|r| r.static_pressure_pa), false));
    charts.extend(plot("Flow against speed, open", "Speed, rpm", "Flow, m³/h", &over(&|r| open(&r) && r.fin_loss == fins && r.cell_mm == cell, &|r| Some(r.rpm), &|r| r.flow_m3_per_h), false));
    charts.extend(plot("Noise against speed, open", "Speed, rpm", "Mean of all microphones, dB(A)", &over(&|r| open(&r) && r.fin_loss == fins && r.cell_mm == cell, &|r| Some(r.rpm), &|r| r.mean_dba()), false));
    charts.extend(plot(&format!("Noise against cooling at {rpm:.0} rpm, all blockages"), "Cooling, W/K", "Mean of all microphones, dB(A)", &over(&|r| r.rpm == rpm && r.cell_mm == cell, &|r| r.cooling_w_per_k, &|r| r.mean_dba()), false));
    if !charts.is_empty() {
        heading(&mut out, "Over speed and load");
        out.extend(charts.into_iter().map(Block::Chart));
    }

    let pattern = |r: &Row| r.blockage.pattern == blower::BlockPattern::Centred;
    for id in &pair {
        let at = |inlet: f64, outlet: f64, noise: bool| rows.iter().filter(|r| r.variant == *id && r.rpm == rpm && r.fin_loss == fins && pattern(r) && r.blockage.inlet == inlet && r.blockage.outlet == outlet).find(|r| !noise || r.mean_dba().is_some());
        let mut table = Vec::new();
        for inlet in study::SHARES {
            let mut line = vec![format!("{inlet:.0} %")];
            for outlet in study::SHARES {
                line.push(match (at(inlet, outlet, false), at(inlet, outlet, true).and_then(Row::mean_dba)) {
                    (None, _) => "not run".into(),
                    (Some(r), None) => show(r.flow_m3_per_h, 2),
                    (Some(r), Some(db)) => format!("{} / {db:.1} dB(A)", show(r.flow_m3_per_h, 2)),
                });
            }
            table.push(line);
        }
        if table.iter().flatten().filter(|c| *c == "not run").count() < 15 {
            heading(&mut out, &format!("Blocked openings: {}", name(id)));
            text(&mut out, format!("Flow in m³/h, and noise where it was run, at {rpm:.0} rpm; rows: share of the inlets covered, columns: share of the outlet."));
            out.push(Block::Table { head: strings(&["Inlet \\ outlet", "0 %", "25 %", "50 %", "75 %"]), rows: table });
        }
    }

    let front = study::pareto(&rows);
    if !front.is_empty() {
        heading(&mut out, "Best trade-offs");
        text(&mut out, "Runs that no other run beats in noise, flow and shaft power at once.".into());
        out.push(Block::Table {
            head: strings(&["Fan", "Inlet / outlet blocked", "rpm", "Noise, dB(A)", "Flow, m³/h", "Power, W"]),
            rows: front.iter().map(|i| &rows[*i]).map(|r| vec![name(&r.variant), format!("{:.0} / {:.0} %", r.blockage.inlet, r.blockage.outlet), format!("{:.0}", r.rpm), show(r.mean_dba(), 1), show(r.flow_m3_per_h, 2), show(r.shaft_power_w, 3)]).collect(),
        });
    }

    let mut cells: Vec<f64> = rows.iter().filter(|r| r.variant == base).filter(open).filter(|r| r.rpm == rpm && r.fin_loss == fins).map(|r| r.cell_mm).collect();
    cells.sort_by(f64::total_cmp);
    cells.dedup();
    if cells.len() > 1 {
        heading(&mut out, "How the grid changes the result");
        out.push(Block::Table {
            head: strings(&["Cells, mm", "Flow, m³/h", "Static pressure, Pa", "Shaft power, W", "Noise, dB(A)"]),
            rows: rows.iter().filter(|r| r.variant == base && r.rpm == rpm && r.fin_loss == fins).filter(open).map(|r| vec![format!("{}", r.cell_mm), show(r.flow_m3_per_h, 2), show(r.static_pressure_pa, 1), show(r.shaft_power_w, 3), show(r.mean_dba(), 1)]).collect(),
        });
    }

    heading(&mut out, "The runs' own checks");
    text(&mut out, "Imbalance: air created or lost inside the surface round the fan. Drift: how much the flow of the two halves of the record differs; a run with a large drift had not settled. Gap: how many cells lie across the narrowest gap beside the blades. Under two, the drag of the air in it and so the power and the noise are the grid's more than the fan's.".into());
    let gap = |r: &Row| plan.variants.iter().find(|v| v.id == r.variant).map(|v| v.design.cover_gap.min(v.design.tongue_gap).min(v.design.scroll_start_gap) / r.cell_mm);
    out.push(Block::Table {
        head: strings(&["Run", "Flow, m³/h", "Pressure, Pa", "Power, W", "dB(A)", "Imbalance, %", "Drift, %", "Gap, cells"]),
        rows: runs.iter().map(|r| vec![r.name.clone(), show(r.row.flow_m3_per_h, 2), show(r.row.static_pressure_pa, 1), show(r.row.shaft_power_w, 3), show(r.row.mean_dba(), 1), format!("{:+.1}", r.row.imbalance_percent), format!("{:+.1}", r.row.drift_percent), gap(&r.row).map_or_else(|| "–".to_owned(), |g| if g < 1.95 { format!("{g:.1} (too few)") } else { format!("{g:.1}") })]).collect(),
    });
    heading(&mut out, "Limits");
    let limit = rows.iter().map(|r| r.valid_up_to_hz).filter(|f| *f > 0.0).fold(f64::MAX, f64::min);
    let reach = if limit < f64::MAX { format!(" Sound above {:.0} Hz is not counted.", limit.min(20_000.0)) } else { String::new() };
    text(&mut out, format!("The walls' boundary layers are not resolved, so separation and broadband noise carry a model error that only finer grids or a measurement can size.{reach} Cooling is a separate estimate from the flow (laminar air between fins), not part of the flow simulation. The original is a reference blower of common size, not a measured product, unless the study was set up with one."));
    Report { title: plan.name.clone(), blocks: out }
}

fn escape(text: &str) -> String {
    text.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

fn hex(c: [u8; 3]) -> String {
    format!("#{:02x}{:02x}{:02x}", c[0], c[1], c[2])
}

/// A chart as SVG.
pub fn svg(chart: &Chart) -> String {
    let path = |points: &[[f64; 2]]| points.iter().map(|p| format!("{:.2},{:.2}", p[0], p[1])).collect::<Vec<_>>().join(" ");
    let mut out = format!("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {:.0} {:.0}\" role=\"img\" aria-label=\"{}\" font-family=\"Helvetica, Arial, sans-serif\">", chart.size[0], chart.size[1], escape(&chart.title));
    for mark in &chart.marks {
        out.push_str(&match mark {
            Mark::Line { points, colour, width } => format!("<polyline points=\"{}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{width}\" stroke-linejoin=\"round\"/>", path(points), hex(*colour)),
            Mark::Fill { points, colour } => format!("<polygon points=\"{}\" fill=\"{}\"/>", path(points), hex(*colour)),
            Mark::Text { at, text, size, colour, align } => {
                let anchor = if *align < 0.25 { "start" } else if *align > 0.75 { "end" } else { "middle" };
                format!("<text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{size}\" fill=\"{}\" text-anchor=\"{anchor}\">{}</text>", at[0], at[1], hex(*colour), escape(text))
            }
        });
    }
    out.push_str("</svg>");
    out
}

/// The report as one web page without anything from outside.
pub fn html(report: &Report) -> String {
    let mut out = format!(
        "<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\"><title>{0}</title><style>body{{font:15px/1.5 system-ui,sans-serif;color:#191919;background:#fff;max-width:860px;margin:2rem auto;padding:0 1rem}}table{{border-collapse:collapse;width:100%;font-size:13px;margin:1rem 0}}th,td{{border-bottom:1px solid #e4e4e4;padding:.3rem .5rem;text-align:left;vertical-align:top}}th{{color:#666;font-weight:600}}figure{{margin:1.5rem 0}}figcaption{{font-weight:600}}.wide{{overflow-x:auto}}</style></head><body><h1>{0}</h1>\n",
        escape(&report.title)
    );
    for block in &report.blocks {
        match block {
            Block::Heading(t) => out.push_str(&format!("<h2>{}</h2>\n", escape(t))),
            Block::Text(t) => out.push_str(&format!("<p>{}</p>\n", escape(t))),
            Block::Chart(c) => out.push_str(&format!("<figure><figcaption>{}</figcaption>{}</figure>\n", escape(&c.title), svg(c))),
            Block::Table { head, rows } => {
                let line = |cells: &[String], tag: &str| format!("<tr>{}</tr>", cells.iter().map(|c| format!("<{tag}>{}</{tag}>", escape(c))).collect::<String>());
                out.push_str(&format!("<div class=\"wide\"><table>{}{}</table></div>\n", line(head, "th"), rows.iter().map(|r| line(r, "td")).collect::<String>()));
            }
        }
    }
    out.push_str("</body></html>\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::blower_study::{Matrix, RunSettings};
    use serde_json::json;

    pub(crate) fn finished(plan: &Plan) -> Vec<Finished> {
        plan.runs.iter().enumerate().map(|(i, run)| {
            let louder = i as f64;
            let mic = |name: &str| json!({"name": name, "a_weighted_db": 30.0 + louder, "bands": [{"centre_hz": 100.0, "level_db": 20.0}, {"centre_hz": 1000.0, "level_db": 25.0}], "spectrum": {"frequency_hz": [100.0, 1000.0, 9000.0], "level_db": [10.0, 12.0, 5.0]}});
            let report = json!({"true_sound_speed": true, "valid_up_to_hz": 8000.0, "planes": [{"name": "outlet", "static_pressure_pa": 20.0}, {"name": "upper inlet", "flow_m3_per_s": 0.001}, {"name": "lower inlet", "flow_m3_per_s": 0.0005}],
                "rotor": {"torque_n_m": 0.0005, "shaft_power_w": 0.2}, "microphones": study::microphones().iter().map(|(n, _)| mic(n)).collect::<Vec<_>>()});
            Finished { name: run.name.clone(), row: plan.row_of(run, &report.to_string()).unwrap(), report }
        }).collect()
    }

    #[test]
    fn a_report_holds_its_numbers_and_no_others() {
        let mut plan = Plan::new("A & B", blower::variants(&blower::BlowerDesign::default())).unwrap();
        let empty = html(&report(&plan, &[], 5.0));
        assert!(empty.contains("0 of the study's 0 runs") && empty.contains("cannot be compared yet") && !empty.contains("<svg"));
        plan.add(&Matrix { variants: vec!["baseline".into(), "combined".into()], ..Matrix::default() }, &RunSettings::default()).unwrap();
        plan.add(&Matrix { variants: vec!["baseline".into(), "combined".into()], inlet: vec![25.0], ..Matrix::default() }, &RunSettings::default()).unwrap();
        let page = html(&report(&plan, &finished(&plan), 5.0));
        // The combined fan is 1 dB louder at the same flow in these made-up reports.
        assert!(page.contains("A &amp; B") && page.contains("+1.0") && page.contains("not run"));
        assert!(page.matches("<svg").count() >= 5);
        assert!(page.contains("Gap, cells") && page.contains("<td>2.0</td>") && page.contains("(too few)"));
        assert_eq!(page.matches("<td>").count(), page.matches("</td>").count());
        // Above the grid's limit nothing is drawn.
        assert_eq!(spectrum(&finished(&plan)[0].report, "user").len(), 2);
    }

    #[test]
    fn axes_have_round_steps() {
        assert_eq!(ticks(0.0, 10.0), [0.0, 2.0, 4.0, 6.0, 8.0, 10.0]);
        assert_eq!(ticks(21.3, 24.9).len(), 7);
        assert_eq!((number(2.5), number(0.25), number(-0.0), number(1000.0)), ("2.5".into(), "0.25".into(), "0".into(), "1000".into()));
    }
}
