//! A blower study's report as a PDF (A4, the standard Helvetica) and the study's results as a
//! folder of files.
use crate::{IoError, Result, safe_write};
use pdf_writer::{Content, Finish, Name, Pdf, Rect, Ref, Str, TextStr};
use solidcraft_multiphysics::blower_report::{Block, Chart, DIM, Finished, GRID, INK, Mark, Report};
use solidcraft_multiphysics::blower_study::{self, Plan};
use std::path::Path;

const PAGE: [f32; 2] = [595.0, 842.0];
const EDGE: f32 = 48.0;
const PLAIN: Name = Name(b"F1");
const BOLD: Name = Name(b"F2");

fn invalid(error: impl ToString) -> IoError {
    IoError::Invalid(error.to_string())
}

/// Text in the standard fonts' Windows encoding; what it lacks becomes a question mark.
fn encoded(text: &str) -> Vec<u8> {
    text.chars()
        .map(|c| match c {
            ' '..='~' | '\u{a0}'..='\u{ff}' => u8::try_from(u32::from(c)).unwrap_or(b'?'),
            '–' => 0x96,
            '—' => 0x97,
            '’' => 0x92,
            _ => b'?',
        })
        .collect()
}

/// Width of text in Helvetica of size 1, from its own table for the printable ASCII letters.
fn width(text: &[u8]) -> f32 {
    const W: [u16; 95] = [
        278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556, 556, 556, 556, 556, 556, 556, 556, 278, 278, 584, 584, 584, 556, 1015,
        667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 278, 278, 278, 469, 556, 333, 556, 556,
        500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584,
    ];
    text.iter().map(|b| f32::from(b.checked_sub(32).and_then(|i| W.get(usize::from(i))).copied().unwrap_or(556))).sum::<f32>() / 1000.0
}

fn wrap(text: &str, room: f32, size: f32) -> Vec<String> {
    let mut lines = vec![String::new()];
    for word in text.split_whitespace() {
        let last = lines.last().map_or("", String::as_str);
        let longer = if last.is_empty() { word.to_owned() } else { format!("{last} {word}") };
        if last.is_empty() || width(&encoded(&longer)) * size <= room {
            if let Some(l) = lines.last_mut() {
                *l = longer;
            }
        } else {
            lines.push(word.to_owned());
        }
    }
    lines
}

struct Pages {
    done: Vec<Content>,
    page: Content,
    /// Down from the top.
    y: f32,
}

impl Pages {
    fn room(&mut self, high: f32) {
        if self.y + high > PAGE[1] - EDGE {
            self.done.push(std::mem::replace(&mut self.page, Content::new()));
            self.y = EDGE;
        }
    }

    fn colour(&mut self, c: [u8; 3]) {
        let [r, g, b] = c.map(|v| f32::from(v) / 255.0);
        self.page.set_fill_rgb(r, g, b);
        self.page.set_stroke_rgb(r, g, b);
    }

    fn text(&mut self, text: &str, at: [f32; 2], size: f32, font: Name, colour: [u8; 3]) {
        self.colour(colour);
        self.page.begin_text().set_font(font, size).next_line(at[0], PAGE[1] - at[1]).show(Str(&encoded(text))).end_text();
    }

    fn paragraph(&mut self, text: &str, size: f32, font: Name, colour: [u8; 3]) {
        for line in wrap(text, PAGE[0] - 2.0 * EDGE, size) {
            self.room(size * 1.4);
            self.y += size * 1.4;
            self.text(&line, [EDGE, self.y], size, font, colour);
        }
    }

    fn table(&mut self, head: &[String], rows: &[Vec<String>]) {
        let size = 8.0;
        let count = head.len().max(1);
        // Room by what the columns hold, none under a twelfth of the page.
        let whole = PAGE[0] - 2.0 * EDGE;
        let mut wide: Vec<f32> = (0..count).map(|c| rows.iter().chain(std::iter::once(&head.to_vec())).filter_map(|r| r.get(c)).map(|t| width(&encoded(t)) * size).fold(0.0, f32::max).clamp(whole / 12.0, 0.4 * whole)).collect();
        let sum: f32 = wide.iter().sum();
        wide.iter_mut().for_each(|w| *w *= whole / sum);
        for (i, row) in std::iter::once(head).chain(rows.iter().map(Vec::as_slice)).enumerate() {
            let cells: Vec<Vec<String>> = row.iter().zip(&wide).map(|(t, w)| wrap(t, w - 6.0, size)).collect();
            let high = cells.iter().map(Vec::len).max().unwrap_or(1) as f32 * size * 1.3 + 5.0;
            self.room(high);
            let mut x = EDGE;
            for (lines, w) in cells.iter().zip(&wide) {
                for (k, line) in lines.iter().enumerate() {
                    self.text(line, [x, self.y + size * 1.3 * (k + 1) as f32], size, if i == 0 { BOLD } else { PLAIN }, if i == 0 { DIM } else { INK });
                }
                x += w;
            }
            self.y += high;
            self.colour(GRID);
            self.page.set_line_width(0.6).move_to(EDGE, PAGE[1] - self.y).line_to(PAGE[0] - EDGE, PAGE[1] - self.y).stroke();
        }
        self.y += 8.0;
    }

    fn chart(&mut self, chart: &Chart) {
        self.room(chart.size[1] as f32 + 26.0);
        self.y += 14.0;
        self.text(&chart.title, [EDGE, self.y], 10.0, BOLD, INK);
        self.y += 4.0;
        let top = self.y;
        let place = |p: &[f64; 2]| [EDGE + p[0] as f32, PAGE[1] - top - p[1] as f32];
        for mark in &chart.marks {
            match mark {
                Mark::Line { points, colour, width } => {
                    self.colour(*colour);
                    self.page.set_line_width(*width as f32);
                    for (i, p) in points.iter().map(place).enumerate() {
                        if i == 0 { self.page.move_to(p[0], p[1]) } else { self.page.line_to(p[0], p[1]) };
                    }
                    self.page.stroke();
                }
                Mark::Fill { points, colour } => {
                    self.colour(*colour);
                    for (i, p) in points.iter().map(place).enumerate() {
                        if i == 0 { self.page.move_to(p[0], p[1]) } else { self.page.line_to(p[0], p[1]) };
                    }
                    self.page.close_path().fill_nonzero();
                }
                Mark::Text { at, text, size, colour, align } => {
                    let long = width(&encoded(text)) * *size as f32;
                    self.text(text, [EDGE + at[0] as f32 - *align as f32 * long, top + at[1] as f32], *size as f32, PLAIN, *colour);
                }
            }
        }
        self.y += chart.size[1] as f32 + 8.0;
    }
}

/// The report as a PDF.
pub fn pdf(report: &Report) -> Vec<u8> {
    let mut pages = Pages { done: Vec::new(), page: Content::new(), y: EDGE };
    pages.paragraph(&report.title, 18.0, BOLD, INK);
    for block in &report.blocks {
        match block {
            Block::Heading(t) => {
                // Not alone at the foot of a page.
                pages.room(80.0);
                pages.y += 14.0;
                pages.paragraph(t, 13.0, BOLD, INK);
                pages.y += 2.0;
            }
            Block::Text(t) => {
                pages.paragraph(t, 9.5, PLAIN, INK);
                pages.y += 6.0;
            }
            Block::Table { head, rows } => pages.table(head, rows),
            Block::Chart(c) => pages.chart(c),
        }
    }
    pages.done.push(pages.page);
    let count = pages.done.len() as i32;
    let mut pdf = Pdf::new();
    let (catalog, tree, plain, bold, info) = (Ref::new(1), Ref::new(2), Ref::new(3), Ref::new(4), Ref::new(5));
    let page = |i: i32| Ref::new(6 + 2 * i);
    pdf.catalog(catalog).pages(tree);
    pdf.pages(tree).kids((0..count).map(page)).count(count);
    for (id, name) in [(plain, &b"Helvetica"[..]), (bold, &b"Helvetica-Bold"[..])] {
        pdf.type1_font(id).base_font(Name(name)).encoding_predefined(Name(b"WinAnsiEncoding"));
    }
    pdf.document_info(info).title(TextStr(&report.title)).producer(TextStr("SolidCraft"));
    for (i, content) in (0..count).zip(pages.done) {
        let at = Ref::new(7 + 2 * i);
        let mut p = pdf.page(page(i));
        p.media_box(Rect::new(0.0, 0.0, PAGE[0], PAGE[1])).parent(tree).contents(at);
        p.resources().fonts().pair(PLAIN, plain).pair(BOLD, bold);
        p.finish();
        pdf.stream(at, &content.finish());
    }
    pdf.finish()
}

/// The finished runs of a study with the solver's reports.
pub fn finished(folder: &Path, plan: &Plan) -> Result<Vec<Finished>> {
    crate::blower_study::rows(folder, plan)?.into_iter().map(|(name, row)| Ok(Finished { report: crate::blower_study::report(folder, &name)?, name, row })).collect()
}

/// Write a study's results into a new folder: `results.csv`, `results.json`, `report.html`,
/// `report.pdf` and every sound run's spectra as `spectra.csv`.
pub fn export(folder: &Path, to: &Path, noise_exponent: f64) -> Result<Vec<String>> {
    let plan = crate::blower_study::read(folder)?;
    let runs = finished(folder, &plan)?;
    if runs.is_empty() {
        return Err(invalid("no run of the study is finished"));
    }
    crate::vfs::check(&to.to_string_lossy()).map_err(invalid)?;
    let rows: Vec<_> = runs.iter().map(|r| r.row.clone()).collect();
    let report = solidcraft_multiphysics::blower_report::report(&plan, &runs, noise_exponent);
    let json = serde_json::json!({
        "schema": "solidcraft/blower-results/1",
        "study": plan.name,
        "noise_exponent": noise_exponent,
        "rows": runs.iter().map(|r| serde_json::json!({"run": r.name, "result": r.row})).collect::<Vec<_>>(),
        "ranked": blower_study::rank(&plan.base, &rows, noise_exponent),
        "pareto": blower_study::pareto(&rows).iter().map(|i| runs[*i].name.clone()).collect::<Vec<_>>(),
    });
    let mut spectra = String::from("run,microphone,frequency_hz,level_db\n");
    for run in &runs {
        for (mic, _) in blower_study::microphones() {
            for [f, l] in solidcraft_multiphysics::blower_report::spectrum(&run.report, mic) {
                spectra.push_str(&format!("{},\"{mic}\",{f:.2},{l:.2}\n", run.name));
            }
        }
    }
    let files: [(&str, Vec<u8>); 5] = [
        ("results.csv", blower_study::csv(&rows).into_bytes()),
        ("results.json", serde_json::to_vec_pretty(&json).map_err(invalid)?),
        ("spectra.csv", spectra.into_bytes()),
        ("report.html", solidcraft_multiphysics::blower_report::html(&report).into_bytes()),
        ("report.pdf", pdf(&report)),
    ];
    std::fs::create_dir(to).map_err(invalid)?;
    for (name, bytes) in &files {
        if let Err(error) = safe_write::create_atomic(&to.join(name), bytes) {
            let _ = std::fs::remove_dir_all(to);
            return Err(invalid(error));
        }
    }
    Ok(files.iter().map(|(name, _)| (*name).to_owned()).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_long_report_takes_several_pages() {
        let row: Vec<String> = ["Fan", "a much longer cell that has to be broken over lines", "1.0"].map(String::from).to_vec();
        let report = Report { title: "Fans".into(), blocks: vec![Block::Heading("One".into()), Block::Text("word ".repeat(400)), Block::Table { head: row.clone(), rows: vec![row; 60] }] };
        let bytes = pdf(&report);
        assert!(bytes.starts_with(b"%PDF-"));
        let text = String::from_utf8_lossy(&bytes);
        assert!(text.matches("/Type /Page\n").count() >= 2, "{}", text.matches("/Type /Page").count());
        assert!((width(b"Hi") - 0.944).abs() < 1e-6);
        assert_eq!(encoded("m³ – √"), [b'm', 0xb3, b' ', 0x96, b' ', b'?']);
    }
}
