//! Plots of the references, the trees and the deconvolutions. Each function returns the
//! text of an SVG file, that can be saved with `std::fs::write("name.svg", plot)`.

use std::fmt::Display;

use nmmflex::{GridResult, Step};
use plotters::element::DashedPathElement;
use plotters::prelude::*;
use plotters::style::text_anchor::{HPos, Pos, VPos};

use crate::{correlations, error, linkage, Distance, Error, LinkageMethod, Result, Table};

const SIZE: (u32, u32) = (640, 480);
const INK: RGBColor = RGBColor(0x19, 0x19, 0x19);
const MUTED: RGBColor = RGBColor(0x66, 0x66, 0x66);
const PALE: RGBColor = RGBColor(0xe7, 0xe7, 0xe7);
const LIGHT: RGBColor = RGBColor(0xf4, 0xf8, 0xfd);
const MAIN: RGBColor = RGBColor(0x25, 0x7d, 0xe0);
const DARK: RGBColor = RGBColor(0x0d, 0x3a, 0x70);
const ORANGE: RGBColor = RGBColor(0xf4, 0x72, 0x30);
const AQUA: RGBColor = RGBColor(0x00, 0xb8, 0x94);

/// Clustering of the cell types of a reference, the one that
/// [`discover`](crate::discover) cuts. With `k`, a line shows where it is cut in k
/// groups.
pub fn dendrogram(
    reference: &Table,
    k: Option<usize>,
    distance: Distance,
    method: LinkageMethod,
) -> Result<String> {
    let merges = linkage(reference, distance, method)?;
    let names = &reference.cols;
    let n = names.len();
    if let Some(k) = k.filter(|k| !(2..=n).contains(k)) {
        return error(format!("{n} cell types can not be cut in {k} groups"));
    }
    let mut leaves: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
    for merge in &merges {
        let joined = std::mem::take(&mut leaves[merge.b]);
        leaves[merge.a].extend(joined);
    }
    let mut place = vec![(0.0, 0.0); n]; // the top of the group that starts in a column
    for (at, &column) in leaves[0].iter().enumerate() {
        place[column].0 = at as f64;
    }
    let mut heights: Vec<f64> = merges.iter().map(|m| m.height).collect();
    heights.push(0.0);
    heights.sort_unstable_by(f64::total_cmp);

    draw(|root| {
        let mut chart = ChartBuilder::on(root)
            .margin(12)
            .margin_top(28)
            .x_label_area_size(90)
            .y_label_area_size(64)
            .build_cartesian_2d(-0.5..n as f64 - 0.5, 0.0..heights[n - 1] * 1.05)?;
        chart
            .configure_mesh()
            .disable_x_axis()
            .disable_x_mesh()
            .light_line_style(TRANSPARENT)
            .bold_line_style(PALE)
            .axis_style(MUTED)
            .y_desc("Distance")
            .y_labels(6)
            .label_style(("sans-serif", 14, &MUTED))
            .axis_desc_style(("sans-serif", 16, &INK))
            .draw()?;
        for merge in &merges {
            let ((x1, y1), (x2, y2)) = (place[merge.a], place[merge.b]);
            let top = merge.height;
            let path = [(x1, y1), (x1, top), (x2, top), (x2, y2)];
            chart.draw_series(LineSeries::new(path, MAIN.stroke_width(2)))?;
            place[merge.a] = ((x1 + x2) / 2.0, top);
        }
        if let Some(k) = k {
            let cut = (heights[n - k] + heights[n - k + 1]) / 2.0;
            let line = [(-0.5, cut), (n as f64 - 0.5, cut)];
            chart.draw_series(DashedLineSeries::new(line, 6, 4, ORANGE.stroke_width(2)))?;
            let title = ("sans-serif", 16, &INK).into_text_style(root);
            root.draw_text(&format!("Cut in {k} groups"), &title, (76, 8))?;
        }
        let style = ("sans-serif", 14, &MUTED).into_text_style(root);
        let style = style.transform(FontTransform::Rotate270);
        let style = style.pos(Pos::new(HPos::Right, VPos::Center));
        for (at, &column) in leaves[0].iter().enumerate() {
            let (x, y) = chart.backend_coord(&(at as f64, 0.0));
            root.draw_text(&names[column], &style, (x, y + 8))?;
        }
        Ok(())
    })
}

/// Correlations between the profiles of the cell types of a reference.
pub fn correlation_heatmap(reference: &Table) -> Result<String> {
    heatmap(&correlations(reference), "", "", |v| format!("{v:.2}"))
}

/// Divergence of each iteration, from the `history` of a [`Level`](crate::Level) or of
/// a result of NMMFlex.
pub fn convergence(history: &[Step]) -> Result<String> {
    type Value = fn(&Step) -> f64;
    let lines: [(&str, RGBColor, Value); 5] = [
        ("X", MAIN, |s| s.x),
        ("Y", ORANGE, |s| s.y),
        ("Z", AQUA, |s| s.z),
        ("Total", INK, |s| s.total),
        ("Change", MUTED, |s| s.delta),
    ];
    let points = |value: Value| -> Vec<(f64, f64)> {
        let all = history.iter().enumerate();
        let all = all.map(|(i, step)| (i as f64, value(step)));
        // The scale is a logarithm.
        all.filter(|(_, v)| *v > 0.0 && v.is_finite()).collect()
    };
    let mut lines: Vec<_> = lines.map(|(n, c, v)| (n, c, points(v))).into();
    lines.retain(|line| !line.2.is_empty());
    if lines.len() > 1 && lines[1].0 == "Total" {
        lines.remove(0); // the total is only X
    }
    if lines.is_empty() {
        return error("the history does not have iterations".into());
    }
    let values = || lines.iter().flat_map(|line| &line.2).map(|p| p.1);
    let range = values().fold(f64::INFINITY, f64::min)..values().fold(0.0, f64::max) * 2.0;

    draw(|root| {
        let mut chart = ChartBuilder::on(root)
            .margin(12)
            .margin_right(90) // for the legend
            .x_label_area_size(48)
            .y_label_area_size(76)
            .build_cartesian_2d(
                0.0..(history.len() as f64 - 1.0).max(1.0),
                range.log_scale(),
            )?;
        chart
            .configure_mesh()
            .disable_x_mesh()
            .light_line_style(TRANSPARENT)
            .bold_line_style(PALE)
            .axis_style(MUTED)
            .x_desc("Iteration")
            .y_desc("Divergence")
            .x_label_formatter(&|v| format!("{v:.0}"))
            .y_label_formatter(&|v| format!("{v:.0e}"))
            .label_style(("sans-serif", 14, &MUTED))
            .axis_desc_style(("sans-serif", 16, &INK))
            .draw()?;
        for (i, (name, color, line)) in lines.iter().enumerate() {
            let points = line.iter().copied();
            let y = 24 + 22 * i as i32;
            let sample = vec![(560, y), (580, y)];
            if *name == "Change" {
                chart.draw_series(DashedLineSeries::new(points, 6, 4, color.stroke_width(2)))?;
                root.draw(&DashedPathElement::new(sample, 6, 4, color.stroke_width(2)))?;
            } else {
                chart.draw_series(LineSeries::new(points, color.stroke_width(2)))?;
                root.draw(&PathElement::new(sample, color.stroke_width(2)))?;
            }
            let style = ("sans-serif", 14, &INK).into_text_style(root);
            let style = style.pos(Pos::new(HPos::Left, VPos::Center));
            root.draw_text(name, &style, (586, y))?;
        }
        Ok(())
    })
}

/// Divergence of the results of [`nmmflex::grid_search`]: a line if only one of the
/// weights changes, and a heatmap if both do.
pub fn grid_search(results: &[GridResult]) -> Result<String> {
    let distinct = |value: fn(&GridResult) -> f64| {
        let mut values: Vec<_> = results.iter().map(value).collect();
        values.sort_unstable_by(f64::total_cmp);
        values.dedup();
        values
    };
    let (alphas, betas) = (distinct(|r| r.alpha), distinct(|r| r.beta));
    if results.is_empty() {
        return error("the grid search does not have results".into());
    }
    if alphas.len() > 1 && betas.len() > 1 {
        let names = |values: &[f64]| values.iter().map(f64::to_string).collect();
        let mut table = Table::new(names(&betas), names(&alphas));
        table.values.data_mut().fill(f64::NAN);
        for r in results {
            let at = |values: &[f64], v| values.partition_point(|&other| other < v);
            table.values[(at(&betas, r.beta), at(&alphas, r.alpha))] = r.result.divergence;
        }
        return heatmap(&table, "alpha", "beta", |v| format!("{v:.2e}"));
    }
    let name = if betas.len() > 1 { "beta" } else { "alpha" };
    let weight = |r: &GridResult| if betas.len() > 1 { r.beta } else { r.alpha };
    let point = |r: &GridResult| (weight(r), r.result.divergence);
    let mut points: Vec<_> = results.iter().map(point).collect();
    points.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let margin = |low: f64, high: f64| {
        let space = if high > low { (high - low) * 0.05 } else { 1.0 };
        low - space..high + space
    };
    let values = || points.iter().map(|p| p.1);
    let x = margin(points[0].0, points[points.len() - 1].0);
    let y = margin(
        values().fold(f64::INFINITY, f64::min),
        values().fold(f64::NEG_INFINITY, f64::max),
    );
    draw(|root| {
        let mut chart = ChartBuilder::on(root)
            .margin(12)
            .x_label_area_size(48)
            .y_label_area_size(90)
            .build_cartesian_2d(x.clone(), y.clone())?;
        chart
            .configure_mesh()
            .disable_x_mesh()
            .light_line_style(TRANSPARENT)
            .bold_line_style(PALE)
            .axis_style(MUTED)
            .x_desc(name)
            .y_desc("Divergence")
            .label_style(("sans-serif", 14, &MUTED))
            .axis_desc_style(("sans-serif", 16, &INK))
            .draw()?;
        chart.draw_series(LineSeries::new(points.clone(), MAIN.stroke_width(2)))?;
        let circles = points.iter().map(|&p| Circle::new(p, 5, MAIN.filled()));
        chart.draw_series(circles)?;
        Ok(())
    })
}

type Root<'a> = DrawingArea<SVGBackend<'a>, plotters::coord::Shift>;
type Drawn = std::result::Result<(), Box<dyn std::error::Error>>;

fn draw(content: impl FnOnce(&Root) -> Drawn) -> Result<String> {
    let mut svg = String::new();
    let root = SVGBackend::with_string(&mut svg, SIZE).into_drawing_area();
    let failed = |e: &dyn Display| Error(format!("the plot can not be drawn: {e}"));
    root.fill(&WHITE).map_err(|e| failed(&e))?;
    content(&root).map_err(|e| failed(&e))?;
    root.present().map_err(|e| failed(&e))?;
    drop(root);
    Ok(svg)
}

/// From light to dark, with the same hue as the lines.
fn shade(at: f64) -> RGBColor {
    let (from, to, at) = if at < 0.5 {
        (LIGHT, MAIN, 2.0 * at)
    } else {
        (MAIN, DARK, 2.0 * at - 1.0)
    };
    let mix = |a: u8, b: u8| (f64::from(a) + at * (f64::from(b) - f64::from(a))).round() as u8;
    RGBColor(mix(from.0, to.0), mix(from.1, to.1), mix(from.2, to.2))
}

fn heatmap(table: &Table, x: &str, y: &str, format: fn(f64) -> String) -> Result<String> {
    let known = || table.values.data().iter().filter(|v| !v.is_nan());
    let low = known().copied().fold(f64::INFINITY, f64::min);
    let high = known().copied().fold(f64::NEG_INFINITY, f64::max);
    let range = if high > low { high - low } else { 1.0 };
    let (left, top) = (110, 12);
    let width = (SIZE.0 as i32 - left - 12) / table.cols.len() as i32;
    let height = (SIZE.1 as i32 - top - 100) / table.rows.len() as i32;
    draw(|root| {
        let style = |size: i32, color| ("sans-serif", size, color).into_text_style(root);
        let muted = style(14, &MUTED);
        for (i, name) in table.rows.iter().enumerate() {
            let y = top + i as i32 * height;
            for (j, &value) in table.values.row(i).iter().enumerate() {
                if value.is_nan() {
                    continue;
                }
                let x = left + j as i32 * width;
                let at = (value - low) / range;
                let cell = [(x, y), (x + width, y + height)];
                root.draw(&Rectangle::new(cell, shade(at).filled()))?;
                let color = if at > 0.45 { &WHITE } else { &INK };
                let text = style(13, color).pos(Pos::new(HPos::Center, VPos::Center));
                root.draw_text(&format(value), &text, (x + width / 2, y + height / 2))?;
            }
            let text = muted.pos(Pos::new(HPos::Right, VPos::Center));
            root.draw_text(name, &text, (left - 8, y + height / 2))?;
        }
        let bottom = top + table.rows.len() as i32 * height;
        for (j, name) in table.cols.iter().enumerate() {
            let text = muted.transform(FontTransform::Rotate270);
            let text = text.pos(Pos::new(HPos::Right, VPos::Center));
            let x = left + j as i32 * width + width / 2;
            root.draw_text(name, &text, (x, bottom + 8))?;
        }
        let title = style(16, &INK).pos(Pos::new(HPos::Center, VPos::Center));
        let middle = left + table.cols.len() as i32 * width / 2;
        root.draw_text(x, &title, (middle, SIZE.1 as i32 - 14))?;
        let title = title.transform(FontTransform::Rotate270);
        root.draw_text(y, &title, (18, (top + bottom) / 2))?;
        Ok(())
    })
}
