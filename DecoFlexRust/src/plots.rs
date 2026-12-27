//! Plots of the references, the trees and the deconvolutions. Each function returns the
//! text of an SVG file, that can be saved with `std::fs::write("name.svg", plot)`.

use std::collections::VecDeque;
use std::fmt::Display;
use std::path::Path;

use nmmflex::{GridResult, Step};
use plotters::element::DashedPathElement;
use plotters::prelude::*;
use plotters::style::text_anchor::{HPos, Pos, VPos};

use crate::{
    correlations, error, linkage, Distance, Error, LinkageMethod, Merge, Node, Result, Table,
};

const SIZE: (u32, u32) = (640, 480);
const PANEL: u32 = 320; // height of each one of two plots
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
/// groups, and each group is in a box.
pub fn dendrogram(
    reference: &Table,
    k: Option<usize>,
    distance: Distance,
    method: LinkageMethod,
) -> Result<String> {
    let merges = linkage(reference, distance, method)?;
    let n = reference.cols.len();
    if let Some(k) = k.filter(|k| !(2..=n).contains(k)) {
        return error(format!("{n} cell types can not be cut in {k} groups"));
    }
    draw(SIZE, |root| {
        draw_dendrogram(root, &reference.cols, &merges, k)
    })
}

fn draw_dendrogram(root: &Root, names: &[String], merges: &[Merge], k: Option<usize>) -> Drawn {
    let n = names.len();
    let tree = Branches::new(merges, k.unwrap_or(0));
    let mut heights: Vec<f64> = merges.iter().map(|m| m.height).collect();
    heights.push(0.0);
    heights.sort_unstable_by(f64::total_cmp);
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
    for line in tree.lines {
        chart.draw_series(LineSeries::new(line, MAIN.stroke_width(2)))?;
    }
    if let Some(k) = k {
        let cut = (heights[n - k] + heights[n - k + 1]) / 2.0;
        let line = [(-0.5, cut), (n as f64 - 0.5, cut)];
        chart.draw_series(DashedLineSeries::new(line, 6, 4, ORANGE.stroke_width(2)))?;
        let mut first = 0;
        for size in tree.sizes {
            let (left, right) = (first as f64 - 0.4, (first + size) as f64 - 0.6);
            let group = Rectangle::new([(left, cut), (right, 0.0)], ORANGE);
            chart.draw_series([group])?;
            first += size;
        }
        draw_title(root, &format!("Cut in {k} groups"))?;
    }
    let style = ("sans-serif", 14, &MUTED).into_text_style(root);
    let style = style.transform(FontTransform::Rotate270);
    let style = style.pos(Pos::new(HPos::Right, VPos::Center));
    let corner = root.get_base_pixel();
    for (at, &column) in tree.order.iter().enumerate() {
        let (x, y) = chart.backend_coord(&(at as f64, 0.0));
        let place = (x - corner.0, y - corner.1 + 8);
        root.draw_text(&names[column], &style, place)?;
    }
    Ok(())
}

/// The tree of the merges, with the columns in 0, 1, 2...
struct Branches {
    order: Vec<usize>,
    lines: Vec<[(f64, f64); 4]>,
    /// Of the k groups, in order.
    sizes: Vec<usize>,
}

impl Branches {
    fn new(merges: &[Merge], k: usize) -> Self {
        let n = merges.len() + 1;
        let mut leaves: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
        let mut size = vec![0; n]; // of the groups, by their first column
        for (i, merge) in merges.iter().enumerate() {
            if i + k == n {
                size = leaves.iter().map(Vec::len).collect();
            }
            let joined = std::mem::take(&mut leaves[merge.b]);
            leaves[merge.a].extend(joined);
        }
        let order = std::mem::take(&mut leaves[0]);
        let mut place = vec![(0.0, 0.0); n]; // the top of the group that starts in a column
        for (at, &column) in order.iter().enumerate() {
            place[column].0 = at as f64;
        }
        let sizes = order.iter().map(|&column| size[column]).filter(|&s| s > 0);
        let sizes = sizes.collect();
        let mut lines = Vec::new();
        for merge in merges {
            let ((x1, y1), (x2, y2)) = (place[merge.a], place[merge.b]);
            let top = merge.height;
            lines.push([(x1, y1), (x1, top), (x2, top), (x2, y2)]);
            place[merge.a] = ((x1 + x2) / 2.0, top);
        }
        Self {
            order,
            lines,
            sizes,
        }
    }
}

/// Correlations between the profiles of the cell types of a reference. The similar ones
/// are together, in the order of the trees at the sides. As in R, these join the groups
/// by the largest distance ([`LinkageMethod::Complete`]).
pub fn correlation_heatmap(reference: &Table) -> Result<String> {
    let (table, tree) = sorted_correlations(reference)?;
    draw(SIZE, |root| {
        draw_heatmap(root, &table, Some(&tree), ["", "", ""], two_decimals)
    })
}

fn two_decimals(value: f64) -> String {
    format!("{value:.2}")
}

fn sorted_correlations(reference: &Table) -> Result<(Table, Branches)> {
    let merges = linkage(reference, Distance::Euclidean, LinkageMethod::Complete)?;
    let tree = Branches::new(&merges, 0);
    let names = tree.order.iter().map(|&i| reference.cols[i].clone());
    let names: Vec<_> = names.collect();
    let table = correlations(reference).select(Some(&names), Some(&names))?;
    Ok((table, tree))
}

/// A line of [`convergence`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Line {
    X,
    Y,
    Z,
    Total,
    Change,
}

/// What [`convergence`] draws. The default is everything.
#[derive(Clone, Debug, Default)]
pub struct ConvergenceOptions {
    /// Only these ones, if it is not empty.
    pub lines: Vec<Line>,
    /// Alpha and beta, to multiply Y and Z by them. With the weights of the model, they
    /// are their parts of the total.
    pub weights: Option<(f64, f64)>,
    /// Adds a plot below with only the iterations between these two.
    pub zoom: Option<(usize, usize)>,
}

/// Divergence of each iteration, from the `history` of a [`Level`](crate::Level) or of
/// a result of NMMFlex.
pub fn convergence(history: &[Step], options: &ConvergenceOptions) -> Result<String> {
    titled_convergence(history, options, "")
}

/// Writes an SVG with [`convergence`] for each result of [`nmmflex::grid_search`]. With
/// `scale`, Y and Z are multiplied by the weights of each result.
pub fn save_convergence(
    results: &[GridResult],
    folder: impl AsRef<Path>,
    scale: bool,
    options: &ConvergenceOptions,
) -> Result<()> {
    for r in results {
        let mut options = options.clone();
        if scale {
            options.weights = Some((r.alpha, r.beta));
        }
        let title = format!("alpha = {}, beta = {}", r.alpha, r.beta);
        let plot = titled_convergence(&r.result.history, &options, &title)?;
        let name = format!("convergence_alpha_{}_beta_{}.svg", r.alpha, r.beta);
        let path = folder.as_ref().join(name);
        std::fs::write(&path, plot).map_err(|e| Error(format!("{}: {e}", path.display())))?;
    }
    Ok(())
}

type Points = Vec<(f64, f64)>;

fn titled_convergence(
    history: &[Step],
    options: &ConvergenceOptions,
    title: &str,
) -> Result<String> {
    let (alpha, beta) = options.weights.unwrap_or((1.0, 1.0));
    let points = |line| -> Points {
        let value = |step: &Step| match line {
            Line::X => step.x,
            Line::Y => step.y * alpha,
            Line::Z => step.z * beta,
            Line::Total => step.total,
            Line::Change => step.delta,
        };
        let all = history.iter().enumerate();
        let all = all.map(|(i, step)| (i as f64, value(step)));
        // The scale is a logarithm.
        all.filter(|(_, v)| *v > 0.0 && v.is_finite()).collect()
    };
    let lines = [Line::X, Line::Y, Line::Z, Line::Total, Line::Change];
    let shown = |line: &Line| options.lines.is_empty() || options.lines.contains(line);
    let lines = lines.into_iter().filter(shown);
    let mut lines: Vec<_> = lines.map(|line| (line, points(line))).collect();
    lines.retain(|line| !line.1.is_empty());
    if options.lines.is_empty() && lines.len() > 1 && lines[1].0 == Line::Total {
        lines.remove(0); // the total is only X
    }
    if lines.is_empty() {
        return error("the history does not have iterations".into());
    }
    let last = (history.len() as f64 - 1.0).max(1.0);
    let Some((from, to)) = options.zoom else {
        return draw(SIZE, |root| {
            draw_convergence(root, &lines, (0.0, last), None, title)
        });
    };
    let zoom = (from as f64, to as f64);
    let mut near = lines.clone();
    for line in &mut near {
        line.1.retain(|(i, _)| (zoom.0..=zoom.1).contains(i));
    }
    near.retain(|line| !line.1.is_empty());
    if near.is_empty() || from == to {
        return error(format!("there are no iterations between {from} and {to}"));
    }
    draw((SIZE.0, 2 * SIZE.1), |root| {
        let (above, below) = root.split_vertically(SIZE.1);
        draw_convergence(&above, &lines, (0.0, last), Some(zoom), title)?;
        draw_convergence(&below, &near, zoom, None, "")
    })
}

fn draw_convergence(
    root: &Root,
    lines: &[(Line, Points)],
    (from, to): (f64, f64),
    mark: Option<(f64, f64)>,
    title: &str,
) -> Drawn {
    let values = || lines.iter().flat_map(|line| &line.1).map(|p| p.1);
    let low = values().fold(f64::INFINITY, f64::min);
    let high = values().fold(0.0, f64::max) * 2.0;
    let mut chart = ChartBuilder::on(root)
        .margin(12)
        .margin_top(if title.is_empty() { 12 } else { 28 })
        .margin_right(90) // for the legend
        .x_label_area_size(48)
        .y_label_area_size(76)
        .build_cartesian_2d(from..to, (low..high).log_scale())?;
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
    if let Some((from, to)) = mark {
        let area = Rectangle::new([(from, high), (to, low)], MUTED.mix(0.15).filled());
        chart.draw_series([area])?;
    }
    draw_title(root, title)?;
    for (i, (line, points)) in lines.iter().enumerate() {
        let color = match line {
            Line::X => MAIN,
            Line::Y => ORANGE,
            Line::Z => AQUA,
            Line::Total => INK,
            Line::Change => MUTED,
        };
        let points = points.iter().copied();
        let y = 24 + 22 * i as i32;
        let sample = vec![(560, y), (580, y)];
        if *line == Line::Change {
            chart.draw_series(DashedLineSeries::new(points, 6, 4, color.stroke_width(2)))?;
            root.draw(&DashedPathElement::new(sample, 6, 4, color.stroke_width(2)))?;
        } else {
            chart.draw_series(LineSeries::new(points, color.stroke_width(2)))?;
            root.draw(&PathElement::new(sample, color.stroke_width(2)))?;
        }
        let style = ("sans-serif", 14, &INK).into_text_style(root);
        let style = style.pos(Pos::new(HPos::Left, VPos::Center));
        root.draw_text(&format!("{line:?}"), &style, (586, y))?;
    }
    Ok(())
}

/// A result of the models of a grid search.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Value {
    Divergence,
    /// Of the divergence in the last iteration.
    Change,
}

impl Value {
    fn of(self, r: &GridResult) -> f64 {
        match self {
            Self::Divergence => r.result.divergence,
            Self::Change => r.result.delta,
        }
    }
}

/// Results of [`nmmflex::grid_search`]. If only one of the weights changes, a line with
/// the divergence and other below with its last change, or only the `value`. If both
/// change, a heatmap of the `value`, that is the divergence by default.
pub fn grid_search(results: &[GridResult], value: Option<Value>) -> Result<String> {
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
        let value = value.unwrap_or(Value::Divergence);
        let names = |values: &[f64]| values.iter().map(f64::to_string).collect();
        let mut table = Table::new(names(&betas), names(&alphas));
        table.values.data_mut().fill(f64::NAN);
        for r in results {
            let at = |values: &[f64], v| values.partition_point(|&other| other < v);
            table.values[(at(&betas, r.beta), at(&alphas, r.alpha))] = value.of(r);
        }
        let title = format!("{value:?}");
        return draw(SIZE, |root| {
            let titles = [title.as_str(), "alpha", "beta"];
            draw_heatmap(root, &table, None, titles, |v| format!("{v:.2e}"))
        });
    }
    let by_beta = betas.len() > 1;
    match value {
        Some(value) => draw(SIZE, |root| draw_line(root, results, value, by_beta)),
        None => draw((SIZE.0, 2 * PANEL), |root| {
            let (above, below) = root.split_vertically(PANEL);
            draw_line(&above, results, Value::Divergence, by_beta)?;
            draw_line(&below, results, Value::Change, by_beta)
        }),
    }
}

fn draw_line(root: &Root, results: &[GridResult], value: Value, by_beta: bool) -> Drawn {
    let name = if by_beta { "beta" } else { "alpha" };
    let weight = |r: &GridResult| if by_beta { r.beta } else { r.alpha };
    let point = |r: &GridResult| (weight(r), value.of(r));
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
    let mut chart = ChartBuilder::on(root)
        .margin(12)
        .x_label_area_size(48)
        .y_label_area_size(90)
        .build_cartesian_2d(x, y)?;
    chart
        .configure_mesh()
        .disable_x_mesh()
        .light_line_style(TRANSPARENT)
        .bold_line_style(PALE)
        .axis_style(MUTED)
        .x_desc(name)
        .y_desc(format!("{value:?}"))
        .label_style(("sans-serif", 14, &MUTED))
        .axis_desc_style(("sans-serif", 16, &INK))
        .draw()?;
    chart.draw_series(LineSeries::new(points.clone(), MAIN.stroke_width(2)))?;
    let circles = points.iter().map(|&p| Circle::new(p, 5, MAIN.filled()));
    chart.draw_series(circles)?;
    Ok(())
}

/// How [`discover`](crate::discover) found a tree. There is a plot for each group that
/// it divided, with the clustering of its cell types, their correlations, and the ones
/// of the new groups.
pub fn discovery(tree: &Node) -> Result<Vec<String>> {
    let mut plots = Vec::new();
    let mut nodes = VecDeque::from([tree]);
    while let Some(node) = nodes.pop_front() {
        nodes.extend(&node.children);
        let Some(found) = &node.clustering else {
            continue;
        };
        let mut groups = found.groups.clone();
        for (name, child) in groups.cols.iter_mut().zip(&node.children) {
            let types = &child.cell_types;
            if types.len() > 3 {
                *name = format!("{} and {} more", types[0], types.len() - 1);
            }
        }
        let types = sorted_correlations(&found.reference)?;
        let groups = sorted_correlations(&groups)?;
        plots.push(draw((3 * SIZE.0, SIZE.1), |root| {
            let places = root.split_evenly((1, 3));
            let k = Some(node.children.len());
            draw_dendrogram(&places[0], &node.cell_types, &found.merges, k)?;
            for (place, title, (table, tree)) in [
                (&places[1], "Cell types", &types),
                (&places[2], "Groups", &groups),
            ] {
                draw_heatmap(place, table, Some(tree), [title, "", ""], two_decimals)?;
            }
            Ok(())
        })?);
    }
    if plots.is_empty() {
        return error("this tree was not made by discover".into());
    }
    Ok(plots)
}

/// Converts a plot of this module to the bytes of a PDF file. It needs a font in the
/// system.
#[cfg(feature = "pdf")]
pub fn pdf(plot: &str) -> Result<Vec<u8>> {
    use svg2pdf::usvg::{fontdb, Options, Tree};
    use svg2pdf::{to_pdf, ConversionOptions, PageOptions};

    let mut options = Options::default();
    let fonts = options.fontdb_mut();
    fonts.load_system_fonts();
    let families = &[fontdb::Family::SansSerif];
    let query = fontdb::Query {
        families,
        ..Default::default()
    };
    if fonts.query(&query).is_none() {
        // It is Arial by default, and without it the text would not be drawn.
        let names = || fonts.faces().map(|face| face.families[0].0.clone());
        let sans = names().find(|name| name.ends_with(" Sans"));
        let Some(name) = sans.or_else(|| names().next()) else {
            return error("there are no fonts to write the PDF".into());
        };
        fonts.set_sans_serif_family(name);
    }
    let failed = |e: &dyn Display| Error(format!("the PDF can not be written: {e}"));
    let tree = Tree::from_str(plot, &options).map_err(|e| failed(&e))?;
    let (options, page) = (ConversionOptions::default(), PageOptions::default());
    to_pdf(&tree, options, page).map_err(|e| failed(&e))
}

type Root<'a> = DrawingArea<SVGBackend<'a>, plotters::coord::Shift>;
type Drawn = std::result::Result<(), Box<dyn std::error::Error>>;

fn draw(size: (u32, u32), content: impl FnOnce(&Root) -> Drawn) -> Result<String> {
    let mut svg = String::new();
    let root = SVGBackend::with_string(&mut svg, size).into_drawing_area();
    let failed = |e: &dyn Display| Error(format!("the plot can not be drawn: {e}"));
    root.fill(&WHITE).map_err(|e| failed(&e))?;
    content(&root).map_err(|e| failed(&e))?;
    root.present().map_err(|e| failed(&e))?;
    drop(root);
    Ok(svg)
}

fn draw_title(root: &Root, title: &str) -> Drawn {
    let style = ("sans-serif", 16, &INK).into_text_style(root);
    Ok(root.draw_text(title, &style, (76, 8))?)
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

/// The titles are the ones of the plot, the columns and the rows.
fn draw_heatmap(
    root: &Root,
    table: &Table,
    tree: Option<&Branches>,
    [title, x, y]: [&str; 3],
    format: fn(f64) -> String,
) -> Drawn {
    let known = || table.values.data().iter().filter(|v| !v.is_nan());
    let low = known().copied().fold(f64::INFINITY, f64::min);
    let high = known().copied().fold(f64::NEG_INFINITY, f64::max);
    let range = if high > low { high - low } else { 1.0 };
    let side = if tree.is_some() { 60 } else { 0 }; // of the trees
    let (rows, columns) = (table.rows.len() as i32, table.cols.len() as i32);
    let (left, top) = (110, side + if title.is_empty() { 12 } else { 32 });
    let width = (SIZE.0 as i32 - left - side - 12) / columns;
    let height = (SIZE.1 as i32 - top - 100) / rows;
    let (right, bottom) = (left + columns * width, top + rows * height);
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
    for (j, name) in table.cols.iter().enumerate() {
        let text = muted.transform(FontTransform::Rotate270);
        let text = text.pos(Pos::new(HPos::Right, VPos::Center));
        let x = left + j as i32 * width + width / 2;
        root.draw_text(name, &text, (x, bottom + 8))?;
    }
    if let Some(tree) = tree {
        let highest = tree.lines.last().map_or(0.0, |line| line[1].1);
        let highest = highest.max(f64::MIN_POSITIVE);
        let away = |height: f64| 6 + (height / highest * f64::from(side - 10)) as i32;
        let middle = |at: f64, size: i32| ((at + 0.5) * f64::from(size)) as i32;
        for line in &tree.lines {
            let above = line.map(|(at, height)| (left + middle(at, width), top - away(height)));
            let beside = line.map(|(at, up)| (right + away(up), top + middle(at, height)));
            root.draw(&PathElement::new(above, MUTED))?;
            root.draw(&PathElement::new(beside, MUTED))?;
        }
    }
    draw_title(root, title)?;
    let title = style(16, &INK).pos(Pos::new(HPos::Center, VPos::Center));
    root.draw_text(x, &title, ((left + right) / 2, SIZE.1 as i32 - 14))?;
    let title = title.transform(FontTransform::Rotate270);
    root.draw_text(y, &title, (18, (top + bottom) / 2))?;
    Ok(())
}
