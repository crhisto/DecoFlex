#![cfg(feature = "plots")]

use decoflex::plots::{ConvergenceOptions, Line, Value};
use decoflex::*;

const FOLDER: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../reference_cases/");

/// Writes the plot in DECOFLEX_PLOTS, to see it, and checks that it has the texts.
fn check(plot: Result<String>, name: &str, texts: &[&str]) {
    let plot = plot.unwrap();
    if let Ok(folder) = std::env::var("DECOFLEX_PLOTS") {
        std::fs::write(format!("{folder}/{name}.svg"), &plot).unwrap();
    }
    assert!(plot.ends_with("</svg>\n"), "{name} is not complete");
    for text in texts {
        assert!(plot.contains(&format!("\n{text}\n")), "{name}: {text}");
    }
}

fn cells() -> Cells {
    let path = |name| format!("{FOLDER}{name}");
    let cells = Cells::read(
        &path("counts.mtx"),
        &path("genes.txt"),
        &path("cells.tsv"),
        "type",
        Some("sample"),
    );
    cells.unwrap()
}

#[test]
fn plots() {
    let cells = cells();
    let reference = build_reference(&cells, None, ReferenceType::BasisMvw).unwrap();
    let types: Vec<_> = reference.cols.iter().map(String::as_str).collect();
    let cut = |k| {
        let (distance, method) = (Distance::default(), LinkageMethod::default());
        plots::dendrogram(&reference, k, distance, method)
    };
    check(cut(None), "dendrogram", &types);
    check(cut(Some(3)), "dendrogram_cut", &["Cut in 3 groups"]);
    assert!(cut(Some(8)).is_err());
    let plot = plots::correlation_heatmap(&reference);
    check(plot, "correlations", &[&types[..], &["1.00"]].concat());

    let bulk = Table::read(&format!("{FOLDER}bulk.tsv")).unwrap();
    let options = Options {
        logfc_threshold: 1.0,
        max_iterations: 500,
        ..Default::default()
    };
    let tree = Node::new(reference.cols.clone(), vec![]);
    let level = deconvolve_tree(&bulk, &cells, &tree, None, &options).unwrap();
    let plot = plots::convergence(&level.history, &Default::default());
    check(plot, "convergence", &["Total", "Change"]);
    assert!(plots::convergence(&[], &Default::default()).is_err());

    let known = |g: &&String| bulk.rows.contains(g);
    let genes: Vec<_> = reference.rows.iter().filter(known).cloned().collect();
    let x = bulk.select(Some(&genes), None).unwrap().values;
    let w = reference.select(Some(&genes), None).unwrap().values;
    let settings = nmmflex::Options {
        fixed_w: Some(w.clone()),
        max_iterations: 50,
        ..Default::default()
    };
    let weights = [0.0, 0.5, 1.0];
    let results =
        nmmflex::grid_search(&x, Some(&x), Some(&w), 7, &weights, &weights, &settings).unwrap();
    let change = format!("{:.2e}", results[1].result.delta);
    for (value, name, texts) in [
        (None, "grid", ["Divergence", "alpha", "beta", "0.5"]),
        (
            Some(Value::Change),
            "grid_change",
            ["Change", "alpha", "beta", &change],
        ),
    ] {
        check(plots::grid_search(&results, value), name, &texts);
    }
    let line = plots::grid_search(&results[..3], None);
    check(line, "grid_line", &["beta", "Divergence", "Change"]);
    let line = plots::grid_search(&results[..3], Some(Value::Change)).unwrap();
    assert!(!line.contains("Divergence"));
    assert!(plots::grid_search(&[], None).is_err());

    let history = &results[8].result.history;
    let draw = |options: &ConvergenceOptions| plots::convergence(history, options);
    let all = ["X", "Y", "Z", "Total", "Change"];
    check(draw(&Default::default()), "convergence_all", &all);
    let zoom = ConvergenceOptions {
        zoom: Some((10, 20)),
        ..Default::default()
    };
    check(draw(&zoom), "convergence_zoom", &all);
    let outside = ConvergenceOptions {
        zoom: Some((60, 70)),
        ..Default::default()
    };
    assert!(draw(&outside).is_err());
    let scaled = ConvergenceOptions {
        lines: vec![Line::X, Line::Y, Line::Z],
        weights: Some((0.0, 0.5)),
        zoom: None,
    };
    let plot = draw(&scaled).unwrap();
    assert!(!plot.contains("\nY\n") && !plot.contains("\nTotal\n"));
    check(Ok(plot), "convergence_scaled", &["X", "Z"]);

    let folder = std::env::temp_dir().join(format!("decoflex_plots_{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    plots::save_convergence(&results[..2], &folder, true, &zoom).unwrap();
    for (beta, title) in [
        ("0", "alpha = 0, beta = 0"),
        ("0.5", "alpha = 0, beta = 0.5"),
    ] {
        let name = format!("convergence_alpha_0_beta_{beta}.svg");
        let plot = std::fs::read_to_string(folder.join(name)).unwrap();
        assert!(plot.contains(title));
    }
    std::fs::remove_dir_all(&folder).unwrap();
    assert!(plots::save_convergence(&results, &folder, true, &zoom).is_err());
}

#[test]
fn discovery() {
    let mut options = DiscoverOptions::default();
    options.markers.logfc_threshold = 1.0;
    let tree = discover(&cells(), None, &options).unwrap();
    let plots = plots::discovery(&tree).unwrap();
    assert_eq!(plots.len(), 3);
    let texts = ["Cut in 2 groups", "Cell types", "Groups"];
    for (i, plot) in plots.into_iter().enumerate() {
        let names: &[&str] = if i == 0 {
            &["B2 and 3 more", "A2+A3+X1"]
        } else {
            &[]
        };
        check(
            Ok(plot),
            &format!("discovery_{i}"),
            &[&texts, names].concat(),
        );
    }
    let given = Node::new(vec!["A".into(), "B".into()], vec![]);
    assert!(plots::discovery(&given).is_err());
}

#[test]
fn similar_profiles() {
    let rows = ["g1", "g2", "g3"].map(String::from).to_vec();
    for types in [&["A"][..], &["A", "B"]] {
        let cols = types.iter().map(|t| t.to_string()).collect();
        let mut reference = Table::new(rows.clone(), cols);
        for i in 0..rows.len() {
            reference.values.row_mut(i).fill(i as f64);
        }
        let plot = plots::correlation_heatmap(&reference);
        check(plot, "similar", &["A", "1.00"]);
    }
}

#[cfg(feature = "pdf")]
#[test]
fn pdf() {
    let reference = build_reference(&cells(), None, ReferenceType::BasisMvw).unwrap();
    let plot = plots::correlation_heatmap(&reference).unwrap();
    let pdf = plots::pdf(&plot).unwrap();
    if let Ok(folder) = std::env::var("DECOFLEX_PLOTS") {
        std::fs::write(format!("{folder}/correlations.pdf"), &pdf).unwrap();
    }
    assert!(pdf.starts_with(b"%PDF"));
    let contains = |text: &[u8]| pdf.windows(text.len()).any(|part| part == text);
    assert!(contains(b"/Font"), "the names are not text");
    assert!(plots::pdf("<svg").is_err());
}
