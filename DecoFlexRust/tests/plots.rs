#![cfg(feature = "plots")]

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

#[test]
fn plots() {
    let path = |name| format!("{FOLDER}{name}");
    let cells = Cells::read(
        &path("counts.mtx"),
        &path("genes.txt"),
        &path("cells.tsv"),
        "type",
        Some("sample"),
    );
    let cells = cells.unwrap();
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

    let bulk = Table::read(&path("bulk.tsv")).unwrap();
    let options = Options {
        logfc_threshold: 1.0,
        max_iterations: 500,
        ..Default::default()
    };
    let tree = Node::new(reference.cols.clone(), vec![]);
    let level = deconvolve_tree(&bulk, &cells, &tree, None, &options).unwrap();
    let plot = plots::convergence(&level.history);
    check(plot, "convergence", &["Total", "Change"]);
    assert!(plots::convergence(&[]).is_err());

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
    check(
        plots::grid_search(&results),
        "grid",
        &["alpha", "beta", "0.5"],
    );
    check(plots::grid_search(&results[..3]), "grid_line", &["beta"]);
    let plot = plots::convergence(&results[8].result.history);
    check(plot, "convergence_all", &["X", "Y", "Z", "Total"]);
    assert!(plots::grid_search(&[]).is_err());
}
