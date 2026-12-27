//! Measures this version for `benchmarks/run.py`: folder, name, repeats and
//! threads.

use std::error::Error;
use std::time::Instant;

use decoflex::{deconvolve_tree, discover, Cells, DiscoverOptions, Node, Table};

fn measure<T>(
    repeats: usize,
    work: impl Fn() -> decoflex::Result<T>,
) -> decoflex::Result<(T, Vec<f64>)> {
    let mut seconds = Vec::new();
    loop {
        let start = Instant::now();
        let result = work()?;
        seconds.push(start.elapsed().as_secs_f64());
        if seconds.len() >= repeats {
            return Ok((result, seconds));
        }
    }
}

fn main() -> Result<(), Box<dyn Error>> {
    let arguments: Vec<_> = std::env::args().skip(1).collect();
    let [folder, name, repeats, threads] = arguments.as_slice() else {
        return Err("usage: bench folder name repeats threads".into());
    };
    let file = |name: &str| format!("{folder}/{name}");
    let repeats = repeats.parse()?;
    let cells = Cells::read(
        &file("counts.mtx"),
        &file("genes.txt"),
        &file("cells.tsv"),
        "type",
        Some("sample"),
    )?;
    let bulk = Table::read(&file("bulk.tsv"))?;
    let tree = Node::parse(&std::fs::read_to_string(file("tree.txt"))?)?;

    let mut options = DiscoverOptions::default();
    options.markers.logfc_threshold = 0.5;
    options.markers.threads = threads.parse()?;
    let run = |options: &DiscoverOptions| {
        measure(repeats, || {
            deconvolve_tree(&bulk, &cells, &tree, None, &options.markers)
        })
    };
    let (result, tree_seconds) = run(&options)?;
    options.markers.include_other_branches = true;
    let (others, others_seconds) = run(&options)?;
    for (step, level) in [("tree", &result), ("others", &others)] {
        let mut out = std::fs::File::create(file(&format!("{name}.{step}.tsv")))?;
        level.proportions.write(&mut out, "celltype")?;
    }
    let (found, seconds) = measure(repeats, || discover(&cells, None, &options))?;
    let json = format!(
        "{{\"seconds\": {{\"tree\": {tree_seconds:?}, \"others\": {others_seconds:?}, \
         \"discover\": {seconds:?}}}, \"discovered\": \"{found}\", \"markers\": {:?}}}",
        result.markers
    );
    std::fs::write(file(&format!("{name}.json")), json)?;
    Ok(())
}
