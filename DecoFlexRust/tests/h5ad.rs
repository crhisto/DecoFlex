#![cfg(feature = "h5ad")]

use decoflex::Cells;

const FOLDER: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../reference_cases/");

fn read(types: &str, samples: Option<&str>, layer: Option<&str>) -> decoflex::Result<Cells> {
    Cells::read_h5ad(&format!("{FOLDER}cells.h5ad"), types, samples, layer)
}

fn read_text(annotation: &str) -> Cells {
    let [counts, genes] = ["counts.mtx", "genes.txt"].map(|name| format!("{FOLDER}{name}"));
    Cells::read(&counts, &genes, annotation, "type", Some("sample")).unwrap()
}

/// The file, written by AnnData, has the same data as the ones of text.
#[test]
fn same_as_text() {
    let annotation = format!("{FOLDER}cells.tsv");
    let want = read_text(&annotation);
    for layer in [None, Some("raw"), Some("csc"), Some("dense")] {
        assert_eq!(read("type", Some("sample"), layer).unwrap(), want);
    }
    assert!(read("type", Some("number"), None).is_ok());

    let annotation = std::fs::read_to_string(annotation).unwrap();
    let copy = std::env::temp_dir().join(format!("decoflex-h5ad-{}.tsv", std::process::id()));
    std::fs::write(&copy, annotation.replace("X1", "NA")).unwrap();
    let want = read_text(copy.to_str().unwrap());
    std::fs::remove_file(copy).unwrap();
    assert_eq!(read("in_tree", Some("sample"), None).unwrap(), want);
}

#[test]
fn errors() {
    for (result, want) in [
        (read("missing", None, None), "obs/missing"),
        (read("type", Some("missing"), None), "obs/missing"),
        (read("type", None, Some("missing")), "layers/missing"),
        (
            Cells::read_h5ad(&format!("{FOLDER}cells.tsv"), "type", None, None),
            "cells.tsv",
        ),
    ] {
        let message = result.unwrap_err().to_string();
        assert!(message.contains(want), "{message}");
    }
}
