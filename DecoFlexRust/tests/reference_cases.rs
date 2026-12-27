//! The answers must be the ones of the R version, see
//! `reference_cases/generate.R`.

use std::collections::HashMap;
use std::fs::File;
use std::io::Write;

use decoflex::*;
use flate2::{write::GzEncoder, Compression};

const FOLDER: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../reference_cases/");
const TREE: &str = "((A1,A2,A3),(B1,B2),C1)";

fn path(name: &str) -> String {
    format!("{FOLDER}{name}")
}

fn names(text: &str) -> Vec<String> {
    text.split_whitespace().map(String::from).collect()
}

fn types() -> Vec<String> {
    names("A1 A2 A3 B1 B2 C1")
}

fn numbers(text: &str) -> Vec<f64> {
    text.split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect()
}

/// The records of cases.txt, each with the number of its case (0 before them).
fn records() -> Vec<(usize, Vec<String>)> {
    let text = std::fs::read_to_string(path("cases.txt")).unwrap();
    let mut case = 0;
    text.lines()
        .map(|line| {
            let fields: Vec<_> = line.split('\t').map(String::from).collect();
            let answers = ["group", "markers", "level", "proportions"];
            if fields[0] == "case" {
                case += 1;
            }
            let own = fields[0] == "case" || answers.contains(&fields[0].as_str());
            (if own { case } else { 0 }, fields)
        })
        .collect()
}

fn cells(sample: &str) -> Cells {
    let sample = Some(sample).filter(|s| *s != "one_sample");
    Cells::read(
        &path("counts.mtx"),
        &path("genes.txt"),
        &path("cells.tsv"),
        "type",
        sample,
    )
    .unwrap()
}

fn close(what: &str, got: &[f64], want: &[f64], absolute: f64, relative: f64) {
    assert_eq!(got.len(), want.len(), "{what}");
    for (g, w) in got.iter().zip(want) {
        let near = (g - w).abs() <= absolute + relative * w.abs();
        assert!(near, "{what}:\n got {got:?}\nwant {want:?}");
    }
}

fn test_options(text: &str) -> (Options, String) {
    let mut sample = "sample".to_string();
    let mut o = Options {
        logfc_threshold: 1.0,
        delta_threshold: 1e-12,
        max_iterations: 50000,
        ..Default::default()
    };
    for option in text.split_whitespace() {
        let (name, value) = option.split_once('=').unwrap();
        let yes = value == "TRUE";
        let number = value.parse().unwrap_or(f64::NAN);
        match name {
            "sample" => sample = value.into(),
            "reference_type" => o.reference = ReferenceType::Basis,
            "include_other_branches" => o.include_other_branches = yes,
            "deconvolute_just_top" => o.just_top = yes,
            "delete_shared_level_markers" => o.delete_shared_level_markers = yes,
            "delete_shared_internal_markers" => o.delete_shared_internal_markers = yes,
            "use_global_makers" => o.use_global_markers = yes,
            "use_min_cor_strategy" => o.all_markers = !yes,
            "percentile_markers" => o.percentile_markers = Some(number),
            "percentile_markers.min_corr" => o.percentile_min_corr = Some(number),
            "minimum_markers" => o.minimum_markers = number as usize,
            "min_delta_cor_threshold" => o.min_delta_cor_threshold = number,
            "ordering_strategy" => o.fold_change_first = value == "foldchange_pvalue",
            "test.use.value" => o.test = value.parse().unwrap(),
            "marker_strategy" => o.marker_strategy = Some(value.parse().unwrap()),
            "filter_markers" => o.filter_markers = value.split(',').map(String::from).collect(),
            _ => panic!("unknown option {name}"),
        }
    }
    (o, sample)
}

fn visit<'a>(level: &'a Level, node: &Node, at: String, out: &mut HashMap<String, &'a Level>) {
    for (i, child) in node.children.iter().enumerate() {
        if let Some(below) = level.children.iter().find(|l| l.name == child.name) {
            visit(below, child, format!("{at}.{}", i + 1), out);
        }
    }
    out.insert(at, level);
}

#[test]
fn deconvolution() {
    let records = records();
    let bulk = Table::read(&path("bulk.tsv")).unwrap();
    let cases = records.iter().filter(|r| r.1[0] == "case");
    let mut n_cases = 0;
    for (case, fields) in cases {
        n_cases += 1;
        let name = &fields[1];
        let (options, sample) = test_options(&fields[3]);
        let tree = Node::parse(&fields[2]).unwrap();
        // The type X1 of the data is not in the trees, and is not used.
        let result = deconvolve_tree(&bulk, &cells(&sample), &tree, None, &options).unwrap();
        let mut levels = HashMap::new();
        visit(&result, &tree, "0".into(), &mut levels);

        let (mut n_levels, mut n_proportions) = (0, 0);
        for (_, r) in records.iter().filter(|r| r.0 == *case && r.1[0] != "case") {
            let what = format!("{name} {} {}", r[0], r[1]);
            match r[0].as_str() {
                "group" => {
                    let all = &levels[&r[1]].markers_by_group;
                    let group = all.iter().find(|g| g.group == r[2]).unwrap();
                    let genes: Vec<_> = group.markers.iter().map(|m| m.gene.clone()).collect();
                    assert_eq!(genes, names(&r[3]), "{what} {}", r[2]);
                }
                "markers" => {
                    n_levels += 1;
                    assert_eq!(levels[&r[1]].markers, names(&r[2]), "{what}");
                }
                "level" => {
                    let found = levels[&r[1]].relative.row(&r[2]).unwrap();
                    close(&what, found, &numbers(&r[3]), 2e-5, 0.0);
                }
                _ => {
                    n_proportions += 1;
                    if !options.just_top {
                        // R names the groups in another way.
                        let found = result.proportions.row(&r[1]).unwrap();
                        close(&what, found, &numbers(&r[2]), 2e-5, 0.0);
                    }
                }
            }
        }
        assert_eq!(n_levels, levels.len(), "{name}");
        assert_eq!(n_proportions, result.proportions.rows.len(), "{name}");
    }
    assert!(n_cases > 0);
}

#[test]
fn reference() {
    let records = records();
    for sample in ["sample", "one_sample"] {
        for (name, kind) in [
            ("basis", ReferenceType::Basis),
            ("basis.mvw", ReferenceType::BasisMvw),
        ] {
            let found = build_reference(&cells(sample), Some(&types()), kind).unwrap();
            let wanted = records
                .iter()
                .map(|r| &r.1)
                .filter(|r| r[0] == "basis" && r[1] == sample && r[2] == name);
            let mut n = 0;
            for (i, r) in wanted.enumerate() {
                assert_eq!(found.rows[i], r[3]);
                close(&r[3], found.values.row(i), &numbers(&r[4]), 0.0, 1e-9);
                n += 1;
            }
            assert_eq!(found.rows.len(), n);
        }
    }
}

#[test]
fn reference_with_sizes() {
    let records = records();
    let own = || records.iter().map(|r| &r.1).filter(|r| r[1] == "own_sizes");
    let sizes = own().find(|r| r[0] == "size").unwrap();
    let mut sizes: HashMap<_, _> = types().into_iter().zip(numbers(&sizes[2])).collect();
    let wanted = own().filter(|r| r[0] == "basis").map(|r| numbers(&r[4]));
    let build = |sizes: &HashMap<String, f64>| {
        let kind = ReferenceType::BasisMvw;
        build_reference_with_sizes(&cells("sample"), Some(&types()), kind, sizes)
    };
    let found = build(&sizes).unwrap();
    let wanted: Vec<_> = wanted.flatten().collect();
    close("own sizes", found.values.data(), &wanted, 0.0, 1e-9);
    sizes.remove("A1");
    assert!(build(&sizes).unwrap_err().to_string().contains("A1"));
}

#[test]
fn marker_tests() {
    let records = records();
    for test in ["wilcox", "bimod", "t", "negbinom", "poisson", "LR"] {
        let options = Options {
            logfc_threshold: 0.25,
            p_value_adj: 2.0,
            test: test.parse().unwrap(),
            ..Default::default()
        };
        let found = find_markers(&cells("one_sample"), Some(&types()), &options);
        for one in ["A1", "C1"] {
            let group = found.iter().find(|g| g.group == one).unwrap();
            let own = |r: &&Vec<String>| r[0] == "test" && r[1] == test && r[2] == one;
            let mut n = 0;
            for r in records.iter().map(|r| &r.1).filter(own) {
                let m = group.markers.iter().find(|m| m.gene == r[3]).unwrap();
                let got = [m.p_value, m.log2_fold_change, m.p_value_adj];
                close(&r[1..4].join(" "), &got, &numbers(&r[4]), 0.0, 1e-8);
                n += 1;
            }
            assert!(n > 0 && group.markers.len() == n);
        }
    }
    assert!("roc".parse::<Test>().is_err());
    assert!("none".parse::<MarkerStrategy>().is_err());
}

#[test]
fn genes_without_p_value() {
    // Bimod does not have it if all the values that are not zero are the same.
    let entries = [1.0, 1.0, 1.0, 1.0].iter().enumerate();
    let entries = entries.map(|(cell, &value)| (0, cell as u32, value));
    let types = names("A A A A B B B B");
    let cells = Cells::from_entries(names("g1"), types, None, entries.collect()).unwrap();
    let mut options = Options {
        logfc_threshold: 0.5,
        p_value_adj: 2.0,
        test: Test::Bimod,
        ..Default::default()
    };
    assert!(find_markers(&cells, None, &options)[0].markers.is_empty());
    options.marker_strategy = Some(MarkerStrategy::ConvertInfToZero);
    assert_eq!(
        find_markers(&cells, None, &options)[0].markers[0].p_value,
        0.0
    );
}

#[test]
fn conditions() {
    let records = records();
    let of = |name| records.iter().map(|r| &r.1).filter(move |r| r[0] == name);
    let types: Vec<_> = of("mix").map(|r| r[1].clone()).collect();
    let mut truth = Table::new(types, names("1 2 3 4 5"));
    for (i, r) in of("mix").enumerate() {
        truth.values.row_mut(i).copy_from_slice(&numbers(&r[2]));
    }
    let changes = compare_conditions(&truth, &names("1 2"), &names("3 4 5")).unwrap();
    for r in of("condition") {
        let change = changes.iter().find(|c| c.cell_type == r[1]).unwrap();
        close(&r[1], &[change.p_value], &numbers(&r[2]), 0.0, 1e-9);
    }
}

#[test]
fn compressed_files() {
    let folder = std::env::temp_dir().join(format!("decoflex-{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let compress = |name: &str| {
        let to = folder.join(name).to_str().unwrap().to_string();
        let mut out = GzEncoder::new(File::create(&to).unwrap(), Compression::default());
        out.write_all(&std::fs::read(path(name)).unwrap()).unwrap();
        out.finish().unwrap();
        to
    };
    let [counts, genes, annotation] = ["counts.mtx", "genes.txt", "cells.tsv"].map(compress);
    let found = Cells::read(&counts, &genes, &annotation, "type", Some("sample"));
    std::fs::remove_dir_all(&folder).unwrap();
    assert_eq!(found.unwrap(), cells("sample"));
}

#[test]
fn discovery() {
    for (_, r) in records().iter().filter(|r| r.1[0] == "discovery") {
        let mut options = DiscoverOptions {
            max_k: r[1].parse().unwrap(),
            ..Default::default()
        };
        options.markers.logfc_threshold = 1.0;
        // As in the R answers, in the order in which the types appear.
        let order = first_types();
        let tree = discover(&cells("sample"), Some(&order), &options).unwrap();
        assert_eq!(tree.to_string(), r[2]);
        let got = [tree.joint_correlation.unwrap()];
        close("correlation", &got, &numbers(&r[3]), 0.0, 1e-9);

        // The cell types of a discovered group are not in the order of its children.
        let bulk = Table::read(&path("bulk.tsv")).unwrap();
        let written = Node::parse(&r[2]).unwrap();
        let [got, want] = [tree, written].map(|tree| {
            let result =
                deconvolve_tree(&bulk, &cells("sample"), &tree, None, &options.markers).unwrap();
            result.proportions.select(Some(&types()), None).unwrap()
        });
        for (i, name) in want.rows.iter().enumerate() {
            close(name, got.values.row(i), want.values.row(i), 1e-9, 0.0);
        }
    }
}

fn first_types() -> Vec<String> {
    let text = std::fs::read_to_string(path("cells.tsv")).unwrap();
    let mut out: Vec<String> = Vec::new();
    for line in text.lines().skip(1) {
        let t = line.split('\t').nth(1).unwrap();
        if t != "X1" && !out.iter().any(|o| o == t) {
            out.push(t.into());
        }
    }
    out
}

#[test]
fn pseudo_bulk_and_simulation() {
    let options = Options {
        logfc_threshold: 1.0,
        ..Default::default()
    };
    let tree = Node::parse(TREE).unwrap();
    let (level, bulk, truth) = simulate(&cells("sample"), &tree, &options).unwrap();
    for (_, r) in records() {
        let table = match r[0].as_str() {
            "bulk" => &bulk,
            "truth" => &truth,
            _ => continue,
        };
        let row = table
            .select(Some(&[r[1].clone()]), Some(&names("s1 s2 s3")))
            .unwrap();
        close(&r[1], row.values.data(), &numbers(&r[2]), 0.0, 1e-9);
    }
    let metrics = level.metrics.unwrap();
    assert!(metrics.total.rmsd < 0.15 && metrics.samples.len() == 3);
}

#[test]
fn metrics() {
    let records = records();
    let samples = names("1 2 3 4 5");
    let mut truth = Table::new(types(), samples.clone());
    let mut estimated = Table::new(types(), samples);
    let others = records
        .iter()
        .find(|r| r.1[0] == "case" && r.1[1] == "others");
    let others = others.unwrap().0;
    for (case, r) in &records {
        let Some(i) = types().iter().position(|t| *t == r[1]) else {
            continue;
        };
        if r[0] == "mix" {
            truth.values.row_mut(i).copy_from_slice(&numbers(&r[2]));
        } else if r[0] == "proportions" && *case == others {
            for (value, v) in estimated.values.row_mut(i).iter_mut().zip(numbers(&r[2])) {
                *value = (v * 1000.0).round() / 1000.0;
            }
        }
    }
    let m = evaluate(&truth, &estimated).unwrap();
    let by_type = |f: fn(&Accuracy) -> f64| m.cell_types.iter().map(f).collect::<Vec<_>>();
    for (_, r) in records.iter().filter(|r| r.1[0] == "metric") {
        let got = match r[1].as_str() {
            "RMSD" => vec![m.total.rmsd],
            "mAD" => vec![m.total.mad],
            "Pearson" => vec![m.total.pearson],
            "RMSD_by_sample" => by_type(|a| a.rmsd),
            "mAD_by_sample" => by_type(|a| a.mad),
            _ => by_type(|a| a.pearson),
        };
        close(&r[1], &got, &numbers(&r[2]), 0.0, 1e-9);
    }
}

#[test]
fn parse_tree() {
    let tree = Node::parse(" ((T cell, NK-cell), ((B1,B2),B3) ,C1);").unwrap();
    assert_eq!(tree.to_string(), "((T cell,NK-cell),((B1,B2),B3),C1)");
    assert!(tree.children[0].children.is_empty());
    for bad in ["((A,B),C", "(A,B))", "(A,,B)", "", "(A)(B)"] {
        assert!(Node::parse(bad).is_err(), "{bad}");
    }
}

#[test]
fn options_and_errors() {
    let bulk = Table::read(&path("bulk.tsv")).unwrap();
    let cells = cells("sample");
    let run = |tree: &Node, options: &Options| deconvolve_tree(&bulk, &cells, tree, None, options);
    let base = Options {
        logfc_threshold: 1.0,
        ..Default::default()
    };

    let mut tree = Node::parse(TREE).unwrap();
    tree.children[0].adjust = Some(|o| o.markers = Some(names("g1 g8 g15 g22 g29")));
    tree.children[1].whole = true;
    let result = run(&tree, &base).unwrap();
    assert_eq!(result.children.len(), 1);
    assert_eq!(result.proportions.rows.len(), 3);
    assert_eq!(result.children[0].markers, names("g1 g8 g15 g22 g29"));

    let tree = Node::parse(TREE).unwrap();
    let with_threads = |threads| {
        let options = Options {
            threads,
            ..base.clone()
        };
        run(&tree, &options).unwrap().proportions
    };
    let (one, seven) = (with_threads(1), with_threads(7));
    assert_eq!(one.values.data(), seven.values.data());
    for j in 0..bulk.cols.len() {
        let sum: f64 = (0..one.rows.len()).map(|i| one.values[(i, j)]).sum();
        close("sum", &[sum], &[1.0], 1e-9, 0.0);
    }

    let mut empty = bulk.clone();
    for g in 0..empty.rows.len() {
        empty.values[(g, 1)] = 0.0;
    }
    for include_other_branches in [false, true] {
        let options = Options {
            include_other_branches,
            ..base.clone()
        };
        let found = deconvolve_tree(&empty, &cells, &tree, None, &options).unwrap();
        for i in 0..6 {
            for (s, v) in found.proportions.values.row(i).iter().enumerate() {
                assert_eq!(v.is_nan(), s == 1, "only the empty sample has NaN");
            }
        }
    }

    let parse = |text| Node::parse(text).unwrap();
    let pair = Node::new(names("A1 A2"), vec![]);
    let with = |change: fn(&mut Options)| {
        let mut options = base.clone();
        change(&mut options);
        options
    };
    for (tree, options, want) in [
        (parse("((A1,A2),(B1,X9))"), base.clone(), "not in the data"),
        (parse("((A1,A2),(A1,B1))"), base.clone(), "repeated"),
        (
            Node::new(names("A1 A2 B1"), vec![pair]),
            base.clone(),
            "children",
        ),
        (
            parse(TREE),
            with(|o| o.logfc_threshold = 20.0),
            "no marker genes",
        ),
        (
            parse(TREE),
            with(|o| (o.all_markers, o.percentile_markers) = (true, Some(2.0))),
            "percentile_markers",
        ),
        (
            parse(TREE),
            with(|o| o.markers = Some(names("none"))),
            "any gene",
        ),
    ] {
        let message = run(&tree, &options).unwrap_err().to_string();
        assert!(message.contains(want), "{message}");
    }
}
