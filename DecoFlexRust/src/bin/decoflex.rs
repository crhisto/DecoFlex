//! Estimates the proportions of the cell types of bulk samples.

use std::io::Write;
use std::process::ExitCode;
use std::str::FromStr;

use decoflex::{deconvolve_tree, discover, Cells, DiscoverOptions, Node, ReferenceType, Table};

const HELP: &str = "\
decoflex --counts counts.mtx --genes genes.txt --cells cells.tsv --type celltype \\
    --sample donor --bulk bulk.tsv --tree '((T,NK),(B,Plasma),Mono)' > proportions.tsv

The cells can also be in a file of AnnData: --h5ad cells.h5ad instead of --counts,
--genes and --cells, if the command was built with the feature h5ad. Without --tree,
it finds the tree and writes it to the standard error. Without --bulk, it only finds
the tree.

  --counts FILE            counts of the cells: Matrix Market file, genes x cells
  --genes FILE             names of the genes of the counts, one per line
  --cells FILE             table with the annotation of the cells, with header
  --h5ad FILE              file of AnnData with the cells, instead of the three above
  --layer NAME             layer of --h5ad with the counts, or raw [X]
  --type NAME              column of --cells or --h5ad with the cell types [celltype]
  --sample NAME            column of --cells or --h5ad with the samples [a single sample]
  --bulk FILE              table with the bulk data: genes x samples
  --tree TREE              tree of cell types, like ((A1,A2),(B1,B2),C)
  --basis                  reference without the correction by the variance
  --others                 add the cell types of the other branches to each reference
  --delete-shared-level    delete below a level the markers that its groups share
  --delete-shared-internal delete the markers of several groups of a level
  --global-markers         use in the last levels the markers of all the cell types
  --all-markers            do not use the minimum correlation strategy
  --test NAME              test of the markers: wilcox, t, bimod, negbinom, poisson or
                           LR [wilcox]
  --marker-strategy NAME   convert_inf_to_zero or threshold_cut
  --logfc NUMBER           minimal log2 fold change of a marker [2]
  --p-adj NUMBER           maximal adjusted p-value of a marker [0.05]
  --min-markers NUMBER     markers of each group that are always used [4]
  --min-delta-cor NUMBER   minimal reduction of the correlation [0.05]
  --max-k NUMBER           maximal number of groups of a level of a discovered tree [3]
  --max-singles NUMBER     maximal number of groups with one cell type in a level of a
                           discovered tree [1]
  --distance NAME          distance of a discovered tree: euclidean, maximum, manhattan
                           or canberra [euclidean]
  --linkage NAME           way of joining the groups of a discovered tree, with the
                           names of hclust in R [average]
  --threads NUMBER         0 uses every CPU [0]";

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

fn number<T: FromStr>(name: &str, text: &str) -> Result<T, String> {
    text.parse()
        .map_err(|_| format!("{name} can not be {text:?}"))
}

#[cfg(feature = "h5ad")]
fn read_h5ad(
    path: &str,
    cell_type: &str,
    sample: Option<&str>,
    layer: Option<&str>,
) -> decoflex::Result<Cells> {
    Cells::read_h5ad(path, cell_type, sample, layer)
}

#[cfg(not(feature = "h5ad"))]
fn read_h5ad(_: &str, _: &str, _: Option<&str>, _: Option<&str>) -> Result<Cells, &'static str> {
    Err("this command was built without the feature h5ad")
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut options = DiscoverOptions::default();
    let (mut counts, mut genes, mut cells) = (String::new(), String::new(), String::new());
    let (mut cell_type, mut sample) = ("celltype".to_string(), None);
    let (mut bulk, mut tree) = (None, None);
    let (mut h5ad, mut layer) = (None, None);
    let mut arguments = std::env::args().skip(1);
    while let Some(argument) = arguments.next() {
        let name = argument.as_str();
        let mut value = || arguments.next().ok_or(format!("{name} needs a value"));
        let markers = &mut options.markers;
        match name {
            "--help" | "-h" => {
                println!("{HELP}");
                return Ok(());
            }
            "--counts" => counts = value()?,
            "--genes" => genes = value()?,
            "--cells" => cells = value()?,
            "--h5ad" => h5ad = Some(value()?),
            "--layer" => layer = Some(value()?),
            "--type" => cell_type = value()?,
            "--sample" => sample = Some(value()?),
            "--bulk" => bulk = Some(value()?),
            "--tree" => tree = Some(value()?),
            "--basis" => markers.reference = ReferenceType::Basis,
            "--others" => markers.include_other_branches = true,
            "--delete-shared-level" => markers.delete_shared_level_markers = true,
            "--delete-shared-internal" => markers.delete_shared_internal_markers = true,
            "--global-markers" => markers.use_global_markers = true,
            "--all-markers" => markers.all_markers = true,
            "--test" => markers.test = value()?.parse()?,
            "--marker-strategy" => markers.marker_strategy = Some(value()?.parse()?),
            "--logfc" => markers.logfc_threshold = number(name, &value()?)?,
            "--p-adj" => markers.p_value_adj = number(name, &value()?)?,
            "--min-markers" => markers.minimum_markers = number(name, &value()?)?,
            "--min-delta-cor" => markers.min_delta_cor_threshold = number(name, &value()?)?,
            "--threads" => markers.threads = number(name, &value()?)?,
            "--max-k" => options.max_k = number(name, &value()?)?,
            "--max-singles" => options.max_singles = number(name, &value()?)?,
            "--distance" => options.distance = value()?.parse()?,
            "--linkage" => options.method = value()?.parse()?,
            _ => return Err(format!("unknown option {name}. Use --help to see them").into()),
        }
    }
    let sample = sample.as_deref();
    let cells = if let Some(path) = h5ad {
        read_h5ad(&path, &cell_type, sample, layer.as_deref())?
    } else if counts.is_empty() || genes.is_empty() || cells.is_empty() {
        let message = "--counts, --genes and --cells, or --h5ad, are required. Use --help to \
                       see the options";
        return Err(message.into());
    } else {
        Cells::read(&counts, &genes, &cells, &cell_type, sample)?
    };
    let tree = match tree {
        Some(text) => Node::parse(&text)?,
        None => {
            let tree = discover(&cells, None, &options)?;
            eprintln!("{tree}");
            tree
        }
    };
    if let Some(bulk) = bulk {
        let bulk = Table::read(&bulk)?;
        let result = deconvolve_tree(&bulk, &cells, &tree, None, &options.markers)?;
        let mut out = std::io::stdout().lock();
        result.proportions.write(&mut out, "celltype")?;
        out.flush()?;
    }
    Ok(())
}
