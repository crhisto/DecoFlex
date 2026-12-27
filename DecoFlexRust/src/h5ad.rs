use std::fmt::Display;

use hdf5_pure::{DType, Dataset, File, H5Element};

use crate::{error, Cells, Error, Result};

impl Cells {
    /// Reads the counts of the cells of an `.h5ad` file of AnnData. They are in `X`, or
    /// in the given layer (`raw` is the `X` of `raw`). `type_column` and
    /// `sample_column` are columns of `obs`; without the second, all the cells are from
    /// the same sample. Cells without type are not used.
    pub fn read_h5ad(
        path: &str,
        type_column: &str,
        sample_column: Option<&str>,
        layer: Option<&str>,
    ) -> Result<Self> {
        let file = File::open(path).map_err(|e| Error(format!("{path}: {e}")))?;
        let read = || {
            let (counts, genes) = match layer {
                None => ("X".to_string(), "var"),
                Some("raw") => ("raw/X".to_string(), "raw/var"),
                Some(layer) => (format!("layers/{layer}"), "var"),
            };
            let types = column(&file, "obs", type_column)?;
            let samples = sample_column.map(|name| column(&file, "obs", name));
            let Some(index) = attribute(&file, genes, "_index") else {
                return error(format!("the names of the genes are not in {genes}"));
            };
            let genes = column(&file, genes, &index)?;
            let entries = match attribute(&file, &counts, "encoding-type") {
                Some(encoding) => sparse(&file, &counts, &encoding, genes.len(), types.len())?,
                None => dense(&file, &counts, genes.len(), types.len())?,
            };
            Self::from_entries(genes, types, samples.transpose()?, entries)
        };
        read().map_err(|e: Error| Error(format!("{path}: {}", e.0)))
    }
}

/// An attribute of a group with text.
fn attribute(file: &File, group: &str, name: &str) -> Option<String> {
    let attributes = file.group(group).ok()?.attrs().ok()?;
    Some(attributes.get(name)?.as_str()?.to_string())
}

fn dataset(file: &File, path: &str) -> Result<Dataset> {
    file.dataset(path).map_err(|e| at(path, e))
}

fn at(path: &str, e: impl Display) -> Error {
    Error(format!("{path}: {e}"))
}

fn numbers<T: H5Element>(file: &File, path: &str) -> Result<Vec<T>> {
    dataset(file, path)?.read().map_err(|e| at(path, e))
}

fn text(file: &File, path: &str) -> Result<Vec<String>> {
    let data = dataset(file, path)?;
    match data.dtype().map_err(|e| at(path, e))? {
        DType::String | DType::VariableLengthString => data.read_string().map_err(|e| at(path, e)),
        _ => {
            let values = data.read::<f64>().map_err(|e| at(path, e))?;
            Ok(values.iter().map(f64::to_string).collect())
        }
    }
}

/// A column of a table as text, with nothing for the missing values.
fn column(file: &File, table: &str, name: &str) -> Result<Vec<String>> {
    let path = format!("{table}/{name}");
    match attribute(file, &path, "encoding-type").as_deref() {
        Some("categorical") => {
            let categories = text(file, &format!("{path}/categories"))?;
            let codes = numbers::<i64>(file, &format!("{path}/codes"))?;
            let name_of = |code: i64| match usize::try_from(code) {
                Err(_) => Ok(String::new()),
                Ok(i) if i < categories.len() => Ok(categories[i].clone()),
                _ => error(format!("{path}: the category {code} does not exist")),
            };
            codes.into_iter().map(name_of).collect()
        }
        Some("nullable-string-array") => {
            let mut values = text(file, &format!("{path}/values"))?;
            let missing = numbers::<i8>(file, &format!("{path}/mask"))?;
            for (value, _) in values.iter_mut().zip(missing).filter(|(_, m)| *m != 0) {
                value.clear();
            }
            Ok(values)
        }
        _ => text(file, &path),
    }
}

type Entries = Vec<(u32, u32, f64)>;

fn dense(file: &File, path: &str, n_genes: usize, n_cells: usize) -> Result<Entries> {
    let shape = dataset(file, path)?.shape().map_err(|e| at(path, e))?;
    if shape != [n_cells as u64, n_genes as u64] {
        return error(format!(
            "{path} is {shape:?}, but the names are {n_cells} cells x {n_genes} genes"
        ));
    }
    let values = numbers::<f64>(file, path)?.into_iter().enumerate();
    let entries = values.map(|(i, v)| ((i % n_genes) as u32, (i / n_genes) as u32, v));
    Ok(entries.filter(|e| e.2 != 0.0).collect())
}

fn sparse(
    file: &File,
    path: &str,
    encoding: &str,
    n_genes: usize,
    n_cells: usize,
) -> Result<Entries> {
    let by_cells = match encoding {
        "csr_matrix" => true,
        "csc_matrix" => false,
        _ => return error(format!("{path}: the encoding {encoding} is not known")),
    };
    let (rows, columns) = if by_cells {
        (n_cells, n_genes)
    } else {
        (n_genes, n_cells)
    };
    let values = numbers::<f64>(file, &format!("{path}/data"))?;
    let indices = numbers::<u64>(file, &format!("{path}/indices"))?;
    let starts = numbers::<u64>(file, &format!("{path}/indptr"))?;
    if starts.len() != rows + 1
        || starts[0] != 0
        || starts[rows] != values.len() as u64
        || starts.windows(2).any(|w| w[0] > w[1])
        || indices.len() != values.len()
        || indices.iter().any(|&i| i >= columns as u64)
    {
        return error(format!(
            "{path} does not have {n_cells} cells x {n_genes} genes"
        ));
    }
    let mut entries = Vec::with_capacity(values.len());
    for row in 0..rows {
        for i in starts[row] as usize..starts[row + 1] as usize {
            let (row, column) = (row as u32, indices[i] as u32);
            let (gene, cell) = if by_cells {
                (column, row)
            } else {
                (row, column)
            };
            entries.push((gene, cell, values[i]));
        }
    }
    Ok(entries)
}
