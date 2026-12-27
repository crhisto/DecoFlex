use std::fmt::Display;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::str::FromStr;

use flate2::read::MultiGzDecoder;

use crate::table::positions;
use crate::{error, Cells, Error, Result, Table};

impl Cells {
    /// Reads the counts of the cells (Matrix Market, genes x cells), the names of
    /// the genes (the first column of a file without header) and the annotation of
    /// the cells (a table with header, in the order of the counts). `type_column`
    /// and `sample_column` are names of columns of the annotation; without the
    /// second, all the cells are from the same sample. Cells with the type NA are
    /// not used. The files can be compressed with gzip.
    pub fn read(
        counts: &str,
        genes: &str,
        cells: &str,
        type_column: &str,
        sample_column: Option<&str>,
    ) -> Result<Self> {
        let mut names = Vec::new();
        read_lines(genes, |line| {
            names.push(fields(line, separator(line)).swap_remove(0));
            Ok(())
        })?;
        let (header, rows) = read_rows(cells)?;
        let column = |name: &str| {
            // R does not write the name of the column with the row names.
            let extra = rows[0].len() - header.len();
            let Some(j) = header.iter().position(|h| h == name) else {
                return error(format!("{cells} does not have the column {name:?}"));
            };
            let known = |v: &String| if v == "NA" { String::new() } else { v.clone() };
            Ok(rows.iter().map(|r| known(&r[extra + j])).collect())
        };
        let types: Vec<String> = column(type_column)?;
        let samples = sample_column.map(column).transpose()?;
        let entries = read_counts(counts, names.len(), types.len())?;
        Self::from_entries(names, types, samples, entries)
    }
}

fn read_counts(path: &str, n_genes: usize, n_cells: usize) -> Result<Vec<(u32, u32, f64)>> {
    let mut entries = Vec::new();
    let (mut first, mut header) = (true, true);
    read_lines(path, |line| {
        if first {
            first = false;
            let supported = line.starts_with("%%MatrixMarket matrix coordinate ")
                && line.ends_with(" general")
                && !line.contains("complex")
                && !line.contains("pattern");
            if !supported {
                return error("it is not a sparse Matrix Market file of numbers".into());
            }
            return Ok(());
        }
        if line.starts_with('%') {
            return Ok(());
        }
        let mut parts = line.split_ascii_whitespace();
        let mut next = || parts.next().unwrap_or_default();
        let (i, j, value) = (number::<usize>(next())?, number::<usize>(next())?, next());
        if header {
            header = false;
            if (i, j) != (n_genes, n_cells) {
                return error(format!(
                    "it has {i} genes x {j} cells, but the names are {n_genes} x {n_cells}"
                ));
            }
        } else if i < 1 || i > n_genes || j < 1 || j > n_cells {
            return error(format!("the position {i}, {j} does not exist"));
        } else {
            entries.push((i as u32 - 1, j as u32 - 1, number(value)?));
        }
        Ok(())
    })?;
    Ok(entries)
}

impl Table {
    /// Reads a table separated by tabs or commas, with the names of the rows in the
    /// first column and the ones of the columns in the header. It can be compressed
    /// with gzip.
    pub fn read(path: &str) -> Result<Self> {
        let (mut header, rows) = read_rows(path)?;
        let cols = header.split_off(header.len() + 1 - rows[0].len());
        let names = rows.iter().map(|r| r[0].clone()).collect();
        let mut table = Self::new(names, cols);
        for (i, row) in rows.iter().enumerate() {
            for (value, text) in table.values.row_mut(i).iter_mut().zip(&row[1..]) {
                *value = number(text).map_err(|e| Error(format!("{path}: {}", e.0)))?;
            }
        }
        if positions(&table.rows).len() != table.rows.len() {
            return error(format!("{path}: there are repeated names of rows"));
        }
        Ok(table)
    }

    /// Writes the table separated by tabs, as [`Table::read`] reads it.
    pub fn write(&self, out: &mut impl Write, corner: &str) -> std::io::Result<()> {
        writeln!(out, "{corner}\t{}", self.cols.join("\t"))?;
        for (i, name) in self.rows.iter().enumerate() {
            write!(out, "{name}")?;
            for value in self.values.row(i) {
                write!(out, "\t{value}")?;
            }
            writeln!(out)?;
        }
        Ok(())
    }
}

fn number<T: FromStr<Err: Display>>(text: &str) -> Result<T> {
    text.parse().map_err(|e| Error(format!("{text:?}: {e}")))
}

fn separator(line: &str) -> char {
    if line.contains('\t') {
        '\t'
    } else {
        ','
    }
}

fn fields(line: &str, separator: char) -> Vec<String> {
    line.split(separator)
        .map(|f| f.trim_matches('"').to_string())
        .collect()
}

/// The header and the rows, which are never empty.
fn read_rows(path: &str) -> Result<(Vec<String>, Vec<Vec<String>>)> {
    let mut header = Vec::new();
    let mut rows: Vec<Vec<String>> = Vec::new();
    let mut split = ',';
    read_lines(path, |line| {
        if header.is_empty() {
            split = separator(line);
            header = fields(line, split);
            return Ok(());
        }
        let row = fields(line, split);
        let expected = rows.first().map_or(row.len(), Vec::len);
        if row.len() != expected || row.len() < header.len() || row.len() > header.len() + 1 {
            return error(format!(
                "the row {:?} does not have the columns of the header",
                row[0]
            ));
        }
        rows.push(row);
        Ok(())
    })?;
    if rows.is_empty() {
        return error(format!("{path} does not have rows"));
    }
    Ok((header, rows))
}

/// Calls `work` for each line that is not empty.
fn read_lines(path: &str, mut work: impl FnMut(&str) -> Result<()>) -> Result<()> {
    let failed = |e: &dyn Display| Error(format!("{path}: {e}"));
    let mut plain = BufReader::new(File::open(path).map_err(|e| failed(&e))?);
    let compressed = plain.fill_buf().map_err(|e| failed(&e))?;
    let mut file: BufReader<Box<dyn Read>> = if compressed.starts_with(b"\x1f\x8b") {
        BufReader::new(Box::new(MultiGzDecoder::new(plain)))
    } else {
        BufReader::new(Box::new(plain))
    };
    let mut line = String::new();
    while file.read_line(&mut line).map_err(|e| failed(&e))? > 0 {
        let text = line.trim_end_matches(['\r', '\n']);
        if !text.is_empty() {
            work(text).map_err(|e| failed(&e.0))?;
        }
        line.clear();
    }
    Ok(())
}
