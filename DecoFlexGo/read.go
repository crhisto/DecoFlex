package decoflex

import (
	"bufio"
	"compress/gzip"
	"errors"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"
)

// ReadCells reads the counts of the cells (Matrix Market, genes x cells), the
// names of the genes (the first column of a file without header) and the
// annotation of the cells (a table with header, in the order of the counts). The
// files can be compressed with gzip. See the package h5ad for the files of AnnData.
// typeColumn and sampleColumn are names of columns of the annotation; without
// the second (""), all the cells are from the same sample. Cells with the type NA
// are not used.
func ReadCells(counts, genes, cells, typeColumn, sampleColumn string) (*Cells, error) {
	c := &Cells{}
	if err := readLines(genes, func(line string) error {
		c.Genes = append(c.Genes, fields(line, separator(line))[0])
		return nil
	}); err != nil {
		return nil, err
	}
	header, rows, err := readRows(cells)
	if err != nil {
		return nil, err
	}
	column := func(name string) ([]string, error) {
		// R does not write the name of the column with the row names.
		at := len(rows[0]) - len(header)
		for i, h := range header {
			if h == name {
				out := make([]string, len(rows))
				for r, row := range rows {
					if out[r] = row[at+i]; out[r] == "NA" {
						out[r] = ""
					}
				}
				return out, nil
			}
		}
		return nil, fmt.Errorf("decoflex: %s does not have the column %q", cells, name)
	}
	if c.Types, err = column(typeColumn); err != nil {
		return nil, err
	}
	if sampleColumn != "" {
		if c.Samples, err = column(sampleColumn); err != nil {
			return nil, err
		}
	}
	if err := c.readCounts(counts); err != nil {
		return nil, err
	}
	return c, c.check()
}

func (c *Cells) readCounts(path string) error {
	var gene []int32
	header := true
	first := true
	err := readLines(path, func(line string) error {
		if first {
			first = false
			if !strings.HasPrefix(line, "%%MatrixMarket matrix coordinate ") ||
				!strings.HasSuffix(line, " general") || strings.Contains(line, "complex") ||
				strings.Contains(line, "pattern") {
				return errors.New("it is not a sparse Matrix Market file of numbers")
			}
			return nil
		}
		if line[0] == '%' {
			return nil
		}
		row, rest, _ := strings.Cut(strings.TrimSpace(line), " ")
		col, value, _ := strings.Cut(strings.TrimSpace(rest), " ")
		i, err := strconv.Atoi(row)
		if err != nil {
			return err
		}
		j, err := strconv.Atoi(col)
		if err != nil {
			return err
		}
		if header {
			header = false
			if i != len(c.Genes) || j != len(c.Types) {
				return fmt.Errorf("it has %d genes x %d cells, but the names are %d x %d",
					i, j, len(c.Genes), len(c.Types))
			}
			return nil
		}
		v, err := strconv.ParseFloat(strings.TrimSpace(value), 64)
		if err != nil {
			return err
		}
		if i < 1 || i > len(c.Genes) || j < 1 || j > len(c.Types) {
			return fmt.Errorf("the position %d, %d does not exist", i, j)
		}
		if v != 0 {
			gene, c.Cell, c.Value = append(gene, int32(i-1)), append(c.Cell, int32(j-1)), append(c.Value, v)
		}
		return nil
	})
	if err != nil {
		return err
	}

	// Order the entries by gene.
	c.Start = make([]int, len(c.Genes)+1)
	for _, g := range gene {
		c.Start[g+1]++
	}
	for g := range c.Genes {
		c.Start[g+1] += c.Start[g]
	}
	next := append([]int(nil), c.Start...)
	cell, value := make([]int32, len(gene)), make([]float64, len(gene))
	for i, g := range gene {
		cell[next[g]], value[next[g]] = c.Cell[i], c.Value[i]
		next[g]++
	}
	c.Cell, c.Value = cell, value
	return nil
}

// ReadTable reads a table separated by tabs or commas, with the names of the rows
// in the first column and the ones of the columns in the header. It can be compressed
// with gzip.
func ReadTable(path string) (*Table, error) {
	header, rows, err := readRows(path)
	if err != nil {
		return nil, err
	}
	header = header[len(header)-len(rows[0])+1:]
	t := NewTable(make([]string, len(rows)), header)
	for i, row := range rows {
		t.Rows[i] = row[0]
		for j, text := range row[1:] {
			v, err := strconv.ParseFloat(text, 64)
			if err != nil {
				return nil, fmt.Errorf("decoflex: %s: row %q: %w", path, row[0], err)
			}
			t.Set(i, j, v)
		}
	}
	if len(positions(t.Rows)) != len(t.Rows) {
		return nil, fmt.Errorf("decoflex: %s: there are repeated names of rows", path)
	}
	return t, nil
}

// Write writes the table separated by tabs, as ReadTable reads it.
func (t *Table) Write(w io.Writer, corner string) error {
	out := bufio.NewWriter(w)
	fmt.Fprintln(out, corner+"\t"+strings.Join(t.Cols, "\t"))
	for i, name := range t.Rows {
		out.WriteString(name)
		for _, v := range t.Row(i) {
			out.WriteString("\t" + strconv.FormatFloat(v, 'g', -1, 64))
		}
		out.WriteString("\n")
	}
	return out.Flush()
}

func separator(line string) string {
	if strings.Contains(line, "\t") {
		return "\t"
	}
	return ","
}

func fields(line, separator string) []string {
	out := strings.Split(line, separator)
	for i := range out {
		out[i] = strings.Trim(out[i], `"`)
	}
	return out
}

func readRows(path string) (header []string, rows [][]string, err error) {
	split := ""
	err = readLines(path, func(line string) error {
		if split == "" {
			split = separator(line)
			header = fields(line, split)
			return nil
		}
		row := fields(line, split)
		if extra := len(row) - len(header); extra < 0 || extra > 1 || len(row) != len(append(rows, row)[0]) {
			return fmt.Errorf("the row %q does not have the columns of the header", row[0])
		}
		rows = append(rows, row)
		return nil
	})
	if err == nil && len(rows) == 0 {
		err = fmt.Errorf("decoflex: %s does not have rows", path)
	}
	return header, rows, err
}

// readLines calls do for each line that is not empty.
func readLines(path string, do func(line string) error) error {
	file, err := os.Open(path)
	if err != nil {
		return err
	}
	defer file.Close()
	reader := bufio.NewReader(file)
	lines := bufio.NewScanner(reader)
	if start, _ := reader.Peek(2); string(start) == "\x1f\x8b" {
		plain, err := gzip.NewReader(reader)
		if err != nil {
			return fmt.Errorf("decoflex: %s: %w", path, err)
		}
		lines = bufio.NewScanner(plain)
	}
	lines.Buffer(nil, 1<<30)
	for lines.Scan() {
		if line := strings.TrimSuffix(lines.Text(), "\r"); line != "" {
			if err := do(line); err != nil {
				return fmt.Errorf("decoflex: %s: %w", path, err)
			}
		}
	}
	if err := lines.Err(); err != nil {
		return fmt.Errorf("decoflex: %s: %w", path, err)
	}
	return nil
}
