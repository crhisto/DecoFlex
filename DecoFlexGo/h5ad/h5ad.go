// Package h5ad reads the .h5ad files of AnnData, without the C library of HDF5.
package h5ad

import (
	"fmt"
	"strconv"
	"strings"

	decoflex "github.com/crhisto/DecoFlex/DecoFlexGo"
	"github.com/scigolib/hdf5"
)

// Read reads the counts of the cells of a file. They are in X, or in the layer if it
// is not empty ("raw" is the X of raw). typeColumn and sampleColumn are columns of
// obs; without the second (""), all the cells are from the same sample. Cells without
// type are not used. The files compressed with lzf can not be read: use gzip.
func Read(path, typeColumn, sampleColumn, layer string) (*decoflex.Cells, error) {
	cells, err := read(path, typeColumn, sampleColumn, layer)
	if err != nil {
		return nil, fmt.Errorf("h5ad: %s: %w", path, err)
	}
	return cells, nil
}

type file struct {
	datasets map[string]*hdf5.Dataset
	groups   map[string]*hdf5.Group
}

func read(path, typeColumn, sampleColumn, layer string) (*decoflex.Cells, error) {
	source, err := hdf5.Open(path)
	if err != nil {
		return nil, err
	}
	defer source.Close()
	f := &file{map[string]*hdf5.Dataset{}, map[string]*hdf5.Group{}}
	source.Walk(func(path string, object hdf5.Object) {
		path = strings.Trim(path, "/")
		switch object := object.(type) {
		case *hdf5.Dataset:
			f.datasets[path] = object
		case *hdf5.Group:
			f.groups[path] = object
		}
	})

	counts, genes := "X", "var"
	switch layer {
	case "":
	case "raw":
		counts, genes = "raw/X", "raw/var"
	default:
		counts = "layers/" + layer
	}
	c := &decoflex.Cells{}
	if c.Types, err = f.column("obs", typeColumn); err != nil {
		return nil, err
	}
	if sampleColumn != "" {
		if c.Samples, err = f.column("obs", sampleColumn); err != nil {
			return nil, err
		}
	}
	index, ok := f.attribute(genes, "_index").(string)
	if !ok {
		return nil, fmt.Errorf("the names of the genes are not in %s", genes)
	}
	if c.Genes, err = f.column(genes, index); err != nil {
		return nil, err
	}
	if _, ok := f.groups[counts]; ok {
		return c, f.readSparse(c, counts)
	}
	return c, f.readDense(c, counts)
}

func (f *file) attribute(group, name string) any {
	object, ok := f.groups[group]
	if !ok {
		return nil
	}
	attributes, err := object.Attributes()
	if err != nil {
		return nil
	}
	for _, a := range attributes {
		if a.Name == name {
			value, _ := a.ReadValue()
			return value
		}
	}
	return nil
}

// column reads a column of a table as text, with nothing for the missing values.
func (f *file) column(table, name string) ([]string, error) {
	path := table + "/" + name
	switch f.attribute(path, "encoding-type") {
	case "categorical":
		categories, err := f.text(path + "/categories")
		if err != nil {
			return nil, err
		}
		codes, err := f.integers(path + "/codes")
		if err != nil {
			return nil, err
		}
		out := make([]string, len(codes))
		for i, code := range codes {
			if code >= len(categories) {
				return nil, fmt.Errorf("%s: the category %d does not exist", path, code)
			}
			if code >= 0 {
				out[i] = categories[code]
			}
		}
		return out, nil
	case "nullable-string-array":
		out, err := f.text(path + "/values")
		if err != nil {
			return nil, err
		}
		missing, err := f.integers(path + "/mask")
		if err != nil {
			return nil, err
		}
		for i, is := range missing {
			if is != 0 {
				out[i] = ""
			}
		}
		return out, nil
	}
	return f.text(path)
}

const lzf hdf5.FilterID = 32000

func (f *file) dataset(path string) (*hdf5.Dataset, error) {
	dataset, ok := f.datasets[path]
	if !ok {
		return nil, fmt.Errorf("%s does not exist, or is not of text or numbers", path)
	}
	layout, err := dataset.Layout()
	if err != nil {
		return nil, fmt.Errorf("%s: %w", path, err)
	}
	for _, filter := range layout.Filters {
		if filter.ID == lzf {
			return nil, fmt.Errorf("%s is compressed with lzf, that can not be read. Write the file with gzip", path)
		}
	}
	return dataset, nil
}

func (f *file) text(path string) ([]string, error) {
	dataset, err := f.dataset(path)
	if err != nil {
		return nil, err
	}
	kind, err := dataset.Datatype()
	if err != nil {
		return nil, fmt.Errorf("%s: %w", path, err)
	}
	if kind.Class == hdf5.ClassInteger || kind.Class == hdf5.ClassFloat {
		values, err := dataset.Read()
		if err != nil {
			return nil, fmt.Errorf("%s: %w", path, err)
		}
		out := make([]string, len(values))
		for i, v := range values {
			out[i] = strconv.FormatFloat(v, 'g', -1, 64)
		}
		return out, nil
	}
	if out, err := dataset.ReadStrings(); err == nil {
		return out, nil
	}
	values, err := dataset.ReadVLenBytes()
	if err != nil {
		return nil, fmt.Errorf("%s: %w", path, err)
	}
	out := make([]string, len(values))
	for i, v := range values {
		out[i] = string(v)
	}
	return out, nil
}

func (f *file) numbers(path string) ([]float64, error) {
	dataset, err := f.dataset(path)
	if err != nil {
		return nil, err
	}
	out, err := dataset.Read()
	if err != nil {
		return nil, fmt.Errorf("%s: %w", path, err)
	}
	return out, nil
}

func (f *file) integers(path string) ([]int, error) {
	values, err := f.numbers(path)
	if err != nil {
		return nil, err
	}
	out := make([]int, len(values))
	for i, v := range values {
		out[i] = int(v)
	}
	return out, nil
}

func (f *file) readDense(c *decoflex.Cells, path string) error {
	values, err := f.numbers(path)
	if err != nil {
		return err
	}
	shape, err := f.datasets[path].Shape()
	if err != nil {
		return err
	}
	nCells, nGenes := len(c.Types), len(c.Genes)
	if len(shape) != 2 || int(shape[0]) != nCells || int(shape[1]) != nGenes {
		return fmt.Errorf("%s is %v, but the names are %d cells x %d genes", path, shape, nCells, nGenes)
	}
	c.Start = []int{0}
	for gene := range nGenes {
		for cell := range nCells {
			if v := values[cell*nGenes+gene]; v != 0 {
				c.Cell, c.Value = append(c.Cell, int32(cell)), append(c.Value, v)
			}
		}
		c.Start = append(c.Start, len(c.Value))
	}
	return nil
}

func (f *file) readSparse(c *decoflex.Cells, path string) error {
	values, err := f.numbers(path + "/data")
	if err != nil {
		return err
	}
	indices, err := f.integers(path + "/indices")
	if err != nil {
		return err
	}
	starts, err := f.integers(path + "/indptr")
	if err != nil {
		return err
	}
	encoding := f.attribute(path, "encoding-type")
	rows, columns := len(c.Types), len(c.Genes) // of cells and genes, if it is by cells
	switch encoding {
	case "csr_matrix":
	case "csc_matrix":
		rows, columns = columns, rows
	default:
		return fmt.Errorf("%s: the encoding %v is not known", path, encoding)
	}
	if len(starts) != rows+1 || starts[0] != 0 || starts[rows] != len(values) || len(indices) != len(values) {
		return fmt.Errorf("%s does not have %d cells x %d genes", path, len(c.Types), len(c.Genes))
	}
	for row := range rows {
		if starts[row] > starts[row+1] {
			return fmt.Errorf("%s/indptr is not in order", path)
		}
	}
	for _, i := range indices {
		if i < 0 || i >= columns {
			return fmt.Errorf("%s/indices: %d does not exist", path, i)
		}
	}
	if encoding == "csc_matrix" {
		c.Start, c.Value, c.Cell = starts, values, make([]int32, len(indices))
		for i, cell := range indices {
			c.Cell[i] = int32(cell)
		}
		return nil
	}
	c.Start = make([]int, columns+1)
	for _, gene := range indices {
		c.Start[gene+1]++
	}
	for gene := range columns {
		c.Start[gene+1] += c.Start[gene]
	}
	next := append([]int(nil), c.Start...)
	c.Cell, c.Value = make([]int32, len(values)), make([]float64, len(values))
	for cell := range rows {
		for i := starts[cell]; i < starts[cell+1]; i++ {
			at := next[indices[i]]
			c.Cell[at], c.Value[at] = int32(cell), values[i]
			next[indices[i]]++
		}
	}
	return nil
}
