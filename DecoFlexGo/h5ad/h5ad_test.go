package h5ad

import (
	"slices"
	"strings"
	"testing"

	decoflex "github.com/crhisto/DecoFlex/DecoFlexGo"
)

const folder = "../../reference_cases/"

// The file, written by AnnData, has the same data as the ones of text.
func TestRead(t *testing.T) {
	want, err := decoflex.ReadCells(folder+"counts.mtx", folder+"genes.txt", folder+"cells.tsv", "type", "sample")
	if err != nil {
		t.Fatal(err)
	}
	for _, layer := range []string{"", "raw", "csc", "dense"} {
		got, err := Read(folder+"cells.h5ad", "type", "sample", layer)
		if err != nil {
			t.Fatal(err)
		}
		if !slices.Equal(got.Genes, want.Genes) || !slices.Equal(got.Types, want.Types) ||
			!slices.Equal(got.Samples, want.Samples) || !slices.Equal(got.Start, want.Start) ||
			!slices.Equal(got.Cell, want.Cell) || !slices.Equal(got.Value, want.Value) {
			t.Errorf("the layer %q is different", layer)
		}
	}
	got, err := Read(folder+"cells.h5ad", "in_tree", "number", "")
	if err != nil {
		t.Fatal(err)
	}
	for i, name := range want.Types {
		if name == "X1" {
			want.Types[i] = ""
		}
	}
	if !slices.Equal(got.Types, want.Types) || got.Samples[12] != "12" {
		t.Errorf("got the types %q and the sample %q", got.Types, got.Samples[12])
	}
}

func TestErrors(t *testing.T) {
	for _, arguments := range [][4]string{
		{"cells.tsv", "type", "sample", ""},
		{"cells.h5ad", "missing", "sample", ""},
		{"cells.h5ad", "type", "missing", ""},
		{"cells.h5ad", "type", "", "missing"},
	} {
		_, err := Read(folder+arguments[0], arguments[1], arguments[2], arguments[3])
		if err == nil || !strings.Contains(err.Error(), arguments[0]) {
			t.Errorf("%v: got the error %v", arguments, err)
		}
	}
}
