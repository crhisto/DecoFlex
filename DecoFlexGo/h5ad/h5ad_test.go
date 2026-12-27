package h5ad

import (
	"bytes"
	"slices"
	"strings"
	"testing"

	decoflex "github.com/crhisto/DecoFlex/DecoFlexGo"
)

const folder = "../../reference_cases/"

// The files, written by AnnData, have the same data as the ones of text.
func TestRead(t *testing.T) {
	testRead(t, "cells.h5ad", "", "raw", "csc", "dense")
	testRead(t, "cells_lzf.h5ad", "", "raw", "csc", "dense", "chunks")
}

func testRead(t *testing.T, name string, layers ...string) {
	want, err := decoflex.ReadCells(folder+"counts.mtx", folder+"genes.txt", folder+"cells.tsv", "type", "sample")
	if err != nil {
		t.Fatal(err)
	}
	for _, layer := range layers {
		got, err := Read(folder+name, "type", "sample", layer)
		if err != nil {
			t.Fatal(err)
		}
		if !slices.Equal(got.Genes, want.Genes) || !slices.Equal(got.Types, want.Types) ||
			!slices.Equal(got.Samples, want.Samples) || !slices.Equal(got.Start, want.Start) ||
			!slices.Equal(got.Cell, want.Cell) || !slices.Equal(got.Value, want.Value) {
			t.Errorf("%s: the layer %q is different", name, layer)
		}
	}
	got, err := Read(folder+name, "in_tree", "number", "")
	if err != nil {
		t.Fatal(err)
	}
	for i, name := range want.Types {
		if name == "X1" {
			want.Types[i] = ""
		}
	}
	if !slices.Equal(got.Types, want.Types) || got.Samples[12] != "12" {
		t.Errorf("%s: got the types %q and the sample %q", name, got.Types, got.Samples[12])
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

func TestDecompress(t *testing.T) {
	// "abc", a copy of 4 bytes from 3 before, and one of 300 (264 + 36) from 1 before.
	in := []byte{2, 'a', 'b', 'c', 2 << 5, 2, 7 << 5, 255, 0, 7 << 5, 27, 0}
	want := append([]byte("abcabca"), bytes.Repeat([]byte("a"), 300)...)
	if got := decompress(in, len(want)); !bytes.Equal(got, want) {
		t.Errorf("got %q", got)
	}
	for _, in := range [][]byte{{5, 'a'}, {0, 'a', 1 << 5}, {0, 'a', 7 << 5, 0}, {0, 'a', 1 << 5, 1}, {0, 'a', 1 << 5, 0}} {
		if got := decompress(in, 3); got != nil {
			t.Errorf("%v is not correct, but got %q", in, got)
		}
	}
}
