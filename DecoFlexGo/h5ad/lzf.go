package h5ad

import (
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"math"

	"github.com/scigolib/hdf5"
)

// The library reads the two bytes after a long copy of LZF in the wrong order, so the
// datasets with this compression are read here. AnnData writes them with structures of
// version 1 and no other filter; what is different is an error.

const lzf hdf5.FilterID = 32000

var (
	little     = binary.LittleEndian
	errFormat  = errors.New("it is compressed with lzf in a format that can not be read. Write the file with gzip")
	errCorrupt = errors.New("its data compressed with lzf is not correct")
)

func isLZF(dataset *hdf5.Dataset) bool {
	layout, err := dataset.Layout()
	if err != nil {
		return false
	}
	for _, filter := range layout.Filters {
		if filter.ID == lzf {
			return true
		}
	}
	return false
}

func (f *file) lzfNumbers(dataset *hdf5.Dataset) ([]float64, error) {
	kind, err := dataset.Datatype()
	if err != nil {
		return nil, err
	}
	width := int(kind.Size)
	float := kind.Class == hdf5.ClassFloat
	integer := kind.Class == hdf5.ClassInteger || kind.Class == hdf5.ClassEnum
	if kind.Order == hdf5.OrderBigEndian || !(float && (width == 4 || width == 8) || integer && width <= 8) {
		return nil, errFormat
	}
	data, err := f.lzfData(dataset, width)
	if err != nil {
		return nil, err
	}
	out := make([]float64, len(data)/width)
	for i := range out {
		var bits uint64
		for at, b := range data[i*width : (i+1)*width] {
			bits |= uint64(b) << (8 * at)
		}
		unused := 64 - 8*width
		switch {
		case float && width == 4:
			out[i] = float64(math.Float32frombits(uint32(bits)))
		case float:
			out[i] = math.Float64frombits(bits)
		case kind.Signed:
			out[i] = float64(int64(bits<<unused) >> unused)
		default:
			out[i] = float64(bits)
		}
	}
	return out, nil
}

// lzfText reads texts of variable length: the dataset has their places in the heaps.
func (f *file) lzfText(dataset *hdf5.Dataset) ([]string, error) {
	kind, err := dataset.Datatype()
	if err != nil {
		return nil, err
	}
	if !kind.VariableString || kind.Size != 16 {
		return nil, errFormat
	}
	data, err := f.lzfData(dataset, 16)
	if err != nil {
		return nil, err
	}
	heaps := map[uint64]map[uint32][]byte{}
	out := make([]string, len(data)/16)
	for i := range out {
		place := data[i*16:]
		size, address, index := little.Uint32(place), little.Uint64(place[4:]), little.Uint32(place[12:])
		if size == 0 {
			continue
		}
		if heaps[address] == nil {
			if heaps[address], err = f.heap(address); err != nil {
				return nil, err
			}
		}
		text := heaps[address][index]
		if uint64(len(text)) < uint64(size) {
			return nil, errCorrupt
		}
		out[i] = string(text[:size])
	}
	return out, nil
}

func (f *file) bytes(address, size uint64) ([]byte, error) {
	if size > math.MaxUint32 {
		return nil, errCorrupt
	}
	out := make([]byte, size)
	if _, err := io.ReadFull(io.NewSectionReader(f.source.Reader(), int64(address), int64(size)), out); err != nil {
		return nil, fmt.Errorf("%w: %w", errCorrupt, err)
	}
	return out, nil
}

// heap reads the objects of a global heap by their index.
func (f *file) heap(address uint64) (map[uint32][]byte, error) {
	head, err := f.bytes(address, 16)
	if err != nil {
		return nil, err
	}
	if string(head[:4]) != "GCOL" {
		return nil, errCorrupt
	}
	data, err := f.bytes(address, little.Uint64(head[8:]))
	if err != nil {
		return nil, err
	}
	out := map[uint32][]byte{}
	for at := 16; at+16 <= len(data); {
		index, size := little.Uint16(data[at:]), little.Uint64(data[at+8:])
		if index == 0 { // the free space, at the end
			break
		}
		at += 16
		if size > uint64(len(data)-at) {
			return nil, errCorrupt
		}
		out[uint32(index)] = data[at : at+int(size)]
		at += (int(size) + 7) / 8 * 8
	}
	return out, nil
}

// lzfData reads the bytes of all the values, of the given width, by rows.
func (f *file) lzfData(dataset *hdf5.Dataset, width int) ([]byte, error) {
	layout, err := dataset.Layout()
	if err != nil {
		return nil, err
	}
	shape, err := dataset.Shape()
	if err != nil {
		return nil, err
	}
	if len(layout.Filters) != 1 || f.source.Superblock().OffsetSize != 8 {
		return nil, errFormat
	}
	rows, columns, chunkRows, chunkColumns := 0, 1, 0, 1
	switch len(shape) {
	case 2:
		columns, chunkColumns = int(shape[1]), int(layout.ChunkDims[1])
		fallthrough
	case 1:
		rows, chunkRows = int(shape[0]), int(layout.ChunkDims[0])
	default:
		return nil, errFormat
	}
	out := make([]byte, rows*columns*width)
	if len(out) == 0 {
		return out, nil
	}
	tree, err := f.chunkTree(dataset.Address())
	if err != nil {
		return nil, err
	}
	missing := ((rows + chunkRows - 1) / chunkRows) * ((columns + chunkColumns - 1) / chunkColumns)
	err = f.chunks(tree, -1, len(shape), chunkRows*chunkColumns*width, func(chunk []byte, start []uint64) error {
		if start[0] >= uint64(rows) || len(shape) == 2 && start[1] >= uint64(columns) {
			return errCorrupt
		}
		first, column := int(start[0]), 0
		if len(shape) == 2 {
			column = int(start[1])
		}
		size := min(chunkColumns, columns-column) * width
		for row := range min(chunkRows, rows-first) {
			copy(out[((first+row)*columns+column)*width:][:size], chunk[row*chunkColumns*width:])
		}
		missing--
		return nil
	})
	if err == nil && missing != 0 {
		err = errCorrupt
	}
	return out, err
}

// chunkTree finds the address of the B-tree of the chunks in the header of a dataset.
func (f *file) chunkTree(header uint64) (uint64, error) {
	head, err := f.bytes(header, 16)
	if err != nil {
		return 0, err
	}
	if head[0] != 1 {
		return 0, errFormat
	}
	type block struct{ address, size uint64 }
	blocks := []block{{header + 16, uint64(little.Uint32(head[8:]))}}
	for i := 0; i < len(blocks); i++ {
		data, err := f.bytes(blocks[i].address, blocks[i].size)
		if err != nil {
			return 0, err
		}
		for len(data) >= 8 {
			kind, size := little.Uint16(data), int(little.Uint16(data[2:]))
			if data = data[8:]; size > len(data) {
				return 0, errCorrupt
			}
			message := data[:size]
			switch {
			case kind == 8 && size >= 11: // the layout
				if message[0] != 3 {
					return 0, errFormat
				}
				return little.Uint64(message[3:]), nil
			case kind == 16 && size >= 16: // the header continues in another place
				blocks = append(blocks, block{little.Uint64(message), little.Uint64(message[8:])})
			}
			data = data[size:]
		}
	}
	return 0, errFormat
}

// chunks visits the chunks of a B-tree, of size bytes each, with the position of their
// first value. The level is the one the node has to have, or -1 for the first.
func (f *file) chunks(address uint64, level, dimensions, size int, visit func([]byte, []uint64) error) error {
	head, err := f.bytes(address, 24)
	if err != nil {
		return err
	}
	if string(head[:4]) != "TREE" || head[4] != 1 || level >= 0 && int(head[5]) != level {
		return errCorrupt
	}
	level = int(head[5])
	// An entry has the size, the filters not applied, the position (with one more
	// dimension, for the bytes of a value) and the address.
	width := 8 + 8*(dimensions+1) + 8
	entries, err := f.bytes(address+24, uint64(int(little.Uint16(head[6:]))*width))
	if err != nil {
		return err
	}
	for ; len(entries) > 0; entries = entries[width:] {
		child := little.Uint64(entries[width-8:])
		if level > 0 {
			if err := f.chunks(child, level-1, dimensions, size, visit); err != nil {
				return err
			}
			continue
		}
		stored := little.Uint32(entries)
		if uint64(stored) > uint64(size) {
			return errCorrupt
		}
		chunk, err := f.bytes(child, uint64(stored))
		if err != nil {
			return err
		}
		if little.Uint32(entries[4:]) == 0 {
			chunk = decompress(chunk, size)
		}
		if len(chunk) != size {
			return errCorrupt
		}
		start := make([]uint64, dimensions)
		for i := range start {
			start[i] = little.Uint64(entries[8+8*i:])
		}
		if err := visit(chunk, start); err != nil {
			return err
		}
	}
	return nil
}

// decompress returns nothing if the data is not correct.
func decompress(in []byte, size int) []byte {
	out := make([]byte, 0, size)
	for len(in) > 0 {
		control := int(in[0])
		in = in[1:]
		if control < 32 { // values as they are
			if len(in) < control+1 {
				return nil
			}
			out, in = append(out, in[:control+1]...), in[control+1:]
			continue
		}
		length := control >> 5
		if length == 7 && len(in) > 0 {
			length += int(in[0])
			in = in[1:]
		}
		if len(in) == 0 {
			return nil
		}
		from := len(out) - (control&31)<<8 - int(in[0]) - 1
		in = in[1:]
		if from < 0 || len(out)+length+2 > size {
			return nil
		}
		for i := range length + 2 { // it can include values of the same copy
			out = append(out, out[from+i])
		}
	}
	return out
}
