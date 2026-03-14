package a5

import (
	"encoding/json"
	"os"
	"testing"
)

type resolutionMaskFixture struct {
	Resolution int    `json:"resolution"`
	Mask       string `json:"mask"`
}

type testIDFixture struct {
	Hex string `json:"hex"`
}

type res30LocationFixture struct {
	Lon        float64 `json:"lon"`
	Lat        float64 `json:"lat"`
	Name       string  `json:"name"`
	Hex        string  `json:"hex"`
	Resolution int     `json:"resolution"`
}

type serializationFixtures struct {
	ResolutionMasks []string               `json:"resolutionMasks"`
	TestIDs         []string               `json:"testIds"`
	Res30Locations  []res30LocationFixture `json:"res30Locations"`
}

func loadSerializationFixtures(t *testing.T) serializationFixtures {
	t.Helper()
	data, err := os.ReadFile("testdata/serialization.json")
	if err != nil {
		t.Fatalf("Failed to load serialization.json: %v", err)
	}
	var fixtures serializationFixtures
	if err := json.Unmarshal(data, &fixtures); err != nil {
		t.Fatalf("Failed to parse serialization.json: %v", err)
	}
	return fixtures
}

func TestCorrectNumberOfMasks(t *testing.T) {
	fixtures := loadSerializationFixtures(t)
	if len(fixtures.ResolutionMasks) != MAX_RESOLUTION+1 {
		t.Errorf("Expected %d masks, got %d", MAX_RESOLUTION+1, len(fixtures.ResolutionMasks))
	}
}

func TestEncodesResolutionCorrectly(t *testing.T) {
	fixtures := loadSerializationFixtures(t)
	originID := uint8(0)
	segment := 4

	for i, expectedBinary := range fixtures.ResolutionMasks {
		cell := A5Cell{
			OriginID:   originID,
			Segment:    segment,
			S:          0,
			Resolution: i,
		}
		serialized, err := Serialize(cell)
		if err != nil {
			t.Errorf("Failed to serialize cell at resolution %d: %v", i, err)
			continue
		}
		actualBinary := formatBinary(serialized, 64)
		if actualBinary != expectedBinary {
			t.Errorf("Resolution %d: expected %s, got %s", i, expectedBinary, actualBinary)
		}
	}
}

func TestCorrectlyExtractsResolution(t *testing.T) {
	fixtures := loadSerializationFixtures(t)
	for i, binary := range fixtures.ResolutionMasks {
		if len(binary) != 64 {
			t.Errorf("Binary mask at index %d has wrong length: %d", i, len(binary))
			continue
		}
		n, err := parseBinary(binary)
		if err != nil {
			t.Errorf("Failed to parse binary at index %d: %v", i, err)
			continue
		}
		resolution := GetResolution(n)
		if resolution != i {
			t.Errorf("Resolution %d: expected %d, got %d", i, i, resolution)
		}
	}
}

func TestRoundTripTestIDs(t *testing.T) {
	fixtures := loadSerializationFixtures(t)
	for _, id := range fixtures.TestIDs {
		serialized, err := HexToU64(id)
		if err != nil {
			t.Errorf("Failed to parse hex %s: %v", id, err)
			continue
		}
		deserialized, err := Deserialize(serialized)
		if err != nil {
			t.Errorf("Failed to deserialize %s: %v", id, err)
			continue
		}
		reserialized, err := Serialize(deserialized)
		if err != nil {
			t.Errorf("Failed to reserialize %s: %v", id, err)
			continue
		}
		if reserialized != serialized {
			t.Errorf("Round trip failed for %s: got %x, want %x", id, reserialized, serialized)
		}
	}
}

func TestSerializeDeserializeRoundTrip(t *testing.T) {
	originID := uint8(0)
	segment := 4

	for resolution := 0; resolution <= MAX_RESOLUTION; resolution++ {
		cell := A5Cell{
			OriginID:   originID,
			Segment:    segment,
			S:          0,
			Resolution: resolution,
		}
		serialized, err := Serialize(cell)
		if err != nil {
			t.Errorf("Failed to serialize at resolution %d: %v", resolution, err)
			continue
		}
		deserialized, err := Deserialize(serialized)
		if err != nil {
			t.Errorf("Failed to deserialize at resolution %d: %v", resolution, err)
			continue
		}

		if deserialized.OriginID != originID {
			t.Errorf("Resolution %d: origin ID mismatch, got %d, want %d", resolution, deserialized.OriginID, originID)
		}
		if resolution == 0 {
			if deserialized.Segment != 0 {
				t.Errorf("Resolution %d: segment should be 0, got %d", resolution, deserialized.Segment)
			}
		} else {
			if deserialized.Segment != segment {
				t.Errorf("Resolution %d: segment mismatch, got %d, want %d", resolution, deserialized.Segment, segment)
			}
		}
		if deserialized.S != 0 {
			t.Errorf("Resolution %d: S should be 0, got %d", resolution, deserialized.S)
		}
		if deserialized.Resolution != resolution {
			t.Errorf("Resolution %d: resolution mismatch, got %d", resolution, deserialized.Resolution)
		}
		if GetResolution(serialized) != resolution {
			t.Errorf("Resolution %d: GetResolution returned %d", resolution, GetResolution(serialized))
		}
	}
}

func TestCellToChildrenCellToParent(t *testing.T) {
	fixtures := loadSerializationFixtures(t)
	for _, id := range fixtures.TestIDs {
		cell, err := HexToU64(id)
		if err != nil {
			t.Errorf("Failed to parse hex %s: %v", id, err)
			continue
		}
		resolution := GetResolution(cell)
		if resolution >= MAX_RESOLUTION {
			continue
		}
		children, err := CellToChildren(cell, -1)
		if err != nil {
			t.Errorf("Failed to get children for %s: %v", id, err)
			continue
		}
		for _, child := range children {
			if GetResolution(child) != resolution+1 {
				continue
			}
			parent, err := CellToParent(child, -1)
			if err != nil {
				t.Errorf("Failed to get parent for child of %s: %v", id, err)
				continue
			}
			if parent != cell {
				t.Errorf("Parent round trip failed for %s: parent %x != cell %x", id, parent, cell)
			}
		}
	}
}

func TestCellToChildrenSameResolution(t *testing.T) {
	fixtures := loadSerializationFixtures(t)
	for _, id := range fixtures.TestIDs {
		cell, err := HexToU64(id)
		if err != nil {
			continue
		}
		resolution := GetResolution(cell)
		children, err := CellToChildren(cell, resolution)
		if err != nil {
			continue
		}
		if len(children) != 1 || children[0] != cell {
			t.Errorf("CellToChildren with same resolution should return self for %s", id)
		}
	}
}

func TestCellToParentSameResolution(t *testing.T) {
	fixtures := loadSerializationFixtures(t)
	for _, id := range fixtures.TestIDs {
		cell, err := HexToU64(id)
		if err != nil {
			continue
		}
		resolution := GetResolution(cell)
		parent, err := CellToParent(cell, resolution)
		if err != nil {
			continue
		}
		if parent != cell {
			t.Errorf("CellToParent with same resolution should return self for %s", id)
		}
	}
}

func formatBinary(n uint64, width int) string {
	bin := ""
	for i := width - 1; i >= 0; i-- {
		if n&(1<<i) != 0 {
			bin += "1"
		} else {
			bin += "0"
		}
	}
	return bin
}

func parseBinary(s string) (uint64, error) {
	var n uint64
	for _, c := range s {
		n <<= 1
		if c == '1' {
			n |= 1
		}
	}
	return n, nil
}
