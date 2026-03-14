package a5

import (
	"encoding/json"
	"math"
	"os"
	"testing"
)

// ============================================================================
// Types for Cell Info Fixtures
// ============================================================================

type numCellsFixture struct {
	Resolution int    `json:"resolution"`
	Count      uint64 `json:"count"`
}

type cellAreaFixture struct {
	Resolution int     `json:"resolution"`
	AreaM2     float64 `json:"areaM2"`
}

type cellInfoFixtures struct {
	NumCells []numCellsFixture `json:"numCells"`
	CellArea []cellAreaFixture `json:"cellArea"`
}

func loadCellInfoFixtures(t *testing.T) cellInfoFixtures {
	t.Helper()
	data, err := os.ReadFile("testdata/cell-info.json")
	if err != nil {
		t.Skipf("Skipping test, could not load cell-info.json: %v", err)
	}

	var fixtures cellInfoFixtures
	if err := json.Unmarshal(data, &fixtures); err != nil {
		t.Fatalf("Failed to parse cell-info fixtures: %v", err)
	}
	return fixtures
}

// ============================================================================
// Tests
// ============================================================================

func TestNumCells(t *testing.T) {
	fixtures := loadCellInfoFixtures(t)

	for _, fixture := range fixtures.NumCells {
		got := NumCells(fixture.Resolution)
		if got != fixture.Count {
			t.Errorf("NumCells(%d) failed: got %d, want %d",
				fixture.Resolution, got, fixture.Count)
		}
	}
}

func TestArea(t *testing.T) {
	fixtures := loadCellInfoFixtures(t)

	for _, fixture := range fixtures.CellArea {
		got := Area(fixture.Resolution)
		want := fixture.AreaM2

		diff := math.Abs(got - want)
		max := math.Max(math.Abs(got), math.Abs(want))

		if diff > 1e-9*max && diff > 1e-9 {
			t.Errorf("Area(%d) failed: got %v, want %v (diff: %v)",
				fixture.Resolution, got, want, diff)
		}
	}
}
