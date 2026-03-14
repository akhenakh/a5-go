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
	// Assumes the fixtures are located in a testdata directory alongside the test.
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

func TestGetNumCells(t *testing.T) {
	fixtures := loadCellInfoFixtures(t)

	for _, fixture := range fixtures.NumCells {
		got := GetNumCells(fixture.Resolution)
		if got != fixture.Count {
			t.Errorf("GetNumCells(%d) failed: got %d, want %d",
				fixture.Resolution, got, fixture.Count)
		}
	}
}

func TestCellArea(t *testing.T) {
	fixtures := loadCellInfoFixtures(t)

	for _, fixture := range fixtures.CellArea {
		got := CellArea(fixture.Resolution)
		want := fixture.AreaM2

		// Calculate absolute difference
		diff := math.Abs(got - want)
		max := math.Max(math.Abs(got), math.Abs(want))

		// Allow a small relative tolerance (1e-9) or absolute tolerance for near-zero values
		if diff > 1e-9*max && diff > 1e-9 {
			t.Errorf("CellArea(%d) failed: got %v, want %v (diff: %v)",
				fixture.Resolution, got, want, diff)
		}
	}
}
