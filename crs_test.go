package a5

import (
	"encoding/json"
	"math"
	"os"
	"testing"
)

func TestCRSCountAndLength(t *testing.T) {
	if len(crs) != 62 {
		t.Errorf("Expected exactly 62 vertices in CRS, got %d", len(crs))
	}

	for i, v := range crs {
		l := math.Sqrt(v.X*v.X + v.Y*v.Y + v.Z*v.Z)
		if math.Abs(l-1.0) > 1e-15 {
			t.Errorf("Vertex %d is not normalized: length=%f", i, l)
		}
	}
}

func TestCRSMatchesFixture(t *testing.T) {
	data, err := os.ReadFile("testdata/crs-vertices.json")
	if err != nil {
		t.Skipf("Skipping CRS fixture test: %v", err)
	}
	var expected [][3]float64
	if err := json.Unmarshal(data, &expected); err != nil {
		t.Fatalf("Failed to parse fixture: %v", err)
	}

	if len(crs) != len(expected) {
		t.Errorf("Fixture has %d vertices, crs has %d", len(expected), len(crs))
	}

	for i, exp := range expected {
		found := false
		for _, v := range crs {
			dx, dy, dz := v.X-exp[0], v.Y-exp[1], v.Z-exp[2]
			if math.Sqrt(dx*dx+dy*dy+dz*dz) < 1e-10 {
				found = true
				break
			}
		}
		if !found {
			t.Errorf("Expected vertex %d %v not found in CRS", i, exp)
		}
	}
}
