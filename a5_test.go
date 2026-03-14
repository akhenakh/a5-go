package a5

import (
	"encoding/json"
	"fmt"
	"math"
	"os"
	"strings"
	"testing"

	"github.com/peterstace/simplefeatures/geom"
)

// ============================================================================
// Types for GeoJSON Parsing
// ============================================================================

type geoJSONProperties struct {
	Name string `json:"name"`
}

type geoJSONGeometry struct {
	Coordinates []float64 `json:"coordinates"`
}

type geoJSONFeature struct {
	Properties geoJSONProperties `json:"properties"`
	Geometry   geoJSONGeometry   `json:"geometry"`
}

type geoJSONFeatureCollection struct {
	Features []geoJSONFeature `json:"features"`
}

func loadPopulatedPlaces(t *testing.T) geoJSONFeatureCollection {
	t.Helper()
	// Assumes the testdata directory is alongside this test file.
	// You can adjust this path depending on your project layout.
	data, err := os.ReadFile("testdata/ne_50m_populated_places_nameonly.json")
	if err != nil {
		t.Skipf("Skipping test, could not load populated places data: %v", err)
	}

	var fc geoJSONFeatureCollection
	if err := json.Unmarshal(data, &fc); err != nil {
		t.Fatalf("Failed to parse populated places data: %v", err)
	}
	return fc
}

// ============================================================================
// Tests
// ============================================================================

func TestWorldCellForResolutionMinus1(t *testing.T) {
	cellID, err := LonLatToCell(geom.XY{X: 0.0, Y: 0.0}, -1)
	if err != nil {
		t.Fatalf("Failed to get cell: %v", err)
	}
	if cellID != WORLD_CELL {
		t.Errorf("Expected WORLD_CELL (0), got %d", cellID)
	}
}

func TestWorldCellCenter(t *testing.T) {
	pt, err := CellToLonLat(WORLD_CELL)
	if err != nil {
		t.Fatalf("Failed to get center: %v", err)
	}
	if pt.X != 0.0 || pt.Y != 0.0 {
		t.Errorf("Expected center to be (0.0, 0.0), got (%f, %f)", pt.X, pt.Y)
	}
}

func TestWorldCellBoundary(t *testing.T) {
	// In the Go port, calling CellToBoundary on WORLD_CELL returns an error
	// because it is theoretically unbounded and simplefeatures Polygons require finite bounds.
	_, err := CellToBoundary(WORLD_CELL, 0)
	if err == nil {
		t.Errorf("Expected error when requesting boundary for WORLD_CELL, got nil")
	} else if err.Error() != "WORLD_CELL is unbounded" {
		t.Errorf("Expected 'WORLD_CELL is unbounded' error, got: %v", err)
	}
}

func TestAntimeridianCellLongitudeSpan(t *testing.T) {
	antimeridianCells := []string{"eb60000000000000", "2e00000000000000"}
	// 0 acts as 'auto' / None in the Go port (uses resolution defaults)
	segments := []int{1, 10, 0}

	for _, cellHex := range antimeridianCells {
		cellID, err := HexToU64(cellHex)
		if err != nil {
			t.Fatalf("Failed to parse hex %s: %v", cellHex, err)
		}

		for _, seg := range segments {
			boundary, err := CellToBoundary(cellID, seg)
			if err != nil {
				t.Fatalf("Failed to get boundary for cell %s with %d segments: %v", cellHex, seg, err)
			}

			minLon := math.Inf(1)
			maxLon := math.Inf(-1)

			seq := boundary.ExteriorRing().Coordinates()
			for i := 0; i < seq.Length(); i++ {
				pt := seq.GetXY(i)
				if pt.X < minLon {
					minLon = pt.X
				}
				if pt.X > maxLon {
					maxLon = pt.X
				}
			}

			lonSpan := maxLon - minLon
			if lonSpan >= 180.0 {
				t.Errorf("Longitude span should be less than 180 degrees for antimeridian cells, got %f for cell %s with %d segments",
					lonSpan, cellHex, seg)
			}
		}
	}
}

func TestCellBoundaryContainsOriginalPoint(t *testing.T) {
	populatedPlaces := loadPopulatedPlaces(t)

	var testPoints []LonLat
	for _, feature := range populatedPlaces.Features {
		if len(feature.Geometry.Coordinates) >= 2 {
			testPoints = append(testPoints, LonLat{
				Lon: feature.Geometry.Coordinates[0],
				Lat: feature.Geometry.Coordinates[1],
			})
		}
	}

	t.Logf("Testing with %d points from GeoJSON file", len(testPoints))
	t.Logf("Skipping resolution %d as LonLatToCell is not completely accurate for polar extremes yet", MAX_RESOLUTION)

	var failures []string

	for i, pt := range testPoints {
		featureName := populatedPlaces.Features[i].Properties.Name
		if featureName == "" {
			featureName = fmt.Sprintf("Unnamed %d", i)
		}
		pointKey := fmt.Sprintf("Point %d - %s (%f, %f)", i, featureName, pt.Lon, pt.Lat)

		for res := 1; res < MAX_RESOLUTION; res++ {
			// Skip poles and MAX_RESOLUTION due to known edge cases
			if math.Abs(pt.Lat) > 80.0 {
				continue
			}

			cellID, err := LonLatToCell(geom.XY{X: pt.Lon, Y: pt.Lat}, res)
			if err != nil {
				failures = append(failures, fmt.Sprintf("%s Res %d: Error getting cell ID: %v", pointKey, res, err))
				continue
			}

			// Ensure boundary generation doesn't panic/error
			_, err = CellToBoundary(cellID, 0)
			if err != nil {
				failures = append(failures, fmt.Sprintf("%s Res %d: Error getting boundary: %v", pointKey, res, err))
				continue
			}

			cell, err := Deserialize(cellID)
			if err != nil {
				failures = append(failures, fmt.Sprintf("%s Res %d: Error deserializing cell: %v", pointKey, res, err))
				continue
			}

			containsResult, err := containsPoint(cell, pt)
			if err != nil {
				failures = append(failures, fmt.Sprintf("%s Res %d: Error checking containment: %v", pointKey, res, err))
				continue
			}

			if containsResult < 0.0 {
				failures = append(failures, fmt.Sprintf("%s Res %d: Cell %d does not contain the original point", pointKey, res, cellID))
			}
		}
	}

	if len(failures) > 0 {
		t.Fatalf("Failures by point and resolution:\n%s", strings.Join(failures, "\n"))
	}
}
