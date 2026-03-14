package a5

import (
	"fmt"
	"math"
	"testing"

	"github.com/peterstace/simplefeatures/geom"
)

func TestLonLatToCellBasicCases(t *testing.T) {
	testCases := []struct {
		name     string
		lon, lat float64
		res      int
	}{
		// Test at origin (0,0)
		{"origin", 0, 0, 1},
		// Known test IDs from Rust fixtures
		{"london", -0.1276, 51.5074, 5},
		// Equator tests
		{"equator_0", 0, 0, 2},
		{"equator_90", 90, 0, 2},
	}

	for _, tc := range testCases {
		t.Run(tc.name, func(t *testing.T) {
			cellID, err := LonLatToCell(geom.XY{X: tc.lon, Y: tc.lat}, tc.res)
			if err != nil {
				t.Fatalf("LonLatToCell error: %v", err)
			}
			cell, err := Deserialize(cellID)
			if err != nil {
				t.Fatalf("Deserialize error: %v", err)
			}
			t.Logf("CellID: %x, OriginID: %d, Segment: %d, S: %d, Res: %d",
				cellID, cell.OriginID, cell.Segment, cell.S, cell.Resolution)

			center, err := CellToLonLat(cellID)
			if err != nil {
				t.Fatalf("CellToLonLat error: %v", err)
			}
			dist := haversineDistance(tc.lon, tc.lat, center.X, center.Y)
			t.Logf("Input: (%.6f, %.6f), Center: (%.6f, %.6f), Distance: %.2f km",
				tc.lon, tc.lat, center.X, center.Y, dist)
		})
	}
}

func TestOriginFinding(t *testing.T) {
	testCases := []struct {
		name     string
		lon, lat float64
		wantID   uint8
	}{
		{"north_pole", 0, 90, 0},
		{"south_pole", 0, -90, 11},
		{"origin_0_center", -93, 0, 0},
	}

	for _, tc := range testCases {
		t.Run(tc.name, func(t *testing.T) {
			sph := fromLonLat(LonLat{Lon: tc.lon, Lat: tc.lat})
			t.Logf("Spherical: theta=%.6f, phi=%.6f", sph.Theta, sph.Phi)

			minD := math.Inf(1)
			var nearestID uint8
			for i := range globalOrigins {
				o := &globalOrigins[i]
				d := haversine(sph, o.Axis)
				t.Logf("  Origin %d: axis=(%.6f, %.6f), distance=%.6f",
					i, o.Axis.Theta, o.Axis.Phi, d)
				if d < minD {
					minD = d
					nearestID = o.ID
				}
			}
			t.Logf("Nearest origin: %d (expected %d)", nearestID, tc.wantID)
		})
	}
}

func TestHaversine(t *testing.T) {
	// Test haversine distance calculation
	// Haversine on unit sphere: haversine(d) = (1 - cos(d))/2
	// Angular distance from north pole (Phi=Pi/2) to equator (Phi=0) is Pi/2
	// haversine(Pi/2) = (1 - cos(Pi/2))/2 = (1 - 0)/2 = 0.5
	sph1 := Spherical{Theta: 0, Phi: math.Pi / 2} // north pole
	sph2 := Spherical{Theta: 0, Phi: 0}           // equator on prime meridian

	d := haversine(sph1, sph2)
	if math.Abs(d-0.5) > 0.001 {
		t.Errorf("Haversine distance wrong: got %.6f, want ~0.5", d)
	}
}

func TestIJToS(t *testing.T) {
	// Test Hilbert curve conversion
	testCases := []struct {
		u, v      float64
		res       int
		invertJ   bool
		flipIJ    bool
		wantRange bool
	}{
		{0.5, 0.5, 2, false, false, true},
		{1.5, 1.5, 2, false, false, true},
		{0.0, 0.0, 2, false, false, true},
	}

	for _, tc := range testCases {
		s := ijToSInternal(tc.u, tc.v, tc.invertJ, tc.flipIJ, tc.res)
		maxS := uint64(1) << (2 * tc.res)
		t.Logf("ijToSInternal(%.2f, %.2f, res=%d) = %d (max %d)",
			tc.u, tc.v, tc.res, s, maxS)
		if s >= maxS {
			t.Errorf("S value %d out of range [0, %d)", s, maxS)
		}
	}
}

func TestSToAnchorAndBack(t *testing.T) {
	res := 3
	for s := uint64(0); s < 16; s++ {
		anchor := sToAnchorInternal(s, res, false, false)
		// Compute ij from anchor offset
		ij := IJ{anchor.Offset.X, anchor.Offset.Y}

		sBack := ijToSInternal(ij.X, ij.Y, false, false, res)
		t.Logf("S=%d -> Anchor=(%.2f, %.2f, flips=[%d,%d]) -> IJ=(%.2f, %.2f) -> S=%d",
			s, anchor.Offset.X, anchor.Offset.Y, anchor.Flips[0], anchor.Flips[1],
			ij.X, ij.Y, sBack)
	}
}

func TestPentagonVertices(t *testing.T) {
	// Test that pentagon vertices are distinct for various cells
	testCases := []string{
		"cf00000000000000", // Res 1
		"cf80000000000000", // Res 2
		"cf20000000000000", // Res 3
		"cf08000000000000", // Res 4
		"500000000000000",  // Different origin
	}

	for _, hex := range testCases {
		t.Run(hex, func(t *testing.T) {
			cellID, err := HexToU64(hex)
			if err != nil {
				t.Fatalf("HexToU64 error: %v", err)
			}

			cell, err := Deserialize(cellID)
			if err != nil {
				t.Fatalf("Deserialize error: %v", err)
			}
			t.Logf("Cell %s: OriginID=%d, Segment=%d, S=%d, Res=%d",
				hex, cell.OriginID, cell.Segment, cell.S, cell.Resolution)

			pent, err := getPentagon(cell)
			if err != nil {
				t.Fatalf("getPentagon error: %v", err)
			}
			t.Logf("Pentagon has %d vertices:", len(pent.Vertices))
			for i, v := range pent.Vertices {
				t.Logf("  V%d: (%.10f, %.10f)", i, v.X, v.Y)
			}

			// Check distinctness
			for i := 0; i < len(pent.Vertices); i++ {
				for j := i + 1; j < len(pent.Vertices); j++ {
					dx := pent.Vertices[i].X - pent.Vertices[j].X
					dy := pent.Vertices[i].Y - pent.Vertices[j].Y
					dist := math.Sqrt(dx*dx + dy*dy)
					if dist < 1e-10 {
						t.Errorf("Vertices %d and %d are too close: dist=%.12e", i, j, dist)
					}
				}
			}
		})
	}
}

func TestOriginCoordinates(t *testing.T) {
	t.Logf("Testing %d origins:", len(globalOrigins))
	for i, o := range globalOrigins {
		t.Logf("Origin %d: axis=(%.6f, %.6f), angle=%.6f, firstQuintant=%d",
			i, o.Axis.Theta, o.Axis.Phi, o.Angle, o.FirstQuintant)
		t.Logf("  Quat: [%.10f, %.10f, %.10f, %.10f]",
			o.Quat[0], o.Quat[1], o.Quat[2], o.Quat[3])
		t.Logf("  Orientation: %v", o.Orientation)
	}
}

func TestOriginDistanceFromOrigin(t *testing.T) {
	// Test that (0,0) lon/lat goes to the correct origin
	// After LONGITUDE_OFFSET adjustment, (0,0) becomes theta = 93 degrees, phi = ~pi/2
	sph := fromLonLat(LonLat{Lon: 0, Lat: 0})
	t.Logf("Point (0,0) -> spherical: theta=%.6f (%.1f deg), phi=%.6f", sph.Theta, sph.Theta*180/math.Pi, sph.Phi)

	minD := math.Inf(1)
	var nearestID uint8
	for i, o := range globalOrigins {
		d := haversine(sph, o.Axis)
		t.Logf("  Origin %d: axis=(%.6f, %.6f), haversine=%.6f", i, o.Axis.Theta, o.Axis.Phi, d)
		if d < minD {
			minD = d
			nearestID = o.ID
		}
	}
	t.Logf("Nearest origin: %d", nearestID)

	// Origin 0 should be the closest for the north pole region
	// Since (0,0) in lon/lat with 93 degree offset should be at theta=93deg which is NOT near north pole
	// We need to find the correct expected origin
}

func TestGetPentagonForLowRes(t *testing.T) {
	// Test getPentagon for resolution 0 and 1
	for res := 0; res <= 2; res++ {
		t.Run(fmt.Sprintf("res_%d", res), func(t *testing.T) {
			cells, err := GetRes0Cells()
			if err != nil {
				t.Fatalf("GetRes0Cells error: %v", err)
			}
			cellID := cells[0]
			if res > 0 {
				children, err := CellToChildren(cellID, res)
				if err != nil {
					t.Fatalf("CellToChildren error: %v", err)
				}
				cellID = children[0]
			}

			cell, err := Deserialize(cellID)
			if err != nil {
				t.Fatalf("Deserialize error: %v", err)
			}

			pent, err := getPentagon(cell)
			if err != nil {
				t.Fatalf("getPentagon error: %v", err)
			}

			t.Logf("Res %d Cell %x: %d vertices", res, cellID, len(pent.Vertices))
			for i, v := range pent.Vertices {
				t.Logf("  V%d: (%.6f, %.6f)", i, v.X, v.Y)
			}
		})
	}
}

// Helper function - haversine distance in km
func haversineDistance(lon1, lat1, lon2, lat2 float64) float64 {
	const R = 6371.0 // Earth's radius in km
	dLat := (lat2 - lat1) * math.Pi / 180
	dLon := (lon2 - lon1) * math.Pi / 180
	lat1Rad := lat1 * math.Pi / 180
	lat2Rad := lat2 * math.Pi / 180

	a := math.Sin(dLat/2)*math.Sin(dLat/2) +
		math.Sin(lat1Rad)*math.Sin(lat2Rad)*
			math.Sin(dLon/2)*math.Sin(dLon/2)
	c := 2 * math.Atan2(math.Sqrt(a), math.Sqrt(1-a))
	return R * c
}
