package a5

import (
	"fmt"
	"math"
	"testing"

	"github.com/peterstace/simplefeatures/geom"
)

func TestFromPointBasicCases(t *testing.T) {
	testCases := []struct {
		name     string
		lon, lat float64
		res      int
	}{
		{"origin", 0, 0, 1},
		{"london", -0.1276, 51.5074, 5},
		{"equator_0", 0, 0, 2},
		{"equator_90", 90, 0, 2},
	}

	for _, tc := range testCases {
		t.Run(tc.name, func(t *testing.T) {
			cellID, err := FromPoint(geom.XY{X: tc.lon, Y: tc.lat}, tc.res)
			if err != nil {
				t.Fatalf("FromPoint error: %v", err)
			}
			cell, err := Deserialize(cellID)
			if err != nil {
				t.Fatalf("Deserialize error: %v", err)
			}
			t.Logf("CellID: %x, OriginID: %d, Segment: %d, S: %d, Res: %d",
				cellID, cell.OriginID, cell.Segment, cell.S, cell.Resolution)

			center, err := Center(cellID)
			if err != nil {
				t.Fatalf("Center error: %v", err)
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
			sph := fromLonLat(lonLat{Lon: tc.lon, Lat: tc.lat})

			minD := math.Inf(1)
			var nearestID uint8
			for i := range origins {
				o := &origins[i]
				d := haversine(sph, o.Axis)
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
	sph1 := spherical{Theta: 0, Phi: math.Pi / 2}
	sph2 := spherical{Theta: 0, Phi: 0}

	d := haversine(sph1, sph2)
	if math.Abs(d-0.5) > 0.001 {
		t.Errorf("Haversine distance wrong: got %.6f, want ~0.5", d)
	}
}

func TestIJToS(t *testing.T) {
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
		if s >= maxS {
			t.Errorf("S value %d out of range [0, %d)", s, maxS)
		}
	}
}

func TestSToAnchorAndBack(t *testing.T) {
	res := 3
	for s := uint64(0); s < 16; s++ {
		anchor := sToAnchorInternal(s, res, false, false)
		ijPt := ij{anchor.Offset.X, anchor.Offset.Y}
		sBack := ijToSInternal(ijPt.X, ijPt.Y, false, false, res)
		t.Logf("S=%d -> Anchor=(%.2f, %.2f, flips=[%d,%d]) -> IJ=(%.2f, %.2f) -> S=%d",
			s, anchor.Offset.X, anchor.Offset.Y, anchor.Flips[0], anchor.Flips[1],
			ijPt.X, ijPt.Y, sBack)
	}
}

func TestPentagonVertices(t *testing.T) {
	testCases := []string{
		"cf00000000000000",
		"cf80000000000000",
		"cf20000000000000",
		"cf08000000000000",
		"500000000000000",
	}

	for _, hex := range testCases {
		t.Run(hex, func(t *testing.T) {
			cellID, err := ParseHex(hex)
			if err != nil {
				t.Fatalf("ParseHex error: %v", err)
			}

			cell, err := Deserialize(cellID)
			if err != nil {
				t.Fatalf("Deserialize error: %v", err)
			}

			pent, err := getPentagon(cell)
			if err != nil {
				t.Fatalf("getPentagon error: %v", err)
			}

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

func TestRes0Cells(t *testing.T) {
	for res := 0; res <= 2; res++ {
		t.Run(fmt.Sprintf("res_%d", res), func(t *testing.T) {
			cells, err := Res0Cells()
			if err != nil {
				t.Fatalf("Res0Cells error: %v", err)
			}
			cellID := cells[0]
			if res > 0 {
				children, err := Children(cellID, res)
				if err != nil {
					t.Fatalf("Children error: %v", err)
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
		})
	}
}

func haversineDistance(lon1, lat1, lon2, lat2 float64) float64 {
	const R = 6371.0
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
