package a5

import (
	"encoding/json"
	"math"
	"os"
	"testing"
)

type polyhedralFixture struct {
	Forward []struct {
		Input    [3]float64 `json:"input"`
		Expected [2]float64 `json:"expected"`
	} `json:"forward"`
	Inverse []struct {
		Input    [2]float64 `json:"input"`
		Expected [3]float64 `json:"expected"`
	} `json:"inverse"`
	Static struct {
		TestSphericalTriangle [3][3]float64 `json:"TEST_SPHERICAL_TRIANGLE"`
		TestFaceTriangle      [3][2]float64 `json:"TEST_FACE_TRIANGLE"`
	} `json:"static"`
}

func loadPolyhedralFixture(t *testing.T) polyhedralFixture {
	t.Helper()
	data, err := os.ReadFile("testdata/polyhedral.json")
	if err != nil {
		t.Skipf("Missing polyhedral.json: %v", err)
	}
	var fix polyhedralFixture
	if err := json.Unmarshal(data, &fix); err != nil {
		t.Fatalf("Parse error: %v", err)
	}
	return fix
}

func TestPolyhedralForward(t *testing.T) {
	fix := loadPolyhedralFixture(t)
	st := sphericalTriangle{
		cartesian{fix.Static.TestSphericalTriangle[0][0], fix.Static.TestSphericalTriangle[0][1], fix.Static.TestSphericalTriangle[0][2]},
		cartesian{fix.Static.TestSphericalTriangle[1][0], fix.Static.TestSphericalTriangle[1][1], fix.Static.TestSphericalTriangle[1][2]},
		cartesian{fix.Static.TestSphericalTriangle[2][0], fix.Static.TestSphericalTriangle[2][1], fix.Static.TestSphericalTriangle[2][2]},
	}
	ft := faceTriangle{
		face{fix.Static.TestFaceTriangle[0][0], fix.Static.TestFaceTriangle[0][1]},
		face{fix.Static.TestFaceTriangle[1][0], fix.Static.TestFaceTriangle[1][1]},
		face{fix.Static.TestFaceTriangle[2][0], fix.Static.TestFaceTriangle[2][1]},
	}

	for i, tc := range fix.Forward {
		c := cartesian{tc.Input[0], tc.Input[1], tc.Input[2]}
		res := polyhedralForward(c, st, ft)
		if math.Abs(res.X-tc.Expected[0]) > 1e-10 || math.Abs(res.Y-tc.Expected[1]) > 1e-10 {
			t.Errorf("Forward case %d failed. Got %v, expected %v", i, res, tc.Expected)
		}
	}
}

func TestPolyhedralInverse(t *testing.T) {
	fix := loadPolyhedralFixture(t)
	st := sphericalTriangle{
		cartesian{fix.Static.TestSphericalTriangle[0][0], fix.Static.TestSphericalTriangle[0][1], fix.Static.TestSphericalTriangle[0][2]},
		cartesian{fix.Static.TestSphericalTriangle[1][0], fix.Static.TestSphericalTriangle[1][1], fix.Static.TestSphericalTriangle[1][2]},
		cartesian{fix.Static.TestSphericalTriangle[2][0], fix.Static.TestSphericalTriangle[2][1], fix.Static.TestSphericalTriangle[2][2]},
	}
	ft := faceTriangle{
		face{fix.Static.TestFaceTriangle[0][0], fix.Static.TestFaceTriangle[0][1]},
		face{fix.Static.TestFaceTriangle[1][0], fix.Static.TestFaceTriangle[1][1]},
		face{fix.Static.TestFaceTriangle[2][0], fix.Static.TestFaceTriangle[2][1]},
	}

	for i, tc := range fix.Inverse {
		f := face{tc.Input[0], tc.Input[1]}
		res := polyhedralInverse(f, ft, st)
		if math.Abs(res.X-tc.Expected[0]) > 1e-10 || math.Abs(res.Y-tc.Expected[1]) > 1e-10 || math.Abs(res.Z-tc.Expected[2]) > 1e-10 {
			t.Errorf("Inverse case %d failed. Got %v, expected %v", i, res, tc.Expected)
		}
	}
}
