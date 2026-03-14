package a5

import (
	"encoding/json"
	"math"
	"os"
	"testing"
)

func TestDodecahedronForwardFromRust(t *testing.T) {
	data, err := os.ReadFile("testdata/dodecahedron-test-data.json")
	if err != nil {
		t.Skipf("Failed to read test data: %v", err)
	}

	var testData struct {
		Static struct {
			OriginID uint8 `json:"ORIGIN_ID"`
		} `json:"static"`
		Forward []struct {
			Input    [2]float64 `json:"input"`
			Expected [2]float64 `json:"expected"`
		} `json:"forward"`
	}
	if err := json.Unmarshal(data, &testData); err != nil {
		t.Fatalf("Failed to parse test data: %v", err)
	}

	originID := testData.Static.OriginID
	t.Logf("Testing with origin ID: %d", originID)

	for i, tc := range testData.Forward[:10] {
		sph := spherical{Theta: tc.Input[0], Phi: tc.Input[1]}
		f, err := dodecahedronForward(sph, originID)
		if err != nil {
			t.Errorf("Case %d: dodecahedronForward error: %v", i, err)
			continue
		}

		dx := f.X - tc.Expected[0]
		dy := f.Y - tc.Expected[1]
		tol := 1e-10
		if dx < 0 {
			dx = -dx
		}
		if dy < 0 {
			dy = -dy
		}
		if dx > tol || dy > tol {
			t.Errorf("Case %d: Input (%.6f, %.6f), Expected (%.10f, %.10f), Got (%.10f, %.10f), Diff (%.2e, %.2e)",
				i, tc.Input[0], tc.Input[1], tc.Expected[0], tc.Expected[1], f.X, f.Y, dx, dy)
		} else {
			t.Logf("Case %d: Input (%.6f, %.6f) -> Face (%.10f, %.10f) OK", i, tc.Input[0], tc.Input[1], f.X, f.Y)
		}
	}
}

func TestDodecahedronInverseFromRust(t *testing.T) {
	data, err := os.ReadFile("testdata/dodecahedron-test-data.json")
	if err != nil {
		t.Skipf("Failed to read test data: %v", err)
	}

	var testData struct {
		Static struct {
			OriginID uint8 `json:"ORIGIN_ID"`
		} `json:"static"`
		Inverse []struct {
			Input    [2]float64 `json:"input"`
			Expected [2]float64 `json:"expected"`
		} `json:"inverse"`
	}
	if err := json.Unmarshal(data, &testData); err != nil {
		t.Fatalf("Failed to parse test data: %v", err)
	}

	originID := testData.Static.OriginID
	t.Logf("Testing with origin ID: %d", originID)

	for i, tc := range testData.Inverse[:10] {
		f := face{X: tc.Input[0], Y: tc.Input[1]}
		sph, err := dodecahedronInverse(f, originID)
		if err != nil {
			t.Errorf("Case %d: dodecahedronInverse error: %v", i, err)
			continue
		}

		dt := sph.Theta - tc.Expected[0]
		dp := sph.Phi - tc.Expected[1]
		tol := 1e-10
		if dt < 0 {
			dt = -dt
		}
		if dp < 0 {
			dp = -dp
		}
		if dt > tol || dp > tol {
			t.Errorf("Case %d: Input (%.10f, %.10f), Expected (%.10f, %.10f), Got (%.10f, %.10f), Diff (%.2e, %.2e)",
				i, tc.Input[0], tc.Input[1], tc.Expected[0], tc.Expected[1], sph.Theta, sph.Phi, dt, dp)
		} else {
			t.Logf("Case %d: Input (%.10f, %.10f) -> Spherical (%.10f, %.10f) OK", i, tc.Input[0], tc.Input[1], sph.Theta, sph.Phi)
		}
	}
}

func TestDodecahedronForwardDebug(t *testing.T) {
	theta := -0.7694219064959509
	phi := 0.10458083898561728
	expectedX := 0.08828120031908177
	expectedY := -0.08436125015203892

	sph := spherical{Theta: theta, Phi: phi}
	originID := uint8(0)
	o := origins[originID]

	t.Logf("Step-by-step dodecahedronForward debug:")
	t.Logf("Input spherical: theta=%.10f, phi=%.10f", sph.Theta, sph.Phi)
	t.Logf("Origin: ID=%d, Axis=(%.6f, %.6f), Angle=%.6f", o.ID, o.Axis.Theta, o.Axis.Phi, o.Angle)
	t.Logf("Origin Quat: [%.10f, %.10f, %.10f, %.10f]", o.Quat[0], o.Quat[1], o.Quat[2], o.Quat[3])
	t.Logf("Origin InvQuat: [%.10f, %.10f, %.10f, %.10f]", o.InverseQuat[0], o.InverseQuat[1], o.InverseQuat[2], o.InverseQuat[3])

	unproj := toCartesian(sph)
	out := transformQuat(unproj, o.InverseQuat)
	projSph := toSpherical(out)

	polarPt := polar{Rho: math.Tan(projSph.Phi), Gamma: projSph.Theta}
	rotPolar := polar{Rho: polarPt.Rho, Gamma: polarPt.Gamma - o.Angle}

	idx := int(math.Floor(rotPolar.Gamma/piOver5)) + 10
	fti := idx % 10

	beta := normalizeGamma(rotPolar.Gamma)
	d := toFace(polar{rotPolar.Rho, beta}).X
	reflected := d > DistanceToEdge

	ftIdx := fti
	if reflected {
		ftIdx += 10
	}
	stIdx := int(originID)*10 + fti
	if reflected {
		stIdx += 120
	}

	ft := faceTriangles[ftIdx]
	st := sphericalTriangles[stIdx]
	f := polyhedralForward(unproj, st, ft)
	t.Logf("Step 11 - polyhedralForward result: (%.10f, %.10f)", f.X, f.Y)

	faceFull, err := dodecahedronForward(sph, originID)
	if err != nil {
		t.Fatalf("dodecahedronForward error: %v", err)
	}

	dx := faceFull.X - expectedX
	dy := faceFull.Y - expectedY
	if dx < 0 {
		dx = -dx
	}
	if dy < 0 {
		dy = -dy
	}
	if dx > 1e-10 || dy > 1e-10 {
		t.Errorf("DIFFERENCE: dx=%.2e, dy=%.2e", dx, dy)
	}
}

func TestDodecahedronRoundTripFromRust(t *testing.T) {
	data, err := os.ReadFile("testdata/dodecahedron-test-data.json")
	if err != nil {
		t.Skipf("Failed to read test data: %v", err)
	}

	var testData struct {
		Static struct {
			OriginID uint8 `json:"ORIGIN_ID"`
		} `json:"static"`
		Forward []struct {
			Input    [2]float64 `json:"input"`
			Expected [2]float64 `json:"expected"`
		} `json:"forward"`
	}
	if err := json.Unmarshal(data, &testData); err != nil {
		t.Fatalf("Failed to parse test data: %v", err)
	}

	originID := testData.Static.OriginID

	for i, tc := range testData.Forward[:20] {
		sph := spherical{Theta: tc.Input[0], Phi: tc.Input[1]}
		f, err := dodecahedronForward(sph, originID)
		if err != nil {
			t.Errorf("Case %d: forward error: %v", i, err)
			continue
		}

		sphBack, err := dodecahedronInverse(f, originID)
		if err != nil {
			t.Errorf("Case %d: inverse error: %v", i, err)
			continue
		}

		dt := sphBack.Theta - sph.Theta
		dp := sphBack.Phi - sph.Phi
		tol := 1e-10
		if dt < 0 {
			dt = -dt
		}
		if dp < 0 {
			dp = -dp
		}
		if dt > tol || dp > tol {
			t.Errorf("Case %d: Round trip failed. Input (%.6f, %.6f) -> Face (%.10f, %.10f) -> (%.10f, %.10f), Diff (%.2e, %.2e)",
				i, sph.Theta, sph.Phi, f.X, f.Y, sphBack.Theta, sphBack.Phi, dt, dp)
		}
	}
}
