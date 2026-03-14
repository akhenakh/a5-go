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
		sph := Spherical{Theta: tc.Input[0], Phi: tc.Input[1]}
		face, err := dodecahedronForward(sph, originID)
		if err != nil {
			t.Errorf("Case %d: dodecahedronForward error: %v", i, err)
			continue
		}

		dx := face.X - tc.Expected[0]
		dy := face.Y - tc.Expected[1]
		tol := 1e-10
		if dx < 0 {
			dx = -dx
		}
		if dy < 0 {
			dy = -dy
		}
		if dx > tol || dy > tol {
			t.Errorf("Case %d: Input (%.6f, %.6f), Expected (%.10f, %.10f), Got (%.10f, %.10f), Diff (%.2e, %.2e)",
				i, tc.Input[0], tc.Input[1], tc.Expected[0], tc.Expected[1], face.X, face.Y, dx, dy)
		} else {
			t.Logf("Case %d: Input (%.6f, %.6f) -> Face (%.10f, %.10f) OK", i, tc.Input[0], tc.Input[1], face.X, face.Y)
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
		face := Face{X: tc.Input[0], Y: tc.Input[1]}
		sph, err := dodecahedronInverse(face, originID)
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
	// Test case from Rust fixtures
	theta := -0.7694219064959509
	phi := 0.10458083898561728
	expectedX := 0.08828120031908177
	expectedY := -0.08436125015203892

	sph := Spherical{Theta: theta, Phi: phi}
	originID := uint8(0)
	o := globalOrigins[originID]

	t.Logf("Step-by-step dodecahedronForward debug:")
	t.Logf("Input spherical: theta=%.10f, phi=%.10f", sph.Theta, sph.Phi)
	t.Logf("Origin: ID=%d, Axis=(%.6f, %.6f), Angle=%.6f", o.ID, o.Axis.Theta, o.Axis.Phi, o.Angle)
	t.Logf("Origin Quat: [%.10f, %.10f, %.10f, %.10f]", o.Quat[0], o.Quat[1], o.Quat[2], o.Quat[3])
	t.Logf("Origin InvQuat: [%.10f, %.10f, %.10f, %.10f]", o.InverseQuat[0], o.InverseQuat[1], o.InverseQuat[2], o.InverseQuat[3])

	// Step 1: toCartesian
	unproj := toCartesian(sph)
	t.Logf("Step 1 - toCartesian: (%.10f, %.10f, %.10f)", unproj.X, unproj.Y, unproj.Z)

	// Step 2: transformQuat with inverse quaternion
	out := transformQuat(unproj, o.InverseQuat)
	t.Logf("Step 2 - transformQuat(inverse): (%.10f, %.10f, %.10f)", out.X, out.Y, out.Z)

	// Step 3: toSpherical
	projSph := toSpherical(out)
	t.Logf("Step 3 - toSpherical: theta=%.10f, phi=%.10f", projSph.Theta, projSph.Phi)

	// Step 4: gnomonic forward (polar)
	polar := Polar{Rho: math.Tan(projSph.Phi), Gamma: projSph.Theta}
	t.Logf("Step 4 - gnomonic forward: rho=%.10f, gamma=%.10f", polar.Rho, polar.Gamma)

	// Step 5: rotate polar by subtracting origin angle
	rotPolar := Polar{Rho: polar.Rho, Gamma: polar.Gamma - o.Angle}
	t.Logf("Step 5 - rotated polar: rho=%.10f, gamma=%.10f", rotPolar.Rho, rotPolar.Gamma)

	// Step 6: get face triangle index
	idx := int(math.Floor(rotPolar.Gamma/PI_OVER_5)) + 10
	fti := idx % 10
	t.Logf("Step 6 - face triangle index: idx=%d, fti=%d", idx, fti)

	// Step 7: normalize gamma
	beta := normalizeGamma(rotPolar.Gamma)
	t.Logf("Step 7 - normalized gamma (beta): %.10f", beta)

	// Step 8: check reflection
	d := toFace(Polar{rotPolar.Rho, beta}).X
	reflected := d > DISTANCE_TO_EDGE
	t.Logf("Step 8 - toFace.X=%.10f, reflected=%v, DISTANCE_TO_EDGE=%.10f", d, reflected, DISTANCE_TO_EDGE)

	// Step 9: get indices for triangles
	ftIdx := fti
	if reflected {
		ftIdx += 10
	}
	stIdx := int(originID)*10 + fti
	if reflected {
		stIdx += 120
	}
	t.Logf("Step 9 - ftIdx=%d, stIdx=%d", ftIdx, stIdx)

	// Step 10: get triangles
	ft := globalFaceTriangles[ftIdx]
	st := globalSphericalTriangles[stIdx]
	t.Logf("Step 10 - FaceTriangle: A=(%.10f, %.10f), B=(%.10f, %.10f), C=(%.10f, %.10f)",
		ft.A.X, ft.A.Y, ft.B.X, ft.B.Y, ft.C.X, ft.C.Y)
	t.Logf("Step 10 - SphericalTriangle: A=(%.10f, %.10f, %.10f), B=(%.10f, %.10f, %.10f), C=(%.10f, %.10f, %.10f)",
		st.A.X, st.A.Y, st.A.Z, st.B.X, st.B.Y, st.B.Z, st.C.X, st.C.Y, st.C.Z)

	// Step 11: polyhedralForward
	face := polyhedralForward(unproj, st, ft)
	t.Logf("Step 11 - polyhedralForward result: (%.10f, %.10f)", face.X, face.Y)
	t.Logf("Expected: (%.10f, %.10f)", expectedX, expectedY)

	// Now test the full function
	faceFull, err := dodecahedronForward(sph, originID)
	if err != nil {
		t.Fatalf("dodecahedronForward error: %v", err)
	}
	t.Logf("Full dodecahedronForward result: (%.10f, %.10f)", faceFull.X, faceFull.Y)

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
	t.Logf("Testing round trip with origin ID: %d", originID)

	for i, tc := range testData.Forward[:20] {
		sph := Spherical{Theta: tc.Input[0], Phi: tc.Input[1]}
		face, err := dodecahedronForward(sph, originID)
		if err != nil {
			t.Errorf("Case %d: forward error: %v", i, err)
			continue
		}

		sphBack, err := dodecahedronInverse(face, originID)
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
				i, sph.Theta, sph.Phi, face.X, face.Y, sphBack.Theta, sphBack.Phi, dt, dp)
		}
	}
}
