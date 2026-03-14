package a5

import (
	"math"
	"testing"
)

func TestAngleConversions(t *testing.T) {
	if math.Abs(degToRad(180)-math.Pi) > 1e-10 {
		t.Errorf("degToRad(180) failed")
	}
	if math.Abs(degToRad(90)-math.Pi/2.0) > 1e-10 {
		t.Errorf("degToRad(90) failed")
	}
	if math.Abs(radToDeg(math.Pi)-180) > 1e-10 {
		t.Errorf("radToDeg(Pi) failed")
	}
}

func TestPolarFaceConversions(t *testing.T) {
	cases := []struct {
		f face
		p polar
	}{
		{face{0, 0}, polar{0, 0}},
		{face{1, 0}, polar{1, 0}},
		{face{0, 1}, polar{1, math.Pi / 2}},
		{face{-1, 0}, polar{1, math.Pi}},
	}
	for i, tc := range cases {
		resP := toPolar(tc.f)
		if math.Abs(resP.Rho-tc.p.Rho) > 1e-10 || math.Abs(resP.Gamma-tc.p.Gamma) > 1e-10 {
			t.Errorf("Case %d: toPolar(%v) = %v, expected %v", i, tc.f, resP, tc.p)
		}
		resF := toFace(tc.p)
		if math.Abs(resF.X-tc.f.X) > 1e-10 || math.Abs(resF.Y-tc.f.Y) > 1e-10 {
			t.Errorf("Case %d: toFace(%v) = %v, expected %v", i, tc.p, resF, tc.f)
		}
	}
}

func TestSphericalCartesianConversions(t *testing.T) {
	np := toCartesian(spherical{0, 0})
	if math.Abs(np.X-0) > 1e-10 || math.Abs(np.Y-0) > 1e-10 || math.Abs(np.Z-1) > 1e-10 {
		t.Errorf("North pole failed: %v", np)
	}
	eq0 := toCartesian(spherical{0, math.Pi / 2})
	if math.Abs(eq0.X-1) > 1e-10 || math.Abs(eq0.Y-0) > 1e-10 || math.Abs(eq0.Z-0) > 1e-10 {
		t.Errorf("Equator 0 failed: %v", eq0)
	}
	orig := spherical{math.Pi / 4, math.Pi / 6}
	rt := toSpherical(toCartesian(orig))
	if math.Abs(rt.Theta-orig.Theta) > 1e-10 || math.Abs(rt.Phi-orig.Phi) > 1e-10 {
		t.Errorf("Round trip failed: got %v, expected %v", rt, orig)
	}
}

func TestNormalizeLongitudes(t *testing.T) {
	simple := []lonLat{{0, 0}, {10, 0}, {10, 10}, {0, 10}, {0, 0}}
	norm := normalizeLongitudes(simple)
	for i, v := range simple {
		if math.Abs(v.Lon-norm[i].Lon) > 1e-10 || math.Abs(v.Lat-norm[i].Lat) > 1e-10 {
			t.Errorf("Normalized simple contour mismatch at %d: expected %v, got %v", i, v, norm[i])
		}
	}

	anti := []lonLat{{179, 0}, {179.5, 0}, {-179.5, 0}, {-179, 0}}
	normAnti := normalizeLongitudes(anti)
	for i := 1; i < len(normAnti); i++ {
		diff := math.Abs(normAnti[i].Lon - normAnti[i-1].Lon)
		if diff > 180 && diff < 360 {
			t.Errorf("Unexpected longitude jump at %d: diff %f", i, diff)
		}
	}
}
