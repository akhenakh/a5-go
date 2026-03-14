package a5

import (
	"math"
	"testing"
)

func TestVectorDifference(t *testing.T) {
	a := cartesian{1, 0, 0}
	b := cartesian{1, 0, 0}
	if d := vectorDifference(a, b); math.Abs(d) > 1e-6 {
		t.Errorf("Expected identical vectors difference to be 0, got %f", d)
	}

	c := cartesian{0, 1, 0}
	expected := math.Sqrt(0.5)
	if d := vectorDifference(a, c); math.Abs(d-expected) > 1e-6 {
		t.Errorf("Expected perpendicular diff to be %f, got %f", expected, d)
	}
}

func TestSlerp(t *testing.T) {
	a := cartesian{1, 0, 0}
	b := cartesian{0, 1, 0}

	res := slerp(a, b, 0.5)
	expected := math.Sqrt(1.0 / 2.0)
	if math.Abs(res.X-expected) > 1e-6 || math.Abs(res.Y-expected) > 1e-6 || math.Abs(res.Z-0) > 1e-6 {
		t.Errorf("Slerp 0.5 failed: got %v", res)
	}

	res0 := slerp(a, b, 0)
	if math.Abs(res0.X-1) > 1e-6 || math.Abs(res0.Y-0) > 1e-6 || math.Abs(res0.Z-0) > 1e-6 {
		t.Errorf("Slerp 0 failed: got %v", res0)
	}

	res1 := slerp(a, b, 1)
	if math.Abs(res1.X-0) > 1e-6 || math.Abs(res1.Y-1) > 1e-6 || math.Abs(res1.Z-0) > 1e-6 {
		t.Errorf("Slerp 1 failed: got %v", res1)
	}

	resIdentical := slerp(a, a, 0.5)
	if math.Abs(resIdentical.X-1) > 1e-6 || math.Abs(resIdentical.Y-0) > 1e-6 || math.Abs(resIdentical.Z-0) > 1e-6 {
		t.Errorf("Slerp identical failed: got %v", resIdentical)
	}
}
