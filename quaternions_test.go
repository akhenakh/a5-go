package a5

import (
	"math"
	"testing"
)

func TestQuaternionsCount(t *testing.T) {
	if len(origins) != 12 {
		t.Errorf("Expected 12 origins/quaternions, got %d", len(origins))
	}
}

func TestQuaternionsNormalized(t *testing.T) {
	for i, o := range origins {
		q := o.Quat
		mag := math.Sqrt(q[0]*q[0] + q[1]*q[1] + q[2]*q[2] + q[3]*q[3])
		if math.Abs(mag-1.0) > 1e-10 {
			t.Errorf("Origin %d quaternion not normalized: %f", i, mag)
		}
	}
}

func TestOriginsQuaternionRings(t *testing.T) {
	// Calculate expected w-component for the first and second rings
	cosAlpha := math.Sqrt((1.0 + math.Sqrt(0.2)) / 2.0)
	sinAlpha := math.Sqrt((1.0 - math.Sqrt(0.2)) / 2.0)

	northPoles := 0
	southPoles := 0
	upperRing := 0
	lowerRing := 0

	// The Go implementation remaps the indices for rendering/layout purposes,
	// so instead of checking ranges 1..5 and 6..10, we verify the distributions globally.
	for i, o := range origins {
		q := o.Quat

		// Check North Pole
		if math.Abs(q[0]) < 1e-10 && math.Abs(q[1]) < 1e-10 && math.Abs(q[2]) < 1e-10 && math.Abs(q[3]-1.0) < 1e-10 {
			northPoles++
			continue
		}
		// Check South Pole
		if math.Abs(q[0]) < 1e-10 && math.Abs(q[1]+1.0) < 1e-10 && math.Abs(q[2]) < 1e-10 && math.Abs(q[3]) < 1e-10 {
			southPoles++
			continue
		}

		if math.Abs(q[2]) > 1e-15 {
			t.Errorf("Ring origin %d quaternion should have 0 for z-component, got %f", i, q[2])
		}

		if math.Abs(math.Abs(q[3])-cosAlpha) < 1e-10 {
			upperRing++
		} else if math.Abs(math.Abs(q[3])-sinAlpha) < 1e-10 {
			lowerRing++
		} else {
			t.Errorf("Ring origin %d quaternion has unexpected w-component %f", i, q[3])
		}
	}

	if northPoles != 1 {
		t.Errorf("Expected 1 North Pole origin, got %d", northPoles)
	}
	if southPoles != 1 {
		t.Errorf("Expected 1 South Pole origin, got %d", southPoles)
	}
	if upperRing != 5 {
		t.Errorf("Expected 5 Upper Ring origins, got %d", upperRing)
	}
	if lowerRing != 5 {
		t.Errorf("Expected 5 Lower Ring origins, got %d", lowerRing)
	}
}

func TestQuaternionConjugatesReverseRotations(t *testing.T) {
	testVector := cartesian{1.0, 0.0, 0.0}

	for _, o := range origins {
		// Verify InverseQuat acts as conjugate / inverse
		rotated := transformQuat(testVector, o.Quat)
		backRotated := transformQuat(rotated, o.InverseQuat)

		dist := math.Sqrt(
			math.Pow(testVector.X-backRotated.X, 2) +
				math.Pow(testVector.Y-backRotated.Y, 2) +
				math.Pow(testVector.Z-backRotated.Z, 2))

		if dist > 1e-10 {
			t.Errorf("Quaternion inverse rotation failed for origin %d", o.ID)
		}
	}
}
