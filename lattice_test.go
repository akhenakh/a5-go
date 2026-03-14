package a5

import (
	"encoding/json"
	"os"
	"testing"
)

type latticeQuaternaryFixture struct {
	IJToQuaternary []struct {
		IJ    [2]float64 `json:"ij"`
		Flips [2]int8    `json:"flips"`
		Digit uint8      `json:"digit"`
	} `json:"IJToQuaternary"`
	QuaternaryToKJ []struct {
		Q     uint8      `json:"q"`
		Flips [2]int8    `json:"flips"`
		KJ    [2]float64 `json:"kj"`
	} `json:"quaternaryToKJ"`
	QuaternaryToFlips []struct {
		Q     uint8   `json:"q"`
		Flips [2]int8 `json:"flips"`
	} `json:"quaternaryToFlips"`
}

type shiftDigitsFixture struct {
	ShiftDigits []struct {
		DigitsBefore []uint8 `json:"digitsBefore"`
		I            int     `json:"i"`
		Flips        [2]int8 `json:"flips"`
		InvertJ      bool    `json:"invertJ"`
		PatternName  string  `json:"patternName"`
		DigitsAfter  []uint8 `json:"digitsAfter"`
	} `json:"shiftDigits"`
}

func TestIJToQuaternary(t *testing.T) {
	data, err := os.ReadFile("testdata/lattice/quaternary.json")
	if err != nil {
		t.Skipf("Missing quaternary.json: %v", err)
	}
	var fix latticeQuaternaryFixture
	if err := json.Unmarshal(data, &fix); err != nil {
		t.Fatalf("Parse error: %v", err)
	}

	for i, tc := range fix.IJToQuaternary {
		res := ijToQuaternary(tc.IJ[0], tc.IJ[1], tc.Flips)
		if res != tc.Digit {
			t.Errorf("Case %d: ijToQuaternary(%v, %v) = %d, expected %d", i, tc.IJ, tc.Flips, res, tc.Digit)
		}
	}
}

func TestQuaternaryToKJ(t *testing.T) {
	data, err := os.ReadFile("testdata/lattice/quaternary.json")
	if err != nil {
		t.Skipf("Missing quaternary.json: %v", err)
	}
	var fix latticeQuaternaryFixture
	if err := json.Unmarshal(data, &fix); err != nil {
		t.Fatalf("Parse error: %v", err)
	}

	for i, tc := range fix.QuaternaryToKJ {
		res := quaternaryToKj(tc.Q, tc.Flips)
		if res.X != tc.KJ[0] || res.Y != tc.KJ[1] {
			t.Errorf("Case %d: quaternaryToKj(%d, %v) = %v, expected %v", i, tc.Q, tc.Flips, res, tc.KJ)
		}
	}
}

func TestQuaternaryToFlips(t *testing.T) {
	data, err := os.ReadFile("testdata/lattice/quaternary.json")
	if err != nil {
		t.Skipf("Missing quaternary.json: %v", err)
	}
	var fix latticeQuaternaryFixture
	if err := json.Unmarshal(data, &fix); err != nil {
		t.Fatalf("Parse error: %v", err)
	}

	for i, tc := range fix.QuaternaryToFlips {
		res := quaternaryToFlips(tc.Q)
		if res != tc.Flips {
			t.Errorf("Case %d: quaternaryToFlips(%d) = %v, expected %v", i, tc.Q, res, tc.Flips)
		}
	}
}

func TestShiftDigits(t *testing.T) {
	data, err := os.ReadFile("testdata/lattice/shift-digits.json")
	if err != nil {
		t.Skipf("Missing shift-digits.json: %v", err)
	}
	var fix shiftDigitsFixture
	if err := json.Unmarshal(data, &fix); err != nil {
		t.Fatalf("Parse error: %v", err)
	}

	for i, tc := range fix.ShiftDigits {
		var pat *[8]int
		switch tc.PatternName {
		case "PATTERN":
			pat = &pattern
		case "PATTERN_FLIPPED":
			pat = &patternFlipped
		case "PATTERN_REVERSED":
			pat = &patternReversed
		case "PATTERN_FLIPPED_REVERSED":
			pat = &patternFlippedReversed
		default:
			t.Fatalf("Unknown pattern %s", tc.PatternName)
		}

		// Make a copy
		digits := make([]uint8, len(tc.DigitsBefore))
		copy(digits, tc.DigitsBefore)

		shiftDigits(digits, tc.I, tc.Flips, tc.InvertJ, pat)

		for j := range digits {
			if digits[j] != tc.DigitsAfter[j] {
				t.Errorf("Case %d: shiftDigits returned %v, expected %v", i, digits, tc.DigitsAfter)
				break
			}
		}
	}
}
