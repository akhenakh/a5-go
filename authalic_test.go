package a5

import (
	"encoding/json"
	"math"
	"os"
	"testing"
)

type authalicFixture struct {
	Forward []struct {
		Input    float64 `json:"input"`
		Expected float64 `json:"expected"`
	} `json:"forward"`
	Inverse []struct {
		Input    float64 `json:"input"`
		Expected float64 `json:"expected"`
	} `json:"inverse"`
}

func loadAuthalicFixture(t *testing.T) authalicFixture {
	t.Helper()
	data, err := os.ReadFile("testdata/authalic.json")
	if err != nil {
		t.Skipf("Skipping test, missing fixture: %v", err)
	}
	var fix authalicFixture
	if err := json.Unmarshal(data, &fix); err != nil {
		t.Fatalf("Failed to parse fixture: %v", err)
	}
	return fix
}

func TestAuthalicForward(t *testing.T) {
	fix := loadAuthalicFixture(t)
	for i, tc := range fix.Forward {
		res := authalicForward(tc.Input)
		if math.Abs(res-tc.Expected) > 1e-10 {
			t.Errorf("Forward case %d failed: expected %f, got %f", i, tc.Expected, res)
		}
	}
}

func TestAuthalicInverse(t *testing.T) {
	fix := loadAuthalicFixture(t)
	for i, tc := range fix.Inverse {
		res := authalicInverse(tc.Input)
		if math.Abs(res-tc.Expected) > 1e-10 {
			t.Errorf("Inverse case %d failed: expected %f, got %f", i, tc.Expected, res)
		}
	}
}

func TestAuthalicRoundTrip(t *testing.T) {
	fix := loadAuthalicFixture(t)
	for _, tc := range fix.Forward {
		res := authalicInverse(authalicForward(tc.Input))
		if math.Abs(res-tc.Input) > 1e-15 {
			t.Errorf("RoundTrip Forward(%f): got %f", tc.Input, res)
		}
	}
	for _, tc := range fix.Inverse {
		res := authalicForward(authalicInverse(tc.Input))
		if math.Abs(res-tc.Input) > 1e-15 {
			t.Errorf("RoundTrip Inverse(%f): got %f", tc.Input, res)
		}
	}
}
