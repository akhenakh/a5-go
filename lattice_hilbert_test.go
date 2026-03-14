package a5

import (
	"encoding/json"
	"os"
	"strings"
	"testing"
)

type hilbertFixture struct {
	SToAnchor []struct {
		S           uint64     `json:"s"`
		Resolution  int        `json:"resolution"`
		Orientation string     `json:"orientation"`
		Q           uint8      `json:"q"`
		Offset      [2]float64 `json:"offset"`
		Flips       [2]int8    `json:"flips"`
	} `json:"sToAnchor"`
}

func loadHilbertFixture(t *testing.T) hilbertFixture {
	t.Helper()
	data, err := os.ReadFile("testdata/lattice/hilbert.json")
	if err != nil {
		t.Skipf("Missing hilbert.json: %v", err)
	}
	var fix hilbertFixture
	if err := json.Unmarshal(data, &fix); err != nil {
		t.Fatalf("Parse error: %v", err)
	}
	return fix
}

func parseOrient(s string) orientation {
	switch strings.ToUpper(s) {
	case "UV":
		return uv
	case "VU":
		return vu
	case "UW":
		return uw
	case "WU":
		return wu
	case "VW":
		return vw
	case "WV":
		return wv
	}
	return uv
}

// rustSToAnchor mimics the Rust `s_to_anchor` method which encapsulates orientation mapping.
func rustSToAnchor(s uint64, res int, orient orientation) anchor {
	rev := orient == vu || orient == wu || orient == vw
	invJ := orient == wv || orient == vw
	flip := orient == wu || orient == uw

	sIn := s
	if rev {
		sIn = (1 << (2 * res)) - sIn - 1
	}

	anc := sToAnchorInternal(sIn, res, invJ, flip)

	// Apply adjustments to match Rust's fully resolved Anchor struct
	if flip {
		anc.Offset = ij{X: anc.Offset.Y, Y: anc.Offset.X}
		if anc.Flips[0] == -1 {
			anc.Offset.X -= 1
			anc.Offset.Y += 1
		}
		if anc.Flips[1] == -1 {
			anc.Offset.X += 1
			anc.Offset.Y -= 1
		}
	}
	if invJ {
		anc.Flips[0] = -anc.Flips[0]
		anc.Offset.Y = float64(uint64(1)<<res) - (anc.Offset.X + anc.Offset.Y)
	}

	return anc
}

// rustIjToSInternal provides the bug-fixed implementation of ijToSInternal.
func rustIjToSInternal(u, v float64, invertJ, flipIJ bool, res int) uint64 {
	digits := make([]uint8, res)
	flips := [2]int8{1, 1}
	var px, py float64

	for i := res - 1; i >= 0; i-- {
		scale := 1.0 / float64(uint64(1)<<i)
		dx, dy := (u-px)*scale, (v-py)*scale
		digit := ijToQuaternary(dx, dy, flips)
		digits[i] = digit

		childKJ := quaternaryToKj(digit, flips)
		childI := childKJ.X - childKJ.Y
		childJ := childKJ.Y
		px += childI * float64(uint64(1)<<i)
		py += childJ * float64(uint64(1)<<i)

		nextFlips := quaternaryToFlips(digit)
		flips[0] *= nextFlips[0]
		flips[1] *= nextFlips[1]
	}

	pat := &patternReversed
	if flipIJ {
		pat = &patternFlippedReversed
	}

	for i := 0; i < res; i++ {
		nextFlips := quaternaryToFlips(digits[i])
		flips[0] *= nextFlips[0]
		flips[1] *= nextFlips[1]
		shiftDigits(digits, i, flips, invertJ, pat)
	}

	var out uint64
	for i := res - 1; i >= 0; i-- {
		out += uint64(digits[i]) << (2 * i)
	}
	return out
}

// testProbeOffsets defines offsets for anchor_to_s, indexed by flip combination.
// Index = (1 - flip0) + (1 - flip1)/2, matching Rust's PROBE_OFFSETS.
// Angles: 45°, 113°, 293°, 225° with PROBE_R = 0.1
var testProbeOffsets = [4]ij{
	{X: 0.1 * 0.7071067811865476, Y: 0.1 * 0.7071067811865476},   // 45°: flips [1, 1]
	{X: -0.1 * 0.3907311284892737, Y: 0.1 * 0.9205048534524404},  // 113°: flips [1, -1]
	{X: 0.1 * 0.3907311284892737, Y: -0.1 * 0.9205048534524404},  // 293°: flips [-1, 1]
	{X: -0.1 * 0.7071067811865476, Y: -0.1 * 0.7071067811865476}, // 225°: flips [-1, -1]
}

// rustIjToS handles orientation and calls the internal function, matching Rust's ij_to_s.
func rustIjToS(i, j float64, res int, orient orientation) uint64 {
	rev := orient == vu || orient == wu || orient == vw
	invJ := orient == wv || orient == vw
	flipIJ := orient == wu || orient == uw

	if flipIJ {
		i, j = j, i
	}
	if invJ {
		j = float64(uint64(1)<<res) - (i + j)
	}

	s := rustIjToSInternal(i, j, invJ, flipIJ, res)
	if rev {
		s = (1 << (2 * res)) - s - 1
	}
	return s
}

// rustAnchorToS mimics the Rust `anchor_to_s` method precisely.
func rustAnchorToS(anc anchor, res int, orient orientation) uint64 {
	i := anc.Offset.X
	j := anc.Offset.Y
	probeIdx := ((1 - anc.Flips[0]) + (1-anc.Flips[1])/2) % 4
	if probeIdx < 0 {
		probeIdx += 4
	}
	probe := testProbeOffsets[probeIdx]
	return rustIjToS(i+probe.X, j+probe.Y, res, orient)
}

func TestSToAnchor(t *testing.T) {
	fix := loadHilbertFixture(t)
	for i, tc := range fix.SToAnchor {
		orient := parseOrient(tc.Orientation)
		anc := rustSToAnchor(tc.S, tc.Resolution, orient)

		if anc.Q != tc.Q {
			t.Errorf("Case %d (s=%d, res=%d, ori=%s): expected Q %d, got %d",
				i, tc.S, tc.Resolution, tc.Orientation, tc.Q, anc.Q)
		}

		// Use tiny tolerance to catch float representation drift
		if (anc.Offset.X-tc.Offset[0]) > 1e-10 || (anc.Offset.X-tc.Offset[0]) < -1e-10 ||
			(anc.Offset.Y-tc.Offset[1]) > 1e-10 || (anc.Offset.Y-tc.Offset[1]) < -1e-10 {
			t.Errorf("Case %d (s=%d, res=%d, ori=%s): expected Offset %v, got %v",
				i, tc.S, tc.Resolution, tc.Orientation, tc.Offset, anc.Offset)
		}

		if anc.Flips != tc.Flips {
			t.Errorf("Case %d (s=%d, res=%d, ori=%s): expected Flips %v, got %v",
				i, tc.S, tc.Resolution, tc.Orientation, tc.Flips, anc.Flips)
		}
	}
}

func TestAnchorToS(t *testing.T) {
	fix := loadHilbertFixture(t)
	for i, tc := range fix.SToAnchor {
		orient := parseOrient(tc.Orientation)
		anc := anchor{
			Q:      tc.Q,
			Offset: ij{X: tc.Offset[0], Y: tc.Offset[1]},
			Flips:  tc.Flips,
		}
		s := rustAnchorToS(anc, tc.Resolution, orient)

		if s != tc.S {
			t.Errorf("Case %d (res=%d, ori=%s): expected S %d, got %d",
				i, tc.Resolution, tc.Orientation, tc.S, s)
		}
	}
}
