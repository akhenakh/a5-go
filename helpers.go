package a5

import (
	"fmt"
	"math"
	"strconv"
)

func degToRad(d float64) float64 { return d * math.Pi / 180.0 }
func radToDeg(r float64) float64 { return r * 180.0 / math.Pi }

func fromLonLat(ll LonLat) Spherical {
	theta := degToRad(ll.Lon + LONGITUDE_OFFSET)
	phi := math.Pi/2.0 - authalicForward(degToRad(ll.Lat))
	return Spherical{theta, phi}
}

func toLonLat(s Spherical) LonLat {
	lon := radToDeg(s.Theta) - LONGITUDE_OFFSET
	lat := radToDeg(authalicInverse(math.Pi/2.0 - s.Phi))
	return LonLat{lon, lat}
}

func haversine(p, axis Spherical) float64 {
	dtheta := axis.Theta - p.Theta
	dphi := axis.Phi - p.Phi
	a1 := math.Sin(dphi / 2.0)
	a2 := math.Sin(dtheta / 2.0)
	return a1*a1 + a2*a2*math.Sin(p.Phi)*math.Sin(axis.Phi)
}

func normalizeLongitudes(contour []LonLat) []LonLat {
	if len(contour) == 0 {
		return contour
	}
	var cx, cy, cz float64
	for _, pt := range contour {
		c := toCartesian(fromLonLat(pt))
		cx += c.X
		cy += c.Y
		cz += c.Z
	}
	cLen := math.Sqrt(cx*cx + cy*cy + cz*cz)
	if cLen > 0 {
		cx /= cLen
		cy /= cLen
		cz /= cLen
	}

	centSph := toSpherical(Cartesian{cx, cy, cz})
	centLL := toLonLat(centSph)
	cLon := centLL.Lon

	if centLL.Lat < -89.99 || centLL.Lat > 89.99 {
		cLon = contour[0].Lon
	}
	cLon = math.Mod(math.Mod(cLon+180.0, 360.0)+360.0, 360.0) - 180.0

	res := make([]LonLat, len(contour))
	for i, pt := range contour {
		lon := pt.Lon
		for lon-cLon > 180.0 {
			lon -= 360.0
		}
		for lon-cLon < -180.0 {
			lon += 360.0
		}
		res[i] = LonLat{lon, pt.Lat}
	}
	return res
}

// HexToU64 utility helper
func HexToU64(hex string) (uint64, error) {
	return strconv.ParseUint(hex, 16, 64)
}

// U64ToHex utility helper
func U64ToHex(val uint64) string {
	return fmt.Sprintf("%x", val)
}

func isLayoutClockwise(layout []Orientation) bool {
	// CLOCKWISE_FAN
	if layout[0] == VU && layout[1] == UW && layout[2] == VW && layout[3] == VW && layout[4] == VW {
		return true
	}
	// CLOCKWISE_STEP
	if layout[0] == WU && layout[1] == UW && layout[2] == VW && layout[3] == VU && layout[4] == UW {
		return true
	}
	return false
}

func normalizeGamma(gamma float64) float64 {
	segment := gamma / TWO_PI_OVER_5
	sCenter := math.Round(segment)
	return (segment - sCenter) * TWO_PI_OVER_5
}
