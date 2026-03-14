package a5

import (
	"fmt"
	"math"
	"strconv"
)

func degToRad(d float64) float64 { return d * math.Pi / 180.0 }
func radToDeg(r float64) float64 { return r * 180.0 / math.Pi }

func fromLonLat(ll lonLat) spherical {
	theta := degToRad(ll.Lon + LongitudeOffset)
	phi := math.Pi/2.0 - authalicForward(degToRad(ll.Lat))
	return spherical{theta, phi}
}

func toLonLat(s spherical) lonLat {
	lon := radToDeg(s.Theta) - LongitudeOffset
	lat := radToDeg(authalicInverse(math.Pi/2.0 - s.Phi))
	return lonLat{lon, lat}
}

func haversine(p, axis spherical) float64 {
	dtheta := axis.Theta - p.Theta
	dphi := axis.Phi - p.Phi
	a1 := math.Sin(dphi / 2.0)
	a2 := math.Sin(dtheta / 2.0)
	return a1*a1 + a2*a2*math.Sin(p.Phi)*math.Sin(axis.Phi)
}

func normalizeLongitudes(contour []lonLat) []lonLat {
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

	centSph := toSpherical(cartesian{cx, cy, cz})
	centLL := toLonLat(centSph)
	cLon := centLL.Lon

	if centLL.Lat < -89.99 || centLL.Lat > 89.99 {
		cLon = contour[0].Lon
	}
	cLon = math.Mod(math.Mod(cLon+180.0, 360.0)+360.0, 360.0) - 180.0

	res := make([]lonLat, len(contour))
	for i, pt := range contour {
		lon := pt.Lon
		for lon-cLon > 180.0 {
			lon -= 360.0
		}
		for lon-cLon < -180.0 {
			lon += 360.0
		}
		res[i] = lonLat{lon, pt.Lat}
	}
	return res
}

// ParseHex utility helper formats a hex string to a uint64
func ParseHex(hexStr string) (uint64, error) {
	return strconv.ParseUint(hexStr, 16, 64)
}

// FormatHex utility helper formats a uint64 cell ID into hex
func FormatHex(val uint64) string {
	return fmt.Sprintf("%x", val)
}

func isLayoutClockwise(layout []orientation) bool {
	if layout[0] == vu && layout[1] == uw && layout[2] == vw && layout[3] == vw && layout[4] == vw {
		return true
	}
	if layout[0] == wu && layout[1] == uw && layout[2] == vw && layout[3] == vu && layout[4] == uw {
		return true
	}
	return false
}

func normalizeGamma(gamma float64) float64 {
	segment := gamma / twoPiOver5
	sCenter := math.Round(segment)
	return (segment - sCenter) * twoPiOver5
}
