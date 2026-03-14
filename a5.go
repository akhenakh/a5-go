// Package a5 implements the A5 Discrete Global Grid System (DGGS).
// It maps the globe using an Icosahedral/Dodecahedral projection onto a nested pentagonal grid.
package a5

import (
	"fmt"
	"math"
	"sort"
	"strconv"

	"github.com/peterstace/simplefeatures/geom"
)

const (
	Phi                 = 1.618033988749895  // (1 + sqrt(5)) / 2
	DistanceToEdge      = 0.6180339887498949 // φ - 1
	DistanceToVertex    = 0.7639320225002102 // 2 * (2 - φ)
	AuthalicRadiusEarth = 6371007.2
	AuthalicAreaEarth   = 510065624779439.1
	LongitudeOffset     = 93.0

	FirstHilbertResolution = 2
	MaxResolution          = 30
	HilbertStartBit        = 58

	WorldCell   Cell = 0
	InvalidCell Cell = math.MaxUint64
)

const (
	twoPi            = math.Pi * 2.0
	twoPiOver5       = math.Pi * 2.0 / 5.0
	piOver5          = math.Pi / 5.0
	piOver10         = math.Pi / 10.0
	dihedralAngle    = 2.0344439357957027 // 2 * atan(φ)
	interhedralAngle = 1.1071487177940904 // π - dihedralAngle
)

// Cell is an Index that identifies a single cell at a resolution.
type Cell uint64

// cellData represents the destructured payload for a Cell.
type cellData struct {
	OriginID   uint8
	Segment    int
	S          uint64
	Resolution int
}

type lonLat struct{ Lon, Lat float64 }
type spherical struct{ Theta, Phi float64 }
type cartesian struct{ X, Y, Z float64 }
type polar struct{ Rho, Gamma float64 }
type face struct{ X, Y float64 }

type ij struct{ X, Y float64 }
type kj struct{ X, Y float64 }

type faceTriangle struct{ A, B, C face }
type sphericalTriangle struct{ A, B, C cartesian }

type orientation int

const (
	uv orientation = iota
	vu
	uw
	wu
	vw
	wv
)

type anchor struct {
	Q      uint8
	Offset ij
	Flips  [2]int8
}

type pentagonShape struct {
	Vertices []face
}

type origin struct {
	ID            uint8
	Axis          spherical
	Quat          [4]float64
	InverseQuat   [4]float64
	Angle         float64
	Orientation   []orientation
	FirstQuintant int
}

// Global State & Precomputations
var (
	origins            [12]origin
	crs                []cartesian
	faceTriangles      [30]faceTriangle
	sphericalTriangles [240]sphericalTriangle
	cellRadii          [31]float64

	pentagonVertices []face
	triangleVertices []face
	basisMat         [4]float64
	basisInverseMat  [4]float64

	pattern                = [8]int{0, 1, 3, 4, 5, 6, 7, 2}
	patternFlipped         = [8]int{0, 1, 2, 7, 3, 4, 5, 6}
	patternReversed        [8]int
	patternFlippedReversed [8]int

	probeOffsets [4][2]float64
)

func init() {
	initPatterns()
	initPentagonConstants()
	initOrigins()
	initCRS()
	initDodecahedronCaches()
	initCap()
}

func initPatterns() {
	for i, val := range pattern {
		patternReversed[val] = i
	}
	for i, val := range patternFlipped {
		patternFlippedReversed[val] = i
	}
	angles := []float64{45.0, 113.0, 293.0, 225.0}
	for i, a := range angles {
		rad := a * math.Pi / 180.0
		probeOffsets[i] = [2]float64{0.1 * math.Cos(rad), 0.1 * math.Sin(rad)}
	}
}

func initPentagonConstants() {
	cLength := math.Sqrt(0.7885966681787006*0.7885966681787006 + 1.6149108024237764*1.6149108024237764)
	edgeMidpointD := 2.0 * cLength * math.Cos(piOver5)
	basisRot := piOver5 - math.Atan2(1.6149108024237764, 0.7885966681787006)
	scale := 2.0 * DistanceToEdge / edgeMidpointD

	rawVerts := []face{
		{0.0, 0.0},
		{0.0, 1.0},
		{0.7885966681787006, 1.6149108024237764},
		{1.6171013659387945, 1.054928690397459},
		{math.Cos(piOver10), math.Sin(piOver10)},
	}
	pentagonVertices = make([]face, 5)
	for i, v := range rawVerts {
		sx, sy := v.X*scale, v.Y*scale
		pentagonVertices[i] = face{
			X: sx*math.Cos(basisRot) - sy*math.Sin(basisRot),
			Y: sx*math.Sin(basisRot) + sy*math.Cos(basisRot),
		}
	}

	c := pentagonVertices[2]
	bisectorAngle := math.Atan2(c.Y, c.X) - piOver5
	l := DistanceToEdge / math.Cos(piOver5)
	vAng, wAng := bisectorAngle+piOver5, bisectorAngle-piOver5

	u := face{0, 0}
	v := face{l * math.Cos(vAng), l * math.Sin(vAng)}
	w := face{l * math.Cos(wAng), l * math.Sin(wAng)}
	triangleVertices = []face{u, v, w}

	basisMat = [4]float64{v.X, w.X, v.Y, w.Y}
	det := v.X*w.Y - w.X*v.Y
	invDet := 1.0 / det
	basisInverseMat = [4]float64{w.Y * invDet, -w.X * invDet, -v.Y * invDet, v.X * invDet}
}

func initOrigins() {
	quaternions := [12][4]float64{
		{0.0, 0.0, 0.0, 1.0},
		{0.0, 0.5257311121191336, 0.0, 0.8506508083520399},
		{-0.5, 0.16245984811645314, 0.0, 0.8506508083520399},
		{-0.30901699437494745, -0.42532540417602, 0.0, 0.8506508083520399},
		{0.30901699437494745, -0.42532540417602, 0.0, 0.8506508083520399},
		{0.5, 0.16245984811645314, 0.0, 0.8506508083520399},
		{0.0, -0.8506508083520399, 0.0, 0.5257311121191336},
		{0.8090169943749475, -0.2628655560595668, 0.0, 0.5257311121191336},
		{0.5, 0.6881909602355868, 0.0, 0.5257311121191336},
		{-0.5, 0.6881909602355868, 0.0, 0.5257311121191336},
		{-0.8090169943749475, -0.2628655560595668, 0.0, 0.5257311121191336},
		{0.0, -1.0, 0.0, 0.0},
	}
	originOrder := [12]int{0, 1, 2, 4, 3, 5, 7, 8, 6, 11, 10, 9}
	quintantFirst := [12]int{4, 2, 3, 2, 0, 4, 3, 2, 2, 0, 3, 0}

	fan := []orientation{vu, uw, vw, vw, vw}
	stepCW := []orientation{wu, uw, vw, vu, uw}
	stepCCW := []orientation{wu, uv, wv, wu, uw}
	jump := []orientation{vu, uv, wv, wu, uw}

	layouts := [][]orientation{
		fan, jump, stepCCW, stepCW, stepCCW, jump,
		stepCCW, stepCW, stepCW, stepCW, jump, jump,
	}

	rawOrigins := make([]origin, 0, 12)
	rawOrigins = append(rawOrigins, origin{Axis: spherical{0, 0}, Angle: 0, Quat: quaternions[0]})
	for i := range 5 {
		a := float64(i) * twoPiOver5
		rawOrigins = append(rawOrigins, origin{Axis: spherical{a, interhedralAngle}, Angle: piOver5, Quat: quaternions[i+1]})
		rawOrigins = append(rawOrigins, origin{Axis: spherical{a + piOver5, math.Pi - interhedralAngle}, Angle: piOver5, Quat: quaternions[(i+3)%5+6]})
	}
	rawOrigins = append(rawOrigins, origin{Axis: spherical{0, math.Pi}, Angle: 0, Quat: quaternions[11]})

	for newID, origID := range originOrder {
		o := rawOrigins[origID]
		o.ID = uint8(newID)
		o.InverseQuat = [4]float64{-o.Quat[0], -o.Quat[1], -o.Quat[2], o.Quat[3]}
		o.Orientation = layouts[origID]
		o.FirstQuintant = quintantFirst[origID]
		origins[newID] = o
	}
}

func initCRS() {
	var vertices []cartesian
	add := func(v cartesian) {
		lenV := math.Sqrt(v.X*v.X + v.Y*v.Y + v.Z*v.Z)
		if lenV != 0 {
			v = cartesian{v.X / lenV, v.Y / lenV, v.Z / lenV}
		}
		for _, ex := range vertices {
			dx, dy, dz := v.X-ex.X, v.Y-ex.Y, v.Z-ex.Z
			if math.Sqrt(dx*dx+dy*dy+dz*dz) < 1e-5 {
				return
			}
		}
		vertices = append(vertices, v)
	}

	for _, o := range origins {
		add(toCartesian(o.Axis))
	}
	phiVert := math.Atan(DistanceToVertex)
	phiMid := math.Atan(DistanceToEdge)

	for _, o := range origins {
		for i := range 5 {
			tVert := float64(2*i+1) * math.Pi / 5.0
			tMid := float64(2*i) * math.Pi / 5.0
			add(transformQuat(toCartesian(spherical{tVert + o.Angle, phiVert}), o.Quat))
			add(transformQuat(toCartesian(spherical{tMid + o.Angle, phiMid}), o.Quat))
		}
	}
	crs = vertices
}

func initDodecahedronCaches() {
	for i := range 10 {
		faceTriangles[i] = computeFaceTriangle(i, false, false)
		faceTriangles[10+i] = computeFaceTriangle(i, true, false)
		faceTriangles[20+i] = computeFaceTriangle(i, true, true)
	}
	for o := range 12 {
		for i := range 10 {
			sphericalTriangles[10*o+i] = computeSphericalTriangle(i, uint8(o), false)
			sphericalTriangles[120+10*o+i] = computeSphericalTriangle(i, uint8(o), true)
		}
	}
}

func initCap() {
	base := 2.0 * AuthalicRadiusEarth / math.Sqrt(15.0)
	cellRadii[0] = 2.0 * AuthalicRadiusEarth / math.Sqrt(3.0)
	for r := 1; r <= 30; r++ {
		cellRadii[r] = base / float64(uint64(1)<<(r-1))
	}
}

// Math & Geometric Operations

func toCartesian(s spherical) cartesian {
	sinPhi := math.Sin(s.Phi)
	return cartesian{X: sinPhi * math.Cos(s.Theta), Y: sinPhi * math.Sin(s.Theta), Z: math.Cos(s.Phi)}
}

func toSpherical(c cartesian) spherical {
	r := math.Sqrt(c.X*c.X + c.Y*c.Y + c.Z*c.Z)
	return spherical{Theta: math.Atan2(c.Y, c.X), Phi: math.Acos(c.Z / r)}
}

func toPolar(f face) polar {
	return polar{Rho: math.Sqrt(f.X*f.X + f.Y*f.Y), Gamma: math.Atan2(f.Y, f.X)}
}

func toFace(p polar) face {
	return face{X: p.Rho * math.Cos(p.Gamma), Y: p.Rho * math.Sin(p.Gamma)}
}

func transformQuat(v cartesian, q [4]float64) cartesian {
	qx, qy, qz, qw := q[0], q[1], q[2], q[3]
	vx, vy, vz := v.X, v.Y, v.Z
	qcx, qcy, qcz, qcw := -qx, -qy, -qz, qw

	t1x := qw*vx + qy*vz - qz*vy
	t1y := qw*vy + qz*vx - qx*vz
	t1z := qw*vz + qx*vy - qy*vx
	t1w := -qx*vx - qy*vy - qz*vz

	rx := t1w*qcx + t1x*qcw + t1y*qcz - t1z*qcy
	ry := t1w*qcy + t1y*qcw + t1z*qcx - t1x*qcz
	rz := t1w*qcz + t1z*qcw + t1x*qcy - t1y*qcx
	return cartesian{rx, ry, rz}
}

func normalizeCartesian(c cartesian) cartesian {
	l := math.Sqrt(c.X*c.X + c.Y*c.Y + c.Z*c.Z)
	if l == 0 {
		return c
	}
	return cartesian{c.X / l, c.Y / l, c.Z / l}
}

func cross(a, b cartesian) cartesian {
	return cartesian{a.Y*b.Z - a.Z*b.Y, a.Z*b.X - a.X*b.Z, a.X*b.Y - a.Y*b.X}
}

func dot(a, b cartesian) float64        { return a.X*b.X + a.Y*b.Y + a.Z*b.Z }
func subtract(a, b cartesian) cartesian { return cartesian{a.X - b.X, a.Y - b.Y, a.Z - b.Z} }
func slerp(a, b cartesian, t float64) cartesian {
	gamma := math.Acos(math.Max(-1.0, math.Min(1.0, dot(a, b))))
	if gamma < 1e-12 {
		return cartesian{a.X + t*(b.X-a.X), a.Y + t*(b.Y-a.Y), a.Z + t*(b.Z-a.Z)}
	}
	wa := math.Sin((1.0-t)*gamma) / math.Sin(gamma)
	wb := math.Sin(t*gamma) / math.Sin(gamma)
	return cartesian{a.X*wa + b.X*wb, a.Y*wa + b.Y*wb, a.Z*wa + b.Z*wb}
}

func vectorDifference(a, b cartesian) float64 {
	mid := normalizeCartesian(cartesian{a.X + b.X, a.Y + b.Y, a.Z + b.Z})
	d := math.Sqrt(cross(a, mid).X*cross(a, mid).X + cross(a, mid).Y*cross(a, mid).Y + cross(a, mid).Z*cross(a, mid).Z)
	if d < 1e-8 {
		return 0.5 * math.Sqrt((a.X-b.X)*(a.X-b.X)+(a.Y-b.Y)*(a.Y-b.Y)+(a.Z-b.Z)*(a.Z-b.Z))
	}
	return d
}

func applyAuthalicCoeffs(phi float64, c [6]float64) float64 {
	sinPhi, cosPhi := math.Sin(phi), math.Cos(phi)
	x := 2.0 * (cosPhi - sinPhi) * (cosPhi + sinPhi)
	u0 := x*c[5] + c[4]
	u1 := x*u0 + c[3]
	u0 = x*u1 - u0 + c[2]
	u1 = x*u0 - u1 + c[1]
	u0 = x*u1 - u0 + c[0]
	return phi + 2.0*sinPhi*cosPhi*u0
}

func authalicForward(phi float64) float64 {
	return applyAuthalicCoeffs(phi, [6]float64{
		-2.2392098386786394e-03, 2.1308606513250217e-06, -2.5592576864212742e-09,
		3.3701965267802837e-12, -4.6675453126112487e-15, 6.6749287038481596e-18,
	})
}
func authalicInverse(phi float64) float64 {
	return applyAuthalicCoeffs(phi, [6]float64{
		2.2392089963541657e-03, 2.8831978048607556e-06, 5.0862207399726603e-09,
		1.0201812377816100e-11, 2.1912872306767718e-14, 4.9284235482523806e-17,
	})
}

func sphericalTriangleArea(a, b, c cartesian) float64 {
	midA := normalizeCartesian(cartesian{b.X + c.X, b.Y + c.Y, b.Z + c.Z})
	midB := normalizeCartesian(cartesian{c.X + a.X, c.Y + a.Y, c.Z + a.Z})
	midC := normalizeCartesian(cartesian{a.X + b.X, a.Y + b.Y, a.Z + b.Z})
	s := dot(midA, cross(midB, midC))
	s = math.Max(-1.0, math.Min(1.0, s))
	if math.Abs(s) < 1e-8 {
		return 2.0 * s
	}
	return math.Asin(s) * 2.0
}

func polyhedralForward(v cartesian, sph sphericalTriangle, ft faceTriangle) face {
	a, b, c := sph.A, sph.B, sph.C
	z := normalizeCartesian(subtract(v, a))
	ccd := cross(b, c)
	tbcd := dot(z, ccd)
	tacd := dot(a, ccd)
	p := normalizeCartesian(subtract(cartesian{z.X * tacd, z.Y * tacd, z.Z * tacd}, cartesian{a.X * tbcd, a.Y * tbcd, a.Z * tbcd}))

	h := vectorDifference(a, v) / vectorDifference(a, p)
	scaledArea := h / sphericalTriangleArea(a, b, c)

	b0 := 1.0 - h
	b1 := scaledArea * sphericalTriangleArea(a, p, c)
	b2 := scaledArea * sphericalTriangleArea(a, b, p)

	return face{
		b0*ft.A.X + b1*ft.B.X + b2*ft.C.X,
		b0*ft.A.Y + b1*ft.B.Y + b2*ft.C.Y,
	}
}

func polyhedralInverse(f face, ft faceTriangle, sph sphericalTriangle) cartesian {
	a, b, c := sph.A, sph.B, sph.C
	d31x, d31y := ft.A.X-ft.C.X, ft.A.Y-ft.C.Y
	d23x, d23y := ft.C.X-ft.B.X, ft.C.Y-ft.B.Y
	d3px, d3py := f.X-ft.C.X, f.Y-ft.C.Y

	det := d23x*d31y - d23y*d31x
	bU := (d23x*d3py - d23y*d3px) / det
	bV := (d31x*d3py - d31y*d3px) / det
	bW := 1.0 - (bU + bV)

	if bU > 1.0-1e-14 {
		return a
	}
	if bV > 1.0-1e-14 {
		return b
	}
	if bW > 1.0-1e-14 {
		return c
	}

	c1 := cross(b, c)
	h := 1.0 - bU
	alpha := (bW / h) * sphericalTriangleArea(a, b, c)
	s := math.Sin(alpha)
	halfC := math.Sin(alpha / 2.0)
	cc := 2.0 * halfC * halfC

	c01, c12, c20 := dot(a, b), dot(b, c), dot(c, a)
	c01 = math.Max(-1.0, math.Min(1.0, c01))
	c12 = math.Max(-1.0, math.Min(1.0, c12))
	c20 = math.Max(-1.0, math.Min(1.0, c20))
	s12 := math.Sqrt(c1.X*c1.X + c1.Y*c1.Y + c1.Z*c1.Z)

	v := dot(a, c1)
	fv := s*v + cc*(c01*c12-c20)
	g := cc * s12 * (1.0 + c01)
	q := (2.0 / math.Acos(c12)) * math.Atan2(g, fv)
	p := slerp(b, c, q)

	k := vectorDifference(a, p)
	safeAcos := func(x float64) float64 {
		if x < 1e-3 {
			return 2.0*x + (x*x*x)/3.0
		}
		return math.Acos(1.0 - 2.0*x*x)
	}
	t := safeAcos(h*k) / safeAcos(k)
	return slerp(a, p, t)
}

func dodecahedronForward(sph spherical, originID uint8) (face, error) {
	if originID >= 12 {
		return face{}, fmt.Errorf("invalid origin ID")
	}
	o := origins[originID]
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

	return polyhedralForward(unproj, sphericalTriangles[stIdx], faceTriangles[ftIdx]), nil
}

func dodecahedronInverse(f face, originID uint8) (spherical, error) {
	polarPt := toPolar(f)
	idx := int(math.Floor(polarPt.Gamma/piOver5)) + 10
	fti := idx % 10

	beta := normalizeGamma(polarPt.Gamma)
	d := toFace(polar{polarPt.Rho, beta}).X
	reflected := d > DistanceToEdge

	ftIdx := fti
	if reflected {
		ftIdx += 10
	}
	stIdx := int(originID)*10 + fti
	if reflected {
		stIdx += 120
	}

	c := polyhedralInverse(f, faceTriangles[ftIdx], sphericalTriangles[stIdx])
	return toSpherical(c), nil
}

func computeFaceTriangle(idx int, reflected, squashed bool) faceTriangle {
	quintant := ((idx + 1) / 2) % 5
	baseRot := float64(quintant) * twoPiOver5
	cosA, sinA := math.Cos(baseRot), math.Sin(baseRot)

	rot := func(f face) face { return face{f.X*cosA - f.Y*sinA, f.X*sinA + f.Y*cosA} }
	vCent := rot(triangleVertices[0])
	vCorn1 := rot(triangleVertices[1])
	vCorn2 := rot(triangleVertices[2])
	vMid := face{(vCorn1.X + vCorn2.X) / 2.0, (vCorn1.Y + vCorn2.Y) / 2.0}

	even := (idx % 2) == 0
	var a, b, c face
	if even {
		a, b, c = vCent, vMid, vCorn1
	} else {
		a, b, c = vCent, vCorn2, vMid
	}

	if reflected {
		a = face{-a.X, -a.Y}
		midpt := b
		if !even {
			midpt = c
		}
		scale := 2.0
		if squashed {
			scale = 1.0 + 1.0/math.Cos(interhedralAngle)
		}
		a = face{a.X + midpt.X*scale, a.Y + midpt.Y*scale}
		return faceTriangle{a, c, b}
	}
	return faceTriangle{a, b, c}
}

func computeSphericalTriangle(idx int, originID uint8, reflected bool) sphericalTriangle {
	ftIdx := idx
	if reflected {
		ftIdx += 20
	}
	ft := faceTriangles[ftIdx]
	o := origins[originID]

	var sv [3]cartesian
	for i, f := range []face{ft.A, ft.B, ft.C} {
		p := toPolar(f)
		c := toCartesian(spherical{p.Gamma + o.Angle, math.Atan(p.Rho)})
		c = transformQuat(c, o.Quat)
		for _, v := range crs {
			if math.Sqrt((c.X-v.X)*(c.X-v.X)+(c.Y-v.Y)*(c.Y-v.Y)+(c.Z-v.Z)*(c.Z-v.Z)) < 1e-5 {
				c = v
				break
			}
		}
		sv[i] = c
	}
	return sphericalTriangle{sv[0], sv[1], sv[2]}
}

// Hilbert / Lattice Math

func ijToQuaternary(u, v float64, flips [2]int8) uint8 {
	var a, b, c float64
	if flips[0] == -1 {
		a = -(u + v)
		c = -v
	} else {
		a = u + v
		c = v
	}
	if flips[1] == -1 {
		b = -u
	} else {
		b = u
	}
	if flips[0]+flips[1] == 0 {
		if c < 1.0 {
			return 0
		} else if b > 1.0 {
			return 3
		} else if a > 1.0 {
			return 2
		}
		return 1
	}
	if a < 1.0 {
		return 0
	} else if b > 1.0 {
		return 3
	} else if c > 1.0 {
		return 2
	}
	return 1
}

func quaternaryToKj(n uint8, flips [2]int8) kj {
	var p, q kj
	if flips[0] == 1 && flips[1] == 1 {
		p, q = kj{1, 0}, kj{0, 1}
	} else if flips[0] == -1 && flips[1] == 1 {
		p, q = kj{0, -1}, kj{-1, 0}
	} else if flips[0] == 1 && flips[1] == -1 {
		p, q = kj{0, 1}, kj{1, 0}
	} else {
		p, q = kj{-1, 0}, kj{0, -1}
	}
	switch n {
	case 0:
		return kj{0, 0}
	case 1:
		return p
	case 2:
		return kj{q.X + p.X, q.Y + p.Y}
	case 3:
		return kj{q.X + 2*p.X, q.Y + 2*p.Y}
	}
	return kj{}
}

func quaternaryToFlips(n uint8) [2]int8 {
	switch n {
	case 0:
		return [2]int8{1, 1}
	case 1:
		return [2]int8{1, -1}
	case 2:
		return [2]int8{1, 1}
	case 3:
		return [2]int8{-1, 1}
	}
	return [2]int8{1, 1}
}

func shiftDigits(digits []uint8, i int, flips [2]int8, invertJ bool, pat *[8]int) {
	if i == 0 {
		return
	}
	parentK := digits[i]
	childK := digits[i-1]
	f := flips[0] + flips[1]

	needsShift := false
	first := false
	if invertJ != (f == 0) {
		needsShift = parentK == 1 || parentK == 2
		first = parentK == 1
	} else {
		needsShift = parentK < 2
		first = parentK == 0
	}
	if !needsShift {
		return
	}
	src := int(childK)
	if !first {
		src += 4
	}
	dst := pat[src]
	digits[i-1] = uint8(dst % 4)
	digits[i] = uint8((int(parentK) + 4 + dst/4 - src/4) % 4)
}

func ijToSInternal(u, v float64, invertJ, flipIJ bool, res int) uint64 {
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

	for i := range res {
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

func sToAnchorInternal(s uint64, res int, invertJ, flipIJ bool) anchor {
	var digits []uint8
	for in := s; in > 0 || len(digits) < res; in >>= 2 {
		digits = append(digits, uint8(in%4))
	}
	flips := [2]int8{1, 1}
	pat := &pattern
	if flipIJ {
		pat = &patternFlipped
	}
	for i := len(digits) - 1; i >= 0; i-- {
		shiftDigits(digits, i, flips, invertJ, pat)
		nf := quaternaryToFlips(digits[i])
		flips[0] *= nf[0]
		flips[1] *= nf[1]
	}

	flips = [2]int8{1, 1}
	var ox, oy float64
	for i := len(digits) - 1; i >= 0; i-- {
		ox, oy = ox*2.0, oy*2.0
		ckj := quaternaryToKj(digits[i], flips)
		ox, oy = ox+ckj.X, oy+ckj.Y
		nf := quaternaryToFlips(digits[i])
		flips[0] *= nf[0]
		flips[1] *= nf[1]
	}

	q := uint8(0)
	if len(digits) > 0 {
		q = digits[0]
	}
	return anchor{Q: q, Offset: ij{ox - oy, oy}, Flips: flips}
}

// Core Methods

// Resolution returns the resolution of the cell.
func (c Cell) Resolution() int {
	index := uint64(c)
	if index == 0 {
		return -1
	}
	if (index&1) != 0 || (index&0b111) == 0b100 || (index&0b11111) == 0b10000 {
		return MaxResolution
	}
	res := MaxResolution - 1
	shifted := index >> 1
	if shifted == 0 {
		return -1
	}
	for res > -1 && (shifted&1) == 0 {
		res--
		if res < FirstHilbertResolution {
			shifted >>= 1
		} else {
			shifted >>= 2
		}
	}
	return res
}

// toCell serializes the struct data components back into a Cell ID.
func (d cellData) toCell() (Cell, error) {
	if d.Resolution > MaxResolution {
		return 0, fmt.Errorf("resolution %d too large", d.Resolution)
	}
	if d.Resolution == -1 {
		return WorldCell, nil
	}

	quintantShift := uint32(HilbertStartBit)
	r := uint32(d.Resolution) + 1
	if d.Resolution >= FirstHilbertResolution {
		r = 2*uint32(d.Resolution-FirstHilbertResolution+1) + 1
	}

	o := origins[d.OriginID]
	segmentN := (d.Segment + 5 - o.FirstQuintant) % 5

	var index uint64
	if d.Resolution == 0 {
		index = uint64(d.OriginID) << quintantShift
	} else {
		quintant := 5*int(d.OriginID) + segmentN
		if d.Resolution == MaxResolution {
			var qVal int
			if quintant <= 31 {
				quintantShift = HilbertStartBit + 1
				qVal = quintant
			} else if quintant <= 39 {
				quintantShift = HilbertStartBit + 3
				qVal = quintant - 32
			} else if quintant <= 41 {
				quintantShift = HilbertStartBit + 5
				qVal = quintant - 40
			} else {
				return cellData{d.OriginID, d.Segment, d.S >> 2, MaxResolution - 1}.toCell()
			}
			index = uint64(qVal) << quintantShift
		} else {
			index = uint64(quintant) << quintantShift
		}
	}

	if d.Resolution >= FirstHilbertResolution {
		hb := 2 * uint32(d.Resolution-FirstHilbertResolution+1)
		if d.S >= (uint64(1) << hb) {
			return 0, fmt.Errorf("S %d too large", d.S)
		}
		index += d.S << (quintantShift - hb)
	}
	index |= 1 << (quintantShift - r)
	return Cell(index), nil
}

// data deserializes properties of the cell ID into a structured payload.
func (c Cell) data() (cellData, error) {
	index := uint64(c)
	res := c.Resolution()
	if res == -1 {
		return cellData{0, 0, 0, -1}, nil
	}
	qShift := uint32(HilbertStartBit)
	qOffset := 0
	if res == MaxResolution {
		mb := uint32(5)
		if index&1 != 0 {
			mb = 1
		} else if index&0b100 != 0 {
			mb = 3
		}
		qShift = HilbertStartBit + mb
		switch mb {
		case 3:
			qOffset = 32
		case 5:
			qOffset = 40
		}
	}
	topBits := int(index>>qShift) + qOffset
	var oid uint8
	var seg int
	if res == 0 {
		oid = uint8(topBits)
	} else {
		oid = uint8(topBits / 5)
		seg = (topBits + origins[oid].FirstQuintant) % 5
	}
	if res < FirstHilbertResolution {
		return cellData{oid, seg, 0, res}, nil
	}
	hb := 2 * uint32(res-FirstHilbertResolution+1)
	s := (index & ((1 << qShift) - 1)) >> (qShift - hb)
	return cellData{oid, seg, s, res}, nil
}

// Children returns the children or grandchildren cells of this Cell at the targeted resolution.
func (c Cell) Children(childResolution int) ([]Cell, error) {
	d, err := c.data()
	if err != nil {
		return nil, err
	}
	currentRes := d.Resolution
	newRes := childResolution
	if newRes == -1 {
		newRes = currentRes + 1
	}

	if newRes < currentRes {
		return nil, fmt.Errorf("target resolution (%d) must be >= current resolution (%d)", newRes, currentRes)
	}
	if newRes > MaxResolution {
		return nil, fmt.Errorf("target resolution (%d) exceeds maximum (%d)", newRes, MaxResolution)
	}
	if newRes == currentRes {
		return []Cell{c}, nil
	}

	newOriginIDs := []uint8{d.OriginID}
	newSegments := []int{d.Segment}

	if currentRes == -1 {
		newOriginIDs = make([]uint8, 12)
		for i := range 12 {
			newOriginIDs[i] = uint8(i)
		}
	}

	if (currentRes == -1 && newRes > 0) || currentRes == 0 {
		newSegments = []int{0, 1, 2, 3, 4}
	}

	resDiff := newRes - max(currentRes, FirstHilbertResolution-1)
	var childrenCount int
	if resDiff <= 0 {
		childrenCount = 1
	} else if resDiff > 20 {
		return nil, fmt.Errorf("resolution difference too large")
	} else {
		childrenCount = 1 << (2 * resDiff)
	}

	var children []Cell
	shiftedS := d.S
	if resDiff > 0 {
		shiftedS = d.S << (2 * resDiff)
	}

	for _, newOid := range newOriginIDs {
		for _, newSeg := range newSegments {
			for i := 0; i < childrenCount; i++ {
				newS := shiftedS + uint64(i)
				newCellData := cellData{newOid, newSeg, newS, newRes}
				ser, err := newCellData.toCell()
				if err != nil {
					return nil, err
				}
				children = append(children, ser)
			}
		}
	}
	return children, nil
}

// Parent returns the parent or grandparent Cell of this Cell at the requested resolution.
func (c Cell) Parent(parentResolution int) (Cell, error) {
	d, err := c.data()
	if err != nil {
		return 0, err
	}
	currentRes := d.Resolution
	newRes := parentResolution
	if newRes == -1 {
		newRes = currentRes - 1
	}

	if newRes == -1 {
		return WorldCell, nil
	}
	if newRes < 0 {
		return 0, fmt.Errorf("target resolution (%d) cannot be negative", newRes)
	}
	if newRes > currentRes {
		return 0, fmt.Errorf("target resolution (%d) must be <= current resolution (%d)", newRes, currentRes)
	}
	if newRes == currentRes {
		return c, nil
	}

	resDiff := currentRes - newRes
	shiftedS := d.S >> (2 * resDiff)
	newCellData := cellData{d.OriginID, d.Segment, shiftedS, newRes}
	return newCellData.toCell()
}

// Res0Cells generates a slice containing all resolution 0 cells.
func Res0Cells() ([]Cell, error) {
	return WorldCell.Children(0)
}

// Area returns the area of a cell at a given resolution in square meters.
func Area(resolution int) float64 {
	switch resolution {
	case -1:
		return AuthalicAreaEarth
	case 0:
		return 42505468731619.93
	case 1:
		return 8501093746323.985
	case 2:
		return 2125273436580.9963
	case 3:
		return 531318359145.2491
	case 4:
		return 132829589786.31229
	case 5:
		return 33207397446.578068
	case 6:
		return 8301849361.644517
	case 7:
		return 2075462340.4111292
	case 8:
		return 518865585.1027823
	case 9:
		return 129716396.27569558
	case 10:
		return 32429099.068923894
	case 11:
		return 8107274.767230974
	case 12:
		return 2026818.6918077432
	case 13:
		return 506704.67295193585
	case 14:
		return 126676.16823798396
	case 15:
		return 31669.04205949599
	case 16:
		return 7917.260514873998
	case 17:
		return 1979.3151287184992
	case 18:
		return 494.82878217962485
	case 19:
		return 123.7071955449062
	case 20:
		return 30.926798886226553
	case 21:
		return 7.731699721556638
	case 22:
		return 1.9329249303891596
	case 23:
		return 0.4832312325972899
	case 24:
		return 0.12080780814932247
	case 25:
		return 0.03020195203733062
	case 26:
		return 0.007550488009332655
	case 27:
		return 0.0018876220023331637
	case 28:
		return 0.0004719055005832909
	case 29:
		return 0.00011797637514582271
	case 30:
		return 0.00002949409378645568
	}
	return AuthalicAreaEarth / float64(NumCells(resolution))
}

// Area computes the area of the current Cell in square meters.
func (c Cell) Area() float64 {
	return Area(c.Resolution())
}

// NumCells returns the total number of cells globally across the designated resolution.
func NumCells(resolution int) uint64 {
	if resolution < 0 {
		return 0
	}
	if resolution == 0 {
		return 12
	}
	if resolution == 28 {
		return 1080863910568919000
	}
	if resolution == 29 {
		return 4323455642275676000
	}
	if resolution == 30 {
		return 17293822569102705000
	}
	return 60 * (1 << (2 * (resolution - 1)))
}

// FromPoint converts a geom.XY (representing longitude, latitude in degrees) to an A5 cell ID.
func FromPoint(pt geom.XY, resolution int) (Cell, error) {
	if resolution == -1 {
		return WorldCell, nil
	}
	ll := lonLat{pt.X, pt.Y}

	estimateFunc := func(ll lonLat, res int) (cellData, error) {
		sph := fromLonLat(ll)
		var nearest *origin
		minD := math.Inf(1)
		for i := range origins {
			o := &origins[i]
			d := haversine(sph, o.Axis)
			if d < minD {
				minD = d
				nearest = o
			}
		}
		dFace, _ := dodecahedronForward(sph, nearest.ID)
		p := toPolar(dFace)
		quintant := (int(math.Round(p.Gamma/twoPiOver5)) + 5) % 5

		isCw := isLayoutClockwise(nearest.Orientation)
		step := 1
		if isCw {
			step = -1
		}
		fr := (quintant + 5 - nearest.FirstQuintant) % 5
		fr2 := (step*fr + 5) % 5
		orient := nearest.Orientation[fr2]
		seg := (nearest.FirstQuintant + fr2) % 5

		if res < FirstHilbertResolution {
			return cellData{nearest.ID, seg, 0, res}, nil
		}
		if quintant != 0 {
			a := -2.0 * piOver5 * float64(quintant)
			ca, sa := math.Cos(a), math.Sin(a)
			dFace = face{ca*dFace.X - sa*dFace.Y, sa*dFace.X + ca*dFace.Y}
		}
		sf := math.Pow(2.0, float64(1+res-FirstHilbertResolution))
		dFace = face{dFace.X * sf, dFace.Y * sf}
		ijPt := face{
			basisInverseMat[0]*dFace.X + basisInverseMat[1]*dFace.Y,
			basisInverseMat[2]*dFace.X + basisInverseMat[3]*dFace.Y,
		}

		rev := orient == vu || orient == wu || orient == vw
		invJ := orient == wv || orient == vw
		flip := orient == wu || orient == uw
		u, v := ijPt.X, ijPt.Y
		if flip {
			u, v = v, u
		}
		if invJ {
			v = float64(uint64(1)<<(res-FirstHilbertResolution+1)) - (u + v)
		}
		s := ijToSInternal(u, v, invJ, flip, res-FirstHilbertResolution+1)
		if rev {
			s = (1 << (2 * (res - FirstHilbertResolution + 1))) - s - 1
		}
		return cellData{nearest.ID, seg, s, res}, nil
	}

	if resolution < FirstHilbertResolution {
		est, err := estimateFunc(ll, resolution)
		if err != nil {
			return 0, err
		}
		return est.toCell()
	}

	samples := []lonLat{ll}
	scale := 50.0 / math.Pow(2.0, float64(1+resolution-FirstHilbertResolution))
	for i := range 25 {
		r := (float64(i) / 25.0) * scale
		samples = append(samples, lonLat{
			Lon: ll.Lon + math.Cos(float64(i))*r,
			Lat: ll.Lat + math.Sin(float64(i))*r,
		})
	}

	type hit struct {
		c cellData
		d float64
	}
	var hits []hit
	seen := make(map[uint64]bool)

	for _, s := range samples {
		est, err := estimateFunc(s, resolution)
		if err != nil {
			return 0, err
		}
		kCell, _ := est.toCell()
		k := uint64(kCell)
		if !seen[k] {
			seen[k] = true
			d, err := containsPoint(est, ll)
			if err != nil {
				return 0, err
			}
			if d > 0 {
				return kCell, nil
			}
			hits = append(hits, hit{est, d})
		}
	}
	sort.Slice(hits, func(i, j int) bool { return hits[i].d > hits[j].d })
	return hits[0].c.toCell()
}

// FromLatLng converts latitude and longitude (in degrees) to an A5 cell ID.
// This is a convenience wrapper around FromPoint that doesn't require the geom package.
func FromLatLng(lat, lng float64, resolution int) (Cell, error) {
	return FromPoint(geom.XY{X: lng, Y: lat}, resolution)
}

// Center returns the geographic centerpoint of the cell.
func (c Cell) Center() (geom.XY, error) {
	if c == WorldCell {
		return geom.XY{X: 0, Y: 0}, nil
	}
	d, err := c.data()
	if err != nil {
		return geom.XY{}, err
	}

	pent, err := getPentagon(d)
	if err != nil {
		return geom.XY{}, err
	}
	sumX, sumY := 0.0, 0.0
	for _, v := range pent.Vertices {
		sumX += v.X
		sumY += v.Y
	}
	n := float64(len(pent.Vertices))
	faceCent := face{sumX / n, sumY / n}

	sph, err := dodecahedronInverse(faceCent, d.OriginID)
	if err != nil {
		return geom.XY{}, err
	}
	ll := toLonLat(sph)
	return geom.XY{X: ll.Lon, Y: ll.Lat}, nil
}

// Boundary returns the spatial boundary of the cell as a simplefeatures geom.Polygon.
// segments defines interpolation density (pass 0 for default resolution-based interpolation).
func (c Cell) Boundary(segments int) (geom.Polygon, error) {
	if c == WorldCell {
		return geom.Polygon{}, fmt.Errorf("WorldCell is unbounded")
	}
	d, err := c.data()
	if err != nil {
		return geom.Polygon{}, err
	}

	if segments <= 0 {
		segments = 1
		maxP := 6 - d.Resolution
		if maxP > 0 {
			segments = 1 << maxP
		}
	}

	pent, err := getPentagon(d)
	if err != nil {
		return geom.Polygon{}, err
	}

	var split []face
	if segments > 1 {
		nv := len(pent.Vertices)
		for i := range nv {
			v1, v2 := pent.Vertices[i], pent.Vertices[(i+1)%nv]
			split = append(split, v1)
			for j := 1; j < segments; j++ {
				t := float64(j) / float64(segments)
				split = append(split, face{v1.X + t*(v2.X-v1.X), v1.Y + t*(v2.Y-v1.Y)})
			}
		}
	} else {
		split = pent.Vertices
	}

	var lls []lonLat
	for _, v := range split {
		sph, _ := dodecahedronInverse(v, d.OriginID)
		lls = append(lls, toLonLat(sph))
	}
	norm := normalizeLongitudes(lls)

	// Reverse to keep CCW and append the first point to close the polygon
	var coords []float64
	for i := len(norm) - 1; i >= 0; i-- {
		coords = append(coords, norm[i].Lon, norm[i].Lat)
	}
	coords = append(coords, coords[0], coords[1])

	seq := geom.NewSequence(coords, geom.DimXY)
	ring := geom.NewLineString(seq)
	if err := ring.Validate(); err != nil {
		return geom.Polygon{}, err
	}
	return geom.NewPolygon([]geom.LineString{ring}), nil
}

// String returns the string representation of the Cell index (as a hex string).
func (c Cell) String() string {
	return fmt.Sprintf("%x", uint64(c))
}

// IsValid returns if a Cell is a valid cell inside the bounds of the A5 index.
func (c Cell) IsValid() bool {
	if c == InvalidCell {
		return false
	}
	_, err := c.data()
	return err == nil
}

// CellFromString returns a Cell parsed from a string.
// Should call c.IsValid() to check if the Cell is valid before using it.
func CellFromString(s string) Cell {
	val, err := strconv.ParseUint(s, 16, 64)
	if err != nil {
		return InvalidCell
	}
	return Cell(val)
}

func signedArea(vertices []face) float64 {
	n := len(vertices)
	var area float64
	for i := range n {
		j := (i + 1) % n
		area += (vertices[j].X - vertices[i].X) * (vertices[j].Y + vertices[i].Y)
	}
	return area
}

func isWindingCorrect(vertices []face) bool {
	return signedArea(vertices) >= 0
}

func getPentagon(d cellData) (pentagonShape, error) {
	o := origins[d.OriginID]
	step := 1
	if isLayoutClockwise(o.Orientation) {
		step = -1
	}
	fr := (d.Segment + 5 - o.FirstQuintant) % 5
	so := (step * fr) % 5
	q := (o.FirstQuintant + so) % 5
	if so < 0 {
		q = (o.FirstQuintant + 5 - (-so)%5) % 5
	}
	orient := o.Orientation[fr]

	switch d.Resolution {
	case FirstHilbertResolution - 1:
		var r [5]face
		ang := float64(q) * twoPiOver5
		cosA, sinA := math.Cos(ang), math.Sin(ang)
		for i := range 3 {
			f := triangleVertices[i]
			r[i] = face{f.X*cosA - f.Y*sinA, f.X*sinA + f.Y*cosA}
		}
		vertices := r[:3]
		if !isWindingCorrect(vertices) {
			vertices[0], vertices[2] = vertices[2], vertices[0]
		}
		return pentagonShape{vertices}, nil
	case FirstHilbertResolution - 2:
		var r [5]face
		v := triangleVertices[1]
		for i := 0; i < 5; i++ {
			ang := float64(i) * twoPiOver5
			r[4-i] = face{v.X*math.Cos(ang) - v.Y*math.Sin(ang), v.X*math.Sin(ang) + v.Y*math.Cos(ang)}
		}
		return pentagonShape{r[:]}, nil
	}

	hRes := d.Resolution - FirstHilbertResolution + 1
	rev := orient == vu || orient == wu || orient == vw
	invJ := orient == wv || orient == vw
	flip := orient == wu || orient == uw

	sIn := d.S
	if rev {
		sIn = (1 << (2 * hRes)) - sIn - 1
	}
	anc := sToAnchorInternal(sIn, hRes, invJ, flip)
	if flip {
		anc.Offset = ij{anc.Offset.Y, anc.Offset.X}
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
		anc.Offset.Y = float64(uint64(1)<<hRes) - (anc.Offset.X + anc.Offset.Y)
	}

	sf := 1.0 / math.Pow(2.0, float64(hRes))
	tx := basisMat[0]*anc.Offset.X + basisMat[1]*anc.Offset.Y
	ty := basisMat[2]*anc.Offset.X + basisMat[3]*anc.Offset.Y

	p := make([]face, 5)
	copy(p, pentagonVertices)

	if anc.Flips[0] == 1 && anc.Flips[1] == -1 {
		for i := range p {
			p[i] = face{-p[i].X, -p[i].Y}
		}
	}
	f := anc.Flips[0] + anc.Flips[1]
	k := anc.Q
	if ((f == -2 || f == 2) && k > 1) || (f == 0 && (k == 0 || k == 3)) {
		for i := range p {
			p[i].Y = -p[i].Y
		}
		for i, j := 0, len(p)-1; i < j; i, j = i+1, j-1 {
			p[i], p[j] = p[j], p[i]
		}
	}
	if anc.Flips[0] == -1 && anc.Flips[1] == -1 {
		for i := range p {
			p[i] = face{-p[i].X, -p[i].Y}
		}
	} else if anc.Flips[0] == -1 {
		for i := range p {
			p[i] = face{p[i].X - basisMat[1], p[i].Y - basisMat[3]}
		}
	} else if anc.Flips[1] == -1 {
		for i := range p {
			p[i] = face{p[i].X + basisMat[1], p[i].Y + basisMat[3]}
		}
	}

	ang := float64(q) * twoPiOver5
	cosA, sinA := math.Cos(ang), math.Sin(ang)
	for i := range p {
		nx := (p[i].X + tx) * sf
		ny := (p[i].Y + ty) * sf
		p[i] = face{nx*cosA - ny*sinA, nx*sinA + ny*cosA}
	}
	return pentagonShape{p}, nil
}

func containsPoint(d cellData, ll lonLat) (float64, error) {
	sph := fromLonLat(ll)
	dFace, _ := dodecahedronForward(sph, d.OriginID)
	pent, err := getPentagon(d)
	if err != nil {
		return -1, err
	}

	dMax := 1.0
	n := len(pent.Vertices)
	for i := range n {
		v1 := pent.Vertices[i]
		v2 := pent.Vertices[(i+1)%n]
		dx, dy := v1.X-v2.X, v1.Y-v2.Y
		px, py := dFace.X-v1.X, dFace.Y-v1.Y
		crossP := dx*py - dy*px
		if crossP < 0 {
			dist := crossP / math.Sqrt(px*px+py*py)
			if dist < dMax {
				dMax = dist
			}
		}
	}
	return dMax, nil
}
