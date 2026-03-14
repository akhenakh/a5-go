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

// ============================================================================
// Constants
// ============================================================================

const (
	PHI                   = 1.618033988749895  // (1 + sqrt(5)) / 2
	DISTANCE_TO_EDGE      = 0.6180339887498949 // φ - 1
	DISTANCE_TO_VERTEX    = 0.7639320225002102 // 2 * (2 - φ)
	AUTHALIC_RADIUS_EARTH = 6371007.2
	AUTHALIC_AREA_EARTH   = 510065624779439.1
	LONGITUDE_OFFSET      = 93.0

	FIRST_HILBERT_RESOLUTION = 2
	MAX_RESOLUTION           = 30
	HILBERT_START_BIT        = 58
	WORLD_CELL               = uint64(0)
)

var (
	TWO_PI            = math.Pi * 2.0
	TWO_PI_OVER_5     = math.Pi * 2.0 / 5.0
	PI_OVER_5         = math.Pi / 5.0
	PI_OVER_10        = math.Pi / 10.0
	DIHEDRAL_ANGLE    = 2.0344439357957027 // 2 * atan(φ)
	INTERHEDRAL_ANGLE = 1.1071487177940904 // π - dihedral_angle
)

// ============================================================================
// Types
// ============================================================================

type Degrees float64
type Radians float64

// LonLat represents Geographic coordinates.
type LonLat struct {
	Lon, Lat float64
}

// Spherical coordinates centered on unit sphere.
type Spherical struct {
	Theta, Phi float64
}

// Cartesian coordinates in 3D (unit sphere).
type Cartesian struct {
	X, Y, Z float64
}

// Polar coordinates on a 2D plane.
type Polar struct {
	Rho, Gamma float64
}

// Face represents 2D cartesian coordinates on a dodecahedron face.
type Face struct {
	X, Y float64
}

type IJ struct{ X, Y float64 }
type KJ struct{ X, Y float64 }

type Barycentric struct{ U, V, W float64 }

type FaceTriangle struct {
	A, B, C Face
}

type SphericalTriangle struct {
	A, B, C Cartesian
}

type Orientation int

const (
	UV Orientation = iota
	VU
	UW
	WU
	VW
	WV
)

type A5Cell struct {
	OriginID   uint8
	Segment    int
	S          uint64
	Resolution int
}

type Anchor struct {
	Q      uint8
	Offset IJ
	Flips  [2]int8
}

type PentagonShape struct {
	Vertices []Face
}

type Origin struct {
	ID            uint8
	Axis          Spherical
	Quat          [4]float64
	InverseQuat   [4]float64
	Angle         float64
	Orientation   []Orientation
	FirstQuintant int
}

// ============================================================================
// Global State & Precomputations
// ============================================================================

var (
	globalOrigins            [12]Origin
	globalCRS                []Cartesian
	globalFaceTriangles      [30]FaceTriangle
	globalSphericalTriangles [240]SphericalTriangle
	cellRadii                [31]float64

	pentagonVertices []Face
	triangleVertices []Face
	basisMat         [4]float64
	basisInverseMat  [4]float64

	PATTERN                  = [8]int{0, 1, 3, 4, 5, 6, 7, 2}
	PATTERN_FLIPPED          = [8]int{0, 1, 2, 7, 3, 4, 5, 6}
	PATTERN_REVERSED         [8]int
	PATTERN_FLIPPED_REVERSED [8]int

	PROBE_OFFSETS [4][2]float64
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
	for i, val := range PATTERN {
		PATTERN_REVERSED[val] = i
	}
	for i, val := range PATTERN_FLIPPED {
		PATTERN_FLIPPED_REVERSED[val] = i
	}
	angles := []float64{45.0, 113.0, 293.0, 225.0}
	for i, a := range angles {
		rad := a * math.Pi / 180.0
		PROBE_OFFSETS[i] = [2]float64{0.1 * math.Cos(rad), 0.1 * math.Sin(rad)}
	}
}

func initPentagonConstants() {
	cLength := math.Sqrt(0.7885966681787006*0.7885966681787006 + 1.6149108024237764*1.6149108024237764)
	edgeMidpointD := 2.0 * cLength * math.Cos(PI_OVER_5)
	basisRot := PI_OVER_5 - math.Atan2(1.6149108024237764, 0.7885966681787006)
	scale := 2.0 * DISTANCE_TO_EDGE / edgeMidpointD

	rawVerts := []Face{
		{0.0, 0.0},
		{0.0, 1.0},
		{0.7885966681787006, 1.6149108024237764},
		{1.6171013659387945, 1.054928690397459},
		{math.Cos(PI_OVER_10), math.Sin(PI_OVER_10)},
	}
	pentagonVertices = make([]Face, 5)
	for i, v := range rawVerts {
		sx, sy := v.X*scale, v.Y*scale
		pentagonVertices[i] = Face{
			X: sx*math.Cos(basisRot) - sy*math.Sin(basisRot),
			Y: sx*math.Sin(basisRot) + sy*math.Cos(basisRot),
		}
	}

	bisectorAngle := math.Atan2(1.6149108024237764, 0.7885966681787006) - PI_OVER_5
	l := DISTANCE_TO_EDGE / math.Cos(PI_OVER_5)
	vAng, wAng := bisectorAngle+PI_OVER_5, bisectorAngle-PI_OVER_5

	u := Face{0, 0}
	v := Face{l * math.Cos(vAng), l * math.Sin(vAng)}
	w := Face{l * math.Cos(wAng), l * math.Sin(wAng)}
	triangleVertices = []Face{u, v, w}

	basisMat = [4]float64{v.X, w.X, v.Y, w.Y}
	det := v.X*w.Y - w.X*v.Y
	invDet := 1.0 / det
	basisInverseMat = [4]float64{w.Y * invDet, -w.X * invDet, -v.Y * invDet, v.X * invDet}
}

func initOrigins() {
	QUATERNIONS := [12][4]float64{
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
	ORIGIN_ORDER := [12]int{0, 1, 2, 4, 3, 5, 7, 8, 6, 11, 10, 9}
	QUINTANT_FIRST := [12]int{4, 2, 3, 2, 0, 4, 3, 2, 2, 0, 3, 0}

	FAN := []Orientation{VU, UW, VW, VW, VW}
	STEP_CW := []Orientation{WU, UW, VW, VU, UW}
	STEP_CCW := []Orientation{WU, UV, WV, WU, UW}
	JUMP := []Orientation{VU, UV, WV, WU, UW}

	LAYOUTS := [][]Orientation{
		FAN, JUMP, STEP_CCW, STEP_CW, STEP_CCW, JUMP,
		STEP_CCW, STEP_CW, STEP_CW, STEP_CW, JUMP, JUMP,
	}

	rawOrigins := make([]Origin, 12)
	rawOrigins[0] = Origin{Axis: Spherical{0, 0}, Angle: 0, Quat: QUATERNIONS[0]}
	for i := 0; i < 5; i++ {
		a := float64(i) * TWO_PI_OVER_5
		rawOrigins[i+1] = Origin{Axis: Spherical{a, INTERHEDRAL_ANGLE}, Angle: PI_OVER_5, Quat: QUATERNIONS[i+1]}
		rawOrigins[(i+3)%5+6] = Origin{Axis: Spherical{a + PI_OVER_5, math.Pi - INTERHEDRAL_ANGLE}, Angle: PI_OVER_5, Quat: QUATERNIONS[(i+3)%5+6]}
	}
	rawOrigins[11] = Origin{Axis: Spherical{0, math.Pi}, Angle: 0, Quat: QUATERNIONS[11]}

	for newID, origID := range ORIGIN_ORDER {
		o := rawOrigins[origID]
		o.ID = uint8(newID)
		o.InverseQuat = [4]float64{-o.Quat[0], -o.Quat[1], -o.Quat[2], o.Quat[3]}
		o.Orientation = LAYOUTS[o.ID]
		o.FirstQuintant = QUINTANT_FIRST[o.ID]
		globalOrigins[newID] = o
	}
}

func initCRS() {
	var vertices []Cartesian
	add := func(v Cartesian) {
		lenV := math.Sqrt(v.X*v.X + v.Y*v.Y + v.Z*v.Z)
		if lenV != 0 {
			v = Cartesian{v.X / lenV, v.Y / lenV, v.Z / lenV}
		}
		for _, ex := range vertices {
			dx, dy, dz := v.X-ex.X, v.Y-ex.Y, v.Z-ex.Z
			if math.Sqrt(dx*dx+dy*dy+dz*dz) < 1e-5 {
				return
			}
		}
		vertices = append(vertices, v)
	}

	for _, o := range globalOrigins {
		add(toCartesian(o.Axis))
	}
	phiVert := math.Atan(DISTANCE_TO_VERTEX)
	phiMid := math.Atan(DISTANCE_TO_EDGE)

	for _, o := range globalOrigins {
		for i := 0; i < 5; i++ {
			tVert := float64(2*i+1) * math.Pi / 5.0
			tMid := float64(2*i) * math.Pi / 5.0
			add(transformQuat(toCartesian(Spherical{tVert + o.Angle, phiVert}), o.Quat))
			add(transformQuat(toCartesian(Spherical{tMid + o.Angle, phiMid}), o.Quat))
		}
	}
	globalCRS = vertices
}

func initDodecahedronCaches() {
	// Must initialize FaceTriangles first
	for i := 0; i < 10; i++ {
		globalFaceTriangles[i] = computeFaceTriangle(i, false, false)
		globalFaceTriangles[10+i] = computeFaceTriangle(i, true, false)
		globalFaceTriangles[20+i] = computeFaceTriangle(i, true, true)
	}
	for o := 0; o < 12; o++ {
		for i := 0; i < 10; i++ {
			globalSphericalTriangles[10*o+i] = computeSphericalTriangle(i, uint8(o), false)
			globalSphericalTriangles[120+10*o+i] = computeSphericalTriangle(i, uint8(o), true)
		}
	}
}

func initCap() {
	base := 2.0 * AUTHALIC_RADIUS_EARTH / math.Sqrt(15.0)
	cellRadii[0] = 2.0 * AUTHALIC_RADIUS_EARTH / math.Sqrt(3.0)
	for r := 1; r <= 30; r++ {
		cellRadii[r] = base / float64(uint64(1)<<(r-1))
	}
}

// ============================================================================
// Math & Geometric Operations
// ============================================================================

func toCartesian(s Spherical) Cartesian {
	sinPhi := math.Sin(s.Phi)
	return Cartesian{X: sinPhi * math.Cos(s.Theta), Y: sinPhi * math.Sin(s.Theta), Z: math.Cos(s.Phi)}
}

func toSpherical(c Cartesian) Spherical {
	r := math.Sqrt(c.X*c.X + c.Y*c.Y + c.Z*c.Z)
	return Spherical{Theta: math.Atan2(c.Y, c.X), Phi: math.Acos(c.Z / r)}
}

func toPolar(f Face) Polar {
	return Polar{Rho: math.Sqrt(f.X*f.X + f.Y*f.Y), Gamma: math.Atan2(f.Y, f.X)}
}

func toFace(p Polar) Face {
	return Face{X: p.Rho * math.Cos(p.Gamma), Y: p.Rho * math.Sin(p.Gamma)}
}

func transformQuat(v Cartesian, q [4]float64) Cartesian {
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
	return Cartesian{rx, ry, rz}
}

func normalizeCartesian(c Cartesian) Cartesian {
	l := math.Sqrt(c.X*c.X + c.Y*c.Y + c.Z*c.Z)
	if l == 0 {
		return c
	}
	return Cartesian{c.X / l, c.Y / l, c.Z / l}
}

func cross(a, b Cartesian) Cartesian {
	return Cartesian{a.Y*b.Z - a.Z*b.Y, a.Z*b.X - a.X*b.Z, a.X*b.Y - a.Y*b.X}
}

func dot(a, b Cartesian) float64        { return a.X*b.X + a.Y*b.Y + a.Z*b.Z }
func subtract(a, b Cartesian) Cartesian { return Cartesian{a.X - b.X, a.Y - b.Y, a.Z - b.Z} }
func slerp(a, b Cartesian, t float64) Cartesian {
	gamma := math.Acos(math.Max(-1.0, math.Min(1.0, dot(a, b))))
	if gamma < 1e-12 {
		return Cartesian{a.X + t*(b.X-a.X), a.Y + t*(b.Y-a.Y), a.Z + t*(b.Z-a.Z)}
	}
	wa := math.Sin((1.0-t)*gamma) / math.Sin(gamma)
	wb := math.Sin(t*gamma) / math.Sin(gamma)
	return Cartesian{a.X*wa + b.X*wb, a.Y*wa + b.Y*wb, a.Z*wa + b.Z*wb}
}

func vectorDifference(a, b Cartesian) float64 {
	mid := normalizeCartesian(Cartesian{a.X + b.X, a.Y + b.Y, a.Z + b.Z})
	d := math.Sqrt(cross(a, mid).X*cross(a, mid).X + cross(a, mid).Y*cross(a, mid).Y + cross(a, mid).Z*cross(a, mid).Z)
	if d < 1e-8 {
		return 0.5 * math.Sqrt((a.X-b.X)*(a.X-b.X)+(a.Y-b.Y)*(a.Y-b.Y)+(a.Z-b.Z)*(a.Z-b.Z))
	}
	return d
}

// ============================================================================
// Projections
// ============================================================================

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

func sphericalTriangleArea(a, b, c Cartesian) float64 {
	midA := normalizeCartesian(Cartesian{b.X + c.X, b.Y + c.Y, b.Z + c.Z})
	midB := normalizeCartesian(Cartesian{c.X + a.X, c.Y + a.Y, c.Z + a.Z})
	midC := normalizeCartesian(Cartesian{a.X + b.X, a.Y + b.Y, a.Z + b.Z})
	s := dot(midA, cross(midB, midC))
	s = math.Max(-1.0, math.Min(1.0, s))
	if math.Abs(s) < 1e-8 {
		return 2.0 * s
	}
	return math.Asin(s) * 2.0
}

func polyhedralForward(v Cartesian, sph SphericalTriangle, face FaceTriangle) Face {
	a, b, c := sph.A, sph.B, sph.C
	z := normalizeCartesian(subtract(v, a))
	ccd := cross(b, c)
	tbcd := dot(z, ccd)
	tacd := dot(a, ccd)
	p := normalizeCartesian(subtract(Cartesian{a.X * tbcd, a.Y * tbcd, a.Z * tbcd}, Cartesian{z.X * tacd, z.Y * tacd, z.Z * tacd}))

	h := vectorDifference(a, v) / vectorDifference(a, p)
	scaledArea := h / sphericalTriangleArea(a, b, c)

	b0 := 1.0 - h
	b1 := scaledArea * sphericalTriangleArea(a, p, c)
	b2 := scaledArea * sphericalTriangleArea(a, b, p)

	return Face{
		b0*face.A.X + b1*face.B.X + b2*face.C.X,
		b0*face.A.Y + b1*face.B.Y + b2*face.C.Y,
	}
}

func polyhedralInverse(f Face, face FaceTriangle, sph SphericalTriangle) Cartesian {
	a, b, c := sph.A, sph.B, sph.C
	d31x, d31y := face.A.X-face.C.X, face.A.Y-face.C.Y
	d23x, d23y := face.C.X-face.B.X, face.C.Y-face.B.Y
	d3px, d3py := f.X-face.C.X, f.Y-face.C.Y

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

func dodecahedronForward(sph Spherical, originID uint8) (Face, error) {
	if originID >= 12 {
		return Face{}, fmt.Errorf("invalid origin ID")
	}
	o := globalOrigins[originID]
	unproj := toCartesian(sph)
	out := transformQuat(unproj, o.InverseQuat)
	projSph := toSpherical(out)

	polar := Polar{Rho: math.Tan(projSph.Phi), Gamma: projSph.Theta}
	rotPolar := Polar{Rho: polar.Rho, Gamma: polar.Gamma - o.Angle}

	idx := int(math.Floor(rotPolar.Gamma/PI_OVER_5)) + 10
	fti := idx % 10

	beta := normalizeGamma(rotPolar.Gamma)
	d := toFace(Polar{rotPolar.Rho, beta}).X
	reflected := d > DISTANCE_TO_EDGE

	ftIdx := fti
	if reflected {
		ftIdx += 10
	}
	stIdx := int(originID)*10 + fti
	if reflected {
		stIdx += 120
	}

	return polyhedralForward(unproj, globalSphericalTriangles[stIdx], globalFaceTriangles[ftIdx]), nil
}

func dodecahedronInverse(f Face, originID uint8) (Spherical, error) {
	polar := toPolar(f)
	idx := int(math.Floor(polar.Gamma/PI_OVER_5)) + 10
	fti := idx % 10

	beta := normalizeGamma(polar.Gamma)
	d := toFace(Polar{polar.Rho, beta}).X
	reflected := d > DISTANCE_TO_EDGE

	ftIdx := fti
	if reflected {
		ftIdx += 10
	}
	stIdx := int(originID)*10 + fti
	if reflected {
		stIdx += 120
	}

	c := polyhedralInverse(f, globalFaceTriangles[ftIdx], globalSphericalTriangles[stIdx])
	return toSpherical(c), nil
}

func computeFaceTriangle(idx int, reflected, squashed bool) FaceTriangle {
	quintant := ((idx + 1) / 2) % 5
	baseRot := float64(quintant) * TWO_PI_OVER_5
	cosA, sinA := math.Cos(baseRot), math.Sin(baseRot)

	rot := func(f Face) Face { return Face{f.X*cosA - f.Y*sinA, f.X*sinA + f.Y*cosA} }
	vCent := rot(triangleVertices[0])
	vCorn1 := rot(triangleVertices[1])
	vCorn2 := rot(triangleVertices[2])
	vMid := Face{(vCorn1.X + vCorn2.X) / 2.0, (vCorn1.Y + vCorn2.Y) / 2.0}

	even := (idx % 2) == 0
	var a, b, c Face
	if even {
		a, b, c = vCent, vMid, vCorn1
	} else {
		a, b, c = vCent, vCorn2, vMid
	}

	if reflected {
		a = Face{-a.X, -a.Y}
		midpt := b
		if !even {
			midpt = c
		}
		scale := 2.0
		if squashed {
			scale = 1.0 + 1.0/math.Cos(INTERHEDRAL_ANGLE)
		}
		a = Face{a.X + midpt.X*scale, a.Y + midpt.Y*scale}
		return FaceTriangle{a, c, b}
	}
	return FaceTriangle{a, b, c}
}

func computeSphericalTriangle(idx int, originID uint8, reflected bool) SphericalTriangle {
	ftIdx := idx
	if reflected {
		ftIdx += 20
	}
	ft := globalFaceTriangles[ftIdx]
	o := globalOrigins[originID]

	var sv [3]Cartesian
	for i, f := range []Face{ft.A, ft.B, ft.C} {
		p := toPolar(f)
		c := toCartesian(Spherical{p.Gamma + o.Angle, math.Atan(p.Rho)})
		c = transformQuat(c, o.Quat)
		for _, v := range globalCRS {
			if math.Sqrt((c.X-v.X)*(c.X-v.X)+(c.Y-v.Y)*(c.Y-v.Y)+(c.Z-v.Z)*(c.Z-v.Z)) < 1e-5 {
				c = v
				break
			}
		}
		sv[i] = c
	}
	return SphericalTriangle{sv[0], sv[1], sv[2]}
}

// ============================================================================
// Hilbert / Lattice Math
// ============================================================================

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

func quaternaryToKj(n uint8, flips [2]int8) KJ {
	var p, q KJ
	if flips[0] == 1 && flips[1] == 1 {
		p, q = KJ{1, 0}, KJ{0, 1}
	} else if flips[0] == -1 && flips[1] == 1 {
		p, q = KJ{0, -1}, KJ{-1, 0}
	} else if flips[0] == 1 && flips[1] == -1 {
		p, q = KJ{0, 1}, KJ{1, 0}
	} else {
		p, q = KJ{-1, 0}, KJ{0, -1}
	}
	switch n {
	case 0:
		return KJ{0, 0}
	case 1:
		return p
	case 2:
		return KJ{q.X + p.X, q.Y + p.Y}
	case 3:
		return KJ{q.X + 2*p.X, q.Y + 2*p.Y}
	}
	return KJ{}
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

func shiftDigits(digits []uint8, i int, flips [2]int8, invertJ bool, pattern *[8]int) {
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
	dst := pattern[src]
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

	pattern := &PATTERN_REVERSED
	if flipIJ {
		pattern = &PATTERN_FLIPPED_REVERSED
	}

	for i := 0; i < res; i++ {
		nextFlips := quaternaryToFlips(digits[i])
		flips[0] *= nextFlips[0]
		flips[1] *= nextFlips[1]
		shiftDigits(digits, i, flips, invertJ, pattern)
	}

	var out uint64
	for i := res - 1; i >= 0; i-- {
		out += uint64(digits[i]) << (2 * i)
	}
	return out
}

func sToAnchorInternal(s uint64, res int, invertJ, flipIJ bool) Anchor {
	var digits []uint8
	for in := s; in > 0 || len(digits) < res; in >>= 2 {
		digits = append(digits, uint8(in%4))
	}
	flips := [2]int8{1, 1}
	pattern := &PATTERN
	if flipIJ {
		pattern = &PATTERN_FLIPPED
	}
	for i := len(digits) - 1; i >= 0; i-- {
		shiftDigits(digits, i, flips, invertJ, pattern)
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
	return Anchor{Q: q, Offset: IJ{ox - oy, oy}, Flips: flips}
}

// ============================================================================
// Core Logic
// ============================================================================

func GetResolution(index uint64) int {
	if index == 0 {
		return -1
	}
	if (index&1) != 0 || (index&0b111) == 0b100 || (index&0b11111) == 0b10000 {
		return MAX_RESOLUTION
	}
	res := MAX_RESOLUTION - 1
	shifted := index >> 1
	if shifted == 0 {
		return -1
	}
	for res > -1 && (shifted&1) == 0 {
		res--
		if res < FIRST_HILBERT_RESOLUTION {
			shifted >>= 1
		} else {
			shifted >>= 2
		}
	}
	return res
}

func Serialize(cell A5Cell) (uint64, error) {
	if cell.Resolution > MAX_RESOLUTION {
		return 0, fmt.Errorf("resolution %d too large", cell.Resolution)
	}
	if cell.Resolution == -1 {
		return WORLD_CELL, nil
	}

	quintantShift := uint32(HILBERT_START_BIT)
	r := uint32(cell.Resolution) + 1
	if cell.Resolution >= FIRST_HILBERT_RESOLUTION {
		r = 2*uint32(cell.Resolution-FIRST_HILBERT_RESOLUTION+1) + 1
	}

	origin := globalOrigins[cell.OriginID]
	segmentN := (cell.Segment + 5 - origin.FirstQuintant) % 5

	var index uint64
	if cell.Resolution == 0 {
		index = uint64(cell.OriginID) << quintantShift
	} else {
		quintant := 5*int(cell.OriginID) + segmentN
		if cell.Resolution == MAX_RESOLUTION {
			var qVal int
			if quintant <= 31 {
				quintantShift = HILBERT_START_BIT + 1
				qVal = quintant
			} else if quintant <= 39 {
				quintantShift = HILBERT_START_BIT + 3
				qVal = quintant - 32
			} else if quintant <= 41 {
				quintantShift = HILBERT_START_BIT + 5
				qVal = quintant - 40
			} else {
				return Serialize(A5Cell{cell.OriginID, cell.Segment, cell.S >> 2, MAX_RESOLUTION - 1})
			}
			index = uint64(qVal) << quintantShift
		} else {
			index = uint64(quintant) << quintantShift
		}
	}

	if cell.Resolution >= FIRST_HILBERT_RESOLUTION {
		hb := 2 * uint32(cell.Resolution-FIRST_HILBERT_RESOLUTION+1)
		if cell.S >= (uint64(1) << hb) {
			return 0, fmt.Errorf("S %d too large", cell.S)
		}
		index += cell.S << (quintantShift - hb)
	}
	index |= 1 << (quintantShift - r)
	return index, nil
}

func Deserialize(index uint64) (A5Cell, error) {
	res := GetResolution(index)
	if res == -1 {
		return A5Cell{0, 0, 0, -1}, nil
	}
	qShift := uint32(HILBERT_START_BIT)
	qOffset := 0
	if res == MAX_RESOLUTION {
		mb := uint32(5)
		if index&1 != 0 {
			mb = 1
		} else if index&0b100 != 0 {
			mb = 3
		}
		qShift = HILBERT_START_BIT + mb
		if mb == 3 {
			qOffset = 32
		} else if mb == 5 {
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
		seg = (topBits + globalOrigins[oid].FirstQuintant) % 5
	}
	if res < FIRST_HILBERT_RESOLUTION {
		return A5Cell{oid, seg, 0, res}, nil
	}
	hb := 2 * uint32(res-FIRST_HILBERT_RESOLUTION+1)
	s := (index & ((1 << qShift) - 1)) >> (qShift - hb)
	return A5Cell{oid, seg, s, res}, nil
}

// ============================================================================
// Public API Methods (Using simplefeatures)
// ============================================================================

// CellArea returns the area of a cell at a given resolution in square meters.
func CellArea(resolution int) float64 {
	switch resolution {
	case -1:
		return AUTHALIC_AREA_EARTH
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
	return AUTHALIC_AREA_EARTH / float64(GetNumCells(resolution))
}

func GetNumCells(resolution int) uint64 {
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

// LonLatToCell converts a geom.XY (representing longitude, latitude in degrees) to an A5 cell ID.
func LonLatToCell(pt geom.XY, resolution int) (uint64, error) {
	if resolution == -1 {
		return WORLD_CELL, nil
	}
	lonlat := LonLat{pt.X, pt.Y}

	estimateFunc := func(ll LonLat, res int) (A5Cell, error) {
		sph := fromLonLat(ll)
		var nearest *Origin
		minD := math.Inf(1)
		for i := range globalOrigins {
			o := &globalOrigins[i]
			d := haversine(sph, o.Axis)
			if d < minD {
				minD = d
				nearest = o
			}
		}
		dFace, _ := dodecahedronForward(sph, nearest.ID)
		polar := toPolar(dFace)
		quintant := int(math.Floor(polar.Gamma/TWO_PI_OVER_5)+5) % 5

		isCw := isLayoutClockwise(nearest.Orientation)
		step := 1
		if isCw {
			step = -1
		}
		fr := (quintant + 5 - nearest.FirstQuintant) % 5
		fr2 := (step*fr + 5) % 5
		orient := nearest.Orientation[fr2]
		seg := (nearest.FirstQuintant + fr2) % 5

		if res < FIRST_HILBERT_RESOLUTION {
			return A5Cell{nearest.ID, seg, 0, res}, nil
		}
		if quintant != 0 {
			a := -2.0 * PI_OVER_5 * float64(quintant)
			ca, sa := math.Cos(a), math.Sin(a)
			dFace = Face{ca*dFace.X - sa*dFace.Y, sa*dFace.X + ca*dFace.Y}
		}
		sf := math.Pow(2.0, float64(1+res-FIRST_HILBERT_RESOLUTION))
		dFace = Face{dFace.X * sf, dFace.Y * sf}
		ij := Face{
			basisInverseMat[0]*dFace.X + basisInverseMat[1]*dFace.Y,
			basisInverseMat[2]*dFace.X + basisInverseMat[3]*dFace.Y,
		}

		rev := orient == VU || orient == WU || orient == VW
		invJ := orient == WV || orient == VW
		flip := orient == WU || orient == UW
		u, v := ij.X, ij.Y
		if flip {
			u, v = v, u
		}
		if invJ {
			v = float64(uint64(1)<<(res-FIRST_HILBERT_RESOLUTION+1)) - (u + v)
		}
		s := ijToSInternal(u, v, invJ, flip, res-FIRST_HILBERT_RESOLUTION+1)
		if rev {
			s = (1 << (2 * (res - FIRST_HILBERT_RESOLUTION + 1))) - s - 1
		}
		return A5Cell{nearest.ID, seg, s, res}, nil
	}

	if resolution < FIRST_HILBERT_RESOLUTION {
		est, err := estimateFunc(lonlat, resolution)
		if err != nil {
			return 0, err
		}
		return Serialize(est)
	}

	samples := []LonLat{lonlat}
	scale := 50.0 / math.Pow(2.0, float64(1+resolution-FIRST_HILBERT_RESOLUTION))
	for i := 0; i < 25; i++ {
		r := (float64(i) / 25.0) * scale
		samples = append(samples, LonLat{
			Lon: lonlat.Lon + math.Cos(float64(i))*r,
			Lat: lonlat.Lat + math.Sin(float64(i))*r,
		})
	}

	type Hit struct {
		C A5Cell
		D float64
	}
	var hits []Hit
	seen := make(map[uint64]bool)

	for _, s := range samples {
		est, err := estimateFunc(s, resolution)
		if err != nil {
			return 0, err
		}
		k, _ := Serialize(est)
		if !seen[k] {
			seen[k] = true
			d, err := containsPoint(est, lonlat)
			if err != nil {
				return 0, err
			}
			if d > 0 {
				return k, nil
			}
			hits = append(hits, Hit{est, d})
		}
	}
	sort.Slice(hits, func(i, j int) bool { return hits[i].D > hits[j].D })
	return Serialize(hits[0].C)
}

// CellToLonLat returns the center of the cell as a geom.XY point in degrees.
func CellToLonLat(cellID uint64) (geom.XY, error) {
	if cellID == WORLD_CELL {
		return geom.XY{0, 0}, nil
	}
	c, err := Deserialize(cellID)
	if err != nil {
		return geom.XY{}, err
	}

	pent, err := getPentagon(c)
	if err != nil {
		return geom.XY{}, err
	}
	sumX, sumY := 0.0, 0.0
	for _, v := range pent.Vertices {
		sumX += v.X
		sumY += v.Y
	}
	n := float64(len(pent.Vertices))
	faceCent := Face{sumX / n, sumY / n}

	sph, err := dodecahedronInverse(faceCent, c.OriginID)
	if err != nil {
		return geom.XY{}, err
	}
	ll := toLonLat(sph)
	return geom.XY{X: ll.Lon, Y: ll.Lat}, nil
}

// CellToBoundary returns the spatial boundary of the cell as a simplefeatures geom.Polygon.
// segments defines interpolation density (pass 0 for default resolution-based interpolation).
func CellToBoundary(cellID uint64, segments int) (geom.Polygon, error) {
	if cellID == WORLD_CELL {
		return geom.Polygon{}, fmt.Errorf("WORLD_CELL is unbounded")
	}
	c, err := Deserialize(cellID)
	if err != nil {
		return geom.Polygon{}, err
	}

	if segments <= 0 {
		segments = 1
		maxP := 6 - c.Resolution
		if maxP > 0 {
			segments = 1 << maxP
		}
	}

	pent, err := getPentagon(c)
	if err != nil {
		return geom.Polygon{}, err
	}

	var split []Face
	if segments > 1 {
		nv := len(pent.Vertices)
		for i := 0; i < nv; i++ {
			v1, v2 := pent.Vertices[i], pent.Vertices[(i+1)%nv]
			split = append(split, v1)
			for j := 1; j < segments; j++ {
				t := float64(j) / float64(segments)
				split = append(split, Face{v1.X + t*(v2.X-v1.X), v1.Y + t*(v2.Y-v1.Y)})
			}
		}
	} else {
		split = pent.Vertices
	}

	var lls []LonLat
	for _, v := range split {
		sph, _ := dodecahedronInverse(v, c.OriginID)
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

func getPentagon(c A5Cell) (PentagonShape, error) {
	o := globalOrigins[c.OriginID]
	step := 1
	if isLayoutClockwise(o.Orientation) {
		step = -1
	}
	fr := (c.Segment + 5 - o.FirstQuintant) % 5
	so := (step * fr) % 5
	q := (o.FirstQuintant + so) % 5
	if so < 0 {
		q = (o.FirstQuintant + 5 - (-so)%5) % 5
	}
	orient := o.Orientation[fr]

	if c.Resolution == FIRST_HILBERT_RESOLUTION-1 {
		var r [5]Face
		ang := float64(q) * TWO_PI_OVER_5
		cosA, sinA := math.Cos(ang), math.Sin(ang)
		for i := 0; i < 3; i++ {
			f := triangleVertices[i]
			r[i] = Face{f.X*cosA - f.Y*sinA, f.X*sinA + f.Y*cosA}
		}
		return PentagonShape{r[:3]}, nil
	} else if c.Resolution == FIRST_HILBERT_RESOLUTION-2 {
		var r [5]Face
		v := triangleVertices[1]
		for i := 0; i < 5; i++ {
			ang := float64(i) * TWO_PI_OVER_5
			r[4-i] = Face{v.X*math.Cos(ang) - v.Y*math.Sin(ang), v.X*math.Sin(ang) + v.Y*math.Cos(ang)}
		}
		return PentagonShape{r[:]}, nil
	}

	hRes := c.Resolution - FIRST_HILBERT_RESOLUTION + 1
	rev := orient == VU || orient == WU || orient == VW
	invJ := orient == WV || orient == VW
	flip := orient == WU || orient == UW

	sIn := c.S
	if rev {
		sIn = (1 << (2 * hRes)) - sIn - 1
	}
	anc := sToAnchorInternal(sIn, hRes, invJ, flip)
	if flip {
		anc.Offset = IJ{anc.Offset.Y, anc.Offset.X}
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

	p := make([]Face, 5)
	copy(p, pentagonVertices)

	if anc.Flips[0] == 1 && anc.Flips[1] == -1 {
		for i := range p {
			p[i] = Face{-p[i].X, -p[i].Y}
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
			p[i] = Face{-p[i].X, -p[i].Y}
		}
	} else if anc.Flips[0] == -1 {
		for i := range p {
			p[i] = Face{p[i].X - basisMat[1], p[i].Y - basisMat[3]}
		}
	} else if anc.Flips[1] == -1 {
		for i := range p {
			p[i] = Face{p[i].X + basisMat[1], p[i].Y + basisMat[3]}
		}
	}

	ang := float64(q) * TWO_PI_OVER_5
	cosA, sinA := math.Cos(ang), math.Sin(ang)
	for i := range p {
		nx := (p[i].X + tx) * sf
		ny := (p[i].Y + ty) * sf
		p[i] = Face{nx*cosA - ny*sinA, nx*sinA + ny*cosA}
	}
	return PentagonShape{p}, nil
}

func containsPoint(c A5Cell, ll LonLat) (float64, error) {
	sph := fromLonLat(ll)
	dFace, _ := dodecahedronForward(sph, c.OriginID)
	pent, err := getPentagon(c)
	if err != nil {
		return -1, err
	}

	dMax := 1.0
	n := len(pent.Vertices)
	for i := 0; i < n; i++ {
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

// ============================================================================
// Helpers
// ============================================================================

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
