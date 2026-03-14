# A5 Go - Global Pentagonal Geospatial Index

A native Go port of the [A5](https://a5geo.org) Discrete Global Grid System (DGGS) that partitions the world into equal-area pentagonal cells.

It's an AI assisted port using Gemin Pro 3.1 and GLM 5.
This code is reusing tests & fixtures from the [Rust Port](https://github.com/felixpalmer/a5-rs) from Felix Palmer.

The API slightly diverge to be a bit more Goish.

## Installation

```bash
go get github.com/akhenakh/a5-go
```

## Usage

### Convert Lat/Lng to Cell

```go
package main

import (
    "fmt"
    
    "github.com/akhenakh/a5-go"
)

func main() {
    lat, lon := 37.7749, -122.4194  // San Francisco
    resolution := 10
    
    cell, err := a5.FromLatLng(lat, lon, resolution)
    if err != nil {
        panic(err)
    }
    
    fmt.Printf("Cell ID: %s\n", cell.String())  // Hex string
    fmt.Printf("Cell uint64: %d\n", uint64(cell))
}
```

### Convert Lat/Lng to Cell (with geom package)

```go
package main

import (
    "fmt"
    
    "github.com/akhenakh/a5-go"
    "github.com/peterstace/simplefeatures/geom"
)

func main() {
    lon, lat := -122.4194, 37.7749  // San Francisco
    resolution := 10
    
    cell, _:= a5.FromPoint(geom.XY{X: lon, Y: lat}, resolution)
    
    fmt.Printf("Cell ID: %s\n", cell.String())
}
```

### Convert Cell to Lat/Lng

```go
// Get the center point of a cell
center, _:= cell.Center()
fmt.Printf("Center: lon=%f, lat=%f\n", center.X, center.Y)

// Get the boundary polygon
boundary, _:= cell.Boundary(0)
// boundary is a geom.Polygon
```

### Parse Cell from String

```go
cell := a5.CellFromString("8a283082a080000")
if cell.IsValid() {
    fmt.Println("Valid cell")
}
```

## API

- `FromLatLng(lat, lng float64, resolution int) (Cell, error)` - Convert lat/lng to cell (no geom dependency)
- `FromPoint(pt geom.XY, resolution int) (Cell, error)` - Convert lon/lat to cell
- `cell.Center() (geom.XY, error)` - Get cell center point
- `cell.Boundary(segments int) (geom.Polygon, error)` - Get cell boundary
- `cell.Resolution() int` - Get cell resolution
- `cell.Area() float64` - Get cell area in m²
- `cell.String() string` - Get hex string representation
- `CellFromString(s string) Cell` - Parse cell from hex string
- `cell.IsValid() bool` - Check if cell is valid

## License

Apache 2.0
