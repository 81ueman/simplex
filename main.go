package main

import (
	"fmt"
	"strings"

	"github.com/81ueman/simplex/complex"
	"github.com/81ueman/simplex/homology"
)

func main() {
	fmt.Println("Simplicial Homology Computation Examples")
	fmt.Println("=========================================\n")

	examples := []struct {
		name    string
		builder func() *complex.SimplicialComplex
	}{
		{"Point", func() *complex.SimplicialComplex { return complex.BuildSimplex(0) }},
		{"Interval [0,1]", func() *complex.SimplicialComplex { return complex.BuildSimplex(1) }},
		{"Triangle", func() *complex.SimplicialComplex { return complex.BuildSimplex(2) }},
		{"Circle S¹", func() *complex.SimplicialComplex { return complex.BuildCircle(6) }},
		{"Sphere S²", func() *complex.SimplicialComplex { return complex.BuildSphere(2) }},
		{"Torus T²", func() *complex.SimplicialComplex { return complex.BuildTorus() }},
		{"Projective Plane RP²", func() *complex.SimplicialComplex { return complex.BuildProjectivePlane() }},
	}

	for _, ex := range examples {
		fmt.Printf("Computing homology of: %s\n", ex.name)
		fmt.Println(strings.Repeat("-", 40))

		sc := ex.builder()
		result := homology.ComputeHomology(sc)

		fmt.Print(result.String())
		fmt.Println()
	}
}

