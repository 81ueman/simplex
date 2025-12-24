package complex

import (
	"github.com/81ueman/simplex/simplex"
)

// BuildFromFacets constructs a simplicial complex from maximal simplices (facets).
// Automatically adds all faces of the given simplices.
func BuildFromFacets(facets []simplex.Simplex) *SimplicialComplex {
	sc := New()
	for _, facet := range facets {
		sc.AddSimplex(facet)
	}
	return sc
}

// BuildSimplex constructs an n-simplex (and all its faces).
// For example, BuildSimplex(2) creates a triangle with vertices [0,1,2].
func BuildSimplex(n int) *SimplicialComplex {
	vertices := make([]simplex.Vertex, n+1)
	for i := 0; i <= n; i++ {
		vertices[i] = simplex.Vertex(i)
	}

	sc := New()
	s := simplex.NewSimplex(vertices)
	sc.AddSimplex(s)
	return sc
}

// BuildSphere constructs an n-sphere as the boundary of an (n+1)-simplex.
// For example:
// - BuildSphere(0) creates S⁰ (two points)
// - BuildSphere(1) creates S¹ (circle as triangle boundary)
// - BuildSphere(2) creates S² (sphere as tetrahedron boundary)
func BuildSphere(n int) *SimplicialComplex {
	if n < 0 {
		// Empty complex for negative dimensions
		return New()
	}

	// Create an (n+1)-simplex
	vertices := make([]simplex.Vertex, n+2)
	for i := 0; i <= n+1; i++ {
		vertices[i] = simplex.Vertex(i)
	}

	fullSimplex := simplex.NewSimplex(vertices)

	// The boundary is all n-dimensional faces
	sc := New()
	faces := fullSimplex.Faces()
	for _, face := range faces {
		sc.AddSimplex(face)
	}

	return sc
}

// BuildTorus constructs a minimal triangulation of the torus.
// This uses the standard triangulation with 9 vertices.
func BuildTorus() *SimplicialComplex {
	sc := New()

	// Standard minimal triangulation of torus with 9 vertices, 18 triangles
	// Using identification on a 3x3 grid with periodic boundary conditions
	// Vertices labeled 0-8 in a 3x3 grid:
	// 0 1 2
	// 3 4 5
	// 6 7 8

	// Helper to convert (i,j) coordinates to vertex index with periodicity
	vertex := func(i, j int) simplex.Vertex {
		return simplex.Vertex((i%3)*3 + (j % 3))
	}

	// Add all triangles in the grid
	for i := 0; i < 3; i++ {
		for j := 0; j < 3; j++ {
			// Each square gets two triangles
			v00 := vertex(i, j)
			v10 := vertex(i+1, j)
			v01 := vertex(i, j+1)
			v11 := vertex(i+1, j+1)

			// Lower triangle
			tri1 := simplex.NewSimplex([]simplex.Vertex{v00, v10, v01})
			sc.AddSimplex(tri1)

			// Upper triangle
			tri2 := simplex.NewSimplex([]simplex.Vertex{v10, v11, v01})
			sc.AddSimplex(tri2)
		}
	}

	return sc
}

// BuildCircle constructs a circle (1-sphere) as a simple triangulation.
// Creates a circle with n vertices.
func BuildCircle(n int) *SimplicialComplex {
	if n < 3 {
		n = 3 // Minimum 3 vertices for a circle
	}

	sc := New()

	// Create edges forming a cycle
	for i := 0; i < n; i++ {
		v1 := simplex.Vertex(i)
		v2 := simplex.Vertex((i + 1) % n)
		edge := simplex.NewSimplex([]simplex.Vertex{v1, v2})
		sc.AddSimplex(edge)
	}

	return sc
}

// BuildProjectivePlane constructs the real projective plane RP².
// Uses a minimal triangulation with 6 vertices and 10 triangles.
func BuildProjectivePlane() *SimplicialComplex {
	sc := New()

	// Minimal triangulation of RP² (6 vertices, 10 triangles)
	// Based on the cross-cap model
	// Reference: Computational Topology book

	triangles := [][]simplex.Vertex{
		{0, 1, 2},
		{0, 2, 3},
		{0, 3, 4},
		{0, 4, 5},
		{0, 5, 1},
		{1, 2, 4},
		{2, 3, 5},
		{3, 4, 1},
		{4, 5, 2},
		{5, 1, 3},
	}

	for _, verts := range triangles {
		tri := simplex.NewSimplex(verts)
		sc.AddSimplex(tri)
	}

	return sc
}

// BuildInterval constructs an interval [0,1] as a 1-simplex (edge).
func BuildInterval() *SimplicialComplex {
	sc := New()
	edge := simplex.NewSimplex([]simplex.Vertex{0, 1})
	sc.AddSimplex(edge)
	return sc
}

// BuildDisjointUnion creates the disjoint union of two complexes.
// Vertices in the second complex are offset to avoid collisions.
func BuildDisjointUnion(c1, c2 *SimplicialComplex) *SimplicialComplex {
	sc := New()

	// Add all simplices from first complex
	for dim := 0; dim <= c1.MaxDimension(); dim++ {
		for _, s := range c1.Simplices(dim) {
			sc.AddSimplex(s)
		}
	}

	// Find offset for second complex vertices
	offset := simplex.Vertex(0)
	if c1.NumVertices() > 0 {
		// Find maximum vertex in c1
		maxVertex := simplex.Vertex(0)
		for _, v := range c1.Simplices(0) {
			verts := v.Vertices()
			if len(verts) > 0 && verts[0] > maxVertex {
				maxVertex = verts[0]
			}
		}
		offset = maxVertex + 1
	}

	// Add all simplices from second complex with offset vertices
	for dim := 0; dim <= c2.MaxDimension(); dim++ {
		for _, s := range c2.Simplices(dim) {
			verts := s.Vertices()
			offsetVerts := make([]simplex.Vertex, len(verts))
			for i, v := range verts {
				offsetVerts[i] = v + offset
			}
			offsetSimplex := simplex.NewSimplex(offsetVerts)
			sc.AddSimplex(offsetSimplex)
		}
	}

	return sc
}
