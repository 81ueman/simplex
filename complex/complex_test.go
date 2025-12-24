package complex

import (
	"testing"

	"github.com/81ueman/simplex/simplex"
)

func TestNew(t *testing.T) {
	sc := New()

	if sc.MaxDimension() != -1 {
		t.Errorf("Empty complex should have MaxDimension -1, got %d", sc.MaxDimension())
	}

	if sc.NumSimplices(0) != 0 {
		t.Error("Empty complex should have no vertices")
	}
}

func TestAddSimplex(t *testing.T) {
	sc := New()

	// Add a triangle
	tri := simplex.NewSimplex([]simplex.Vertex{0, 1, 2})
	err := sc.AddSimplex(tri)
	if err != nil {
		t.Fatalf("AddSimplex failed: %v", err)
	}

	// Should have 3 vertices, 3 edges, 1 face
	if sc.NumSimplices(0) != 3 {
		t.Errorf("Expected 3 vertices, got %d", sc.NumSimplices(0))
	}

	if sc.NumSimplices(1) != 3 {
		t.Errorf("Expected 3 edges, got %d", sc.NumSimplices(1))
	}

	if sc.NumSimplices(2) != 1 {
		t.Errorf("Expected 1 triangle, got %d", sc.NumSimplices(2))
	}

	if sc.MaxDimension() != 2 {
		t.Errorf("Expected MaxDimension 2, got %d", sc.MaxDimension())
	}
}

func TestAddSimplexIdempotent(t *testing.T) {
	sc := New()

	tri := simplex.NewSimplex([]simplex.Vertex{0, 1, 2})

	// Add the same simplex twice
	sc.AddSimplex(tri)
	sc.AddSimplex(tri)

	// Should still have only 3 vertices, 3 edges, 1 triangle
	if sc.NumSimplices(0) != 3 {
		t.Errorf("Expected 3 vertices, got %d", sc.NumSimplices(0))
	}

	if sc.NumSimplices(1) != 3 {
		t.Errorf("Expected 3 edges, got %d", sc.NumSimplices(1))
	}

	if sc.NumSimplices(2) != 1 {
		t.Errorf("Expected 1 triangle, got %d", sc.NumSimplices(2))
	}
}

func TestIndex(t *testing.T) {
	sc := New()

	v0 := simplex.NewSimplex([]simplex.Vertex{0})
	v1 := simplex.NewSimplex([]simplex.Vertex{1})

	sc.AddSimplex(v0)
	sc.AddSimplex(v1)

	idx0, ok0 := sc.Index(v0)
	if !ok0 {
		t.Error("Vertex 0 should be in the complex")
	}

	idx1, ok1 := sc.Index(v1)
	if !ok1 {
		t.Error("Vertex 1 should be in the complex")
	}

	if idx0 == idx1 {
		t.Error("Different vertices should have different indices")
	}

	// Check index for non-existent simplex
	v2 := simplex.NewSimplex([]simplex.Vertex{2})
	_, ok2 := sc.Index(v2)
	if ok2 {
		t.Error("Vertex 2 should not be in the complex")
	}
}

func TestIsValid(t *testing.T) {
	sc := New()

	// Add a triangle
	tri := simplex.NewSimplex([]simplex.Vertex{0, 1, 2})
	sc.AddSimplex(tri)

	if !sc.IsValid() {
		t.Error("Complex should be valid after AddSimplex")
	}
}

func TestEulerCharacteristic(t *testing.T) {
	tests := []struct {
		name     string
		complex  *SimplicialComplex
		expected int
	}{
		{
			name:     "empty complex",
			complex:  New(),
			expected: 0,
		},
		{
			name:     "single vertex",
			complex:  BuildSimplex(0),
			expected: 1,
		},
		{
			name:     "edge",
			complex:  BuildSimplex(1),
			expected: 1, // 2 vertices - 1 edge = 1
		},
		{
			name:     "triangle",
			complex:  BuildSimplex(2),
			expected: 1, // 3 vertices - 3 edges + 1 face = 1
		},
		{
			name:     "tetrahedron",
			complex:  BuildSimplex(3),
			expected: 1, // 4 - 6 + 4 - 1 = 1
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			chi := tt.complex.EulerCharacteristic()
			if chi != tt.expected {
				t.Errorf("EulerCharacteristic() = %d, want %d", chi, tt.expected)
			}
		})
	}
}

func TestBuildSimplex(t *testing.T) {
	tests := []struct {
		n        int
		vertices int
		edges    int
	}{
		{n: 0, vertices: 1, edges: 0}, // Point
		{n: 1, vertices: 2, edges: 1}, // Edge
		{n: 2, vertices: 3, edges: 3}, // Triangle
		{n: 3, vertices: 4, edges: 6}, // Tetrahedron
	}

	for _, tt := range tests {
		t.Run("", func(t *testing.T) {
			sc := BuildSimplex(tt.n)

			if sc.NumSimplices(0) != tt.vertices {
				t.Errorf("n=%d: expected %d vertices, got %d", tt.n, tt.vertices, sc.NumSimplices(0))
			}

			if sc.NumSimplices(1) != tt.edges {
				t.Errorf("n=%d: expected %d edges, got %d", tt.n, tt.edges, sc.NumSimplices(1))
			}

			if sc.MaxDimension() != tt.n {
				t.Errorf("n=%d: expected MaxDimension %d, got %d", tt.n, tt.n, sc.MaxDimension())
			}
		})
	}
}

func TestBuildSphere(t *testing.T) {
	tests := []struct {
		name      string
		n         int
		maxDim    int
		numMaxDim int
	}{
		{
			name:      "S^0 (two points)",
			n:         0,
			maxDim:    0,
			numMaxDim: 2,
		},
		{
			name:      "S^1 (circle as triangle boundary)",
			n:         1,
			maxDim:    1,
			numMaxDim: 3,
		},
		{
			name:      "S^2 (tetrahedron boundary)",
			n:         2,
			maxDim:    2,
			numMaxDim: 4,
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			sc := BuildSphere(tt.n)

			if sc.MaxDimension() != tt.maxDim {
				t.Errorf("MaxDimension = %d, want %d", sc.MaxDimension(), tt.maxDim)
			}

			if sc.NumSimplices(tt.maxDim) != tt.numMaxDim {
				t.Errorf("Num %d-simplices = %d, want %d",
					tt.maxDim, sc.NumSimplices(tt.maxDim), tt.numMaxDim)
			}

			if !sc.IsValid() {
				t.Error("Sphere complex should be valid")
			}
		})
	}
}

func TestBuildTorus(t *testing.T) {
	torus := BuildTorus()

	// Check it was constructed
	if torus.MaxDimension() != 2 {
		t.Errorf("Torus should be 2-dimensional, got %d", torus.MaxDimension())
	}

	if !torus.IsValid() {
		t.Error("Torus complex should be valid")
	}

	// Torus should have Euler characteristic 0
	chi := torus.EulerCharacteristic()
	if chi != 0 {
		t.Errorf("Torus Euler characteristic should be 0, got %d", chi)
	}

	// Should have 9 vertices
	if torus.NumVertices() != 9 {
		t.Errorf("Torus should have 9 vertices, got %d", torus.NumVertices())
	}

	// Should have 18 triangles (2 per square in 3x3 grid)
	if torus.NumSimplices(2) != 18 {
		t.Errorf("Torus should have 18 triangles, got %d", torus.NumSimplices(2))
	}
}

func TestBuildCircle(t *testing.T) {
	circle := BuildCircle(6)

	if circle.MaxDimension() != 1 {
		t.Errorf("Circle should be 1-dimensional, got %d", circle.MaxDimension())
	}

	if circle.NumSimplices(0) != 6 {
		t.Errorf("Circle should have 6 vertices, got %d", circle.NumSimplices(0))
	}

	if circle.NumSimplices(1) != 6 {
		t.Errorf("Circle should have 6 edges, got %d", circle.NumSimplices(1))
	}

	// Circle has χ = 0
	if circle.EulerCharacteristic() != 0 {
		t.Errorf("Circle Euler characteristic should be 0, got %d", circle.EulerCharacteristic())
	}
}

func TestBuildProjectivePlane(t *testing.T) {
	rp2 := BuildProjectivePlane()

	if rp2.MaxDimension() != 2 {
		t.Errorf("RP^2 should be 2-dimensional, got %d", rp2.MaxDimension())
	}

	if !rp2.IsValid() {
		t.Error("RP^2 complex should be valid")
	}

	// RP^2 has Euler characteristic 1
	chi := rp2.EulerCharacteristic()
	if chi != 1 {
		t.Errorf("RP^2 Euler characteristic should be 1, got %d", chi)
	}

	// Should have 6 vertices and 10 triangles
	if rp2.NumVertices() != 6 {
		t.Errorf("RP^2 should have 6 vertices, got %d", rp2.NumVertices())
	}

	if rp2.NumSimplices(2) != 10 {
		t.Errorf("RP^2 should have 10 triangles, got %d", rp2.NumSimplices(2))
	}
}

func TestBuildFromFacets(t *testing.T) {
	// Build a complex from two triangles sharing an edge
	tri1 := simplex.NewSimplex([]simplex.Vertex{0, 1, 2})
	tri2 := simplex.NewSimplex([]simplex.Vertex{1, 2, 3})

	sc := BuildFromFacets([]simplex.Simplex{tri1, tri2})

	// Should have 4 vertices
	if sc.NumVertices() != 4 {
		t.Errorf("Expected 4 vertices, got %d", sc.NumVertices())
	}

	// Should have 2 triangles
	if sc.NumSimplices(2) != 2 {
		t.Errorf("Expected 2 triangles, got %d", sc.NumSimplices(2))
	}

	// Should have 5 edges
	if sc.NumSimplices(1) != 5 {
		t.Errorf("Expected 5 edges, got %d", sc.NumSimplices(1))
	}

	if !sc.IsValid() {
		t.Error("Complex should be valid")
	}
}

func TestBuildDisjointUnion(t *testing.T) {
	// Create two separate triangles
	tri1 := BuildSimplex(2)
	tri2 := BuildSimplex(2)

	union := BuildDisjointUnion(tri1, tri2)

	// Should have 6 vertices (3 from each triangle)
	if union.NumVertices() != 6 {
		t.Errorf("Expected 6 vertices, got %d", union.NumVertices())
	}

	// Should have 2 triangles
	if union.NumSimplices(2) != 2 {
		t.Errorf("Expected 2 triangles, got %d", union.NumSimplices(2))
	}

	// Should have 6 edges (3 from each triangle)
	if union.NumSimplices(1) != 6 {
		t.Errorf("Expected 6 edges, got %d", union.NumSimplices(1))
	}

	// Euler characteristic should be 2 (sum of two triangles)
	if union.EulerCharacteristic() != 2 {
		t.Errorf("Expected Euler characteristic 2, got %d", union.EulerCharacteristic())
	}
}
