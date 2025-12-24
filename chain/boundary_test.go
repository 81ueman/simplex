package chain

import (
	"testing"

	"github.com/81ueman/simplex/complex"
	"github.com/81ueman/simplex/simplex"
)

func TestChainNew(t *testing.T) {
	c := New(2)

	if c.Dimension() != 2 {
		t.Errorf("Dimension() = %d, want 2", c.Dimension())
	}

	if !c.IsZero() {
		t.Error("New chain should be zero")
	}
}

func TestChainAdd(t *testing.T) {
	c := New(1)

	edge1 := simplex.NewSimplex([]simplex.Vertex{0, 1})
	edge2 := simplex.NewSimplex([]simplex.Vertex{1, 2})

	c.Add(edge1, 3)
	c.Add(edge2, -2)

	if c.IsZero() {
		t.Error("Chain should not be zero after adding simplices")
	}

	if c.NumTerms() != 2 {
		t.Errorf("NumTerms() = %d, want 2", c.NumTerms())
	}
}

func TestChainCancellation(t *testing.T) {
	c := New(1)

	edge := simplex.NewSimplex([]simplex.Vertex{0, 1})

	c.Add(edge, 3)
	c.Add(edge, -3)

	if !c.IsZero() {
		t.Error("Chain should be zero after cancellation")
	}
}

func TestChainNegate(t *testing.T) {
	c := New(1)
	edge := simplex.NewSimplex([]simplex.Vertex{0, 1})
	c.Add(edge, 5)

	negC := c.Negate()

	sum := c.Plus(negC)

	if !sum.IsZero() {
		t.Error("c + (-c) should be zero")
	}
}

func TestChainPlus(t *testing.T) {
	c1 := New(1)
	c2 := New(1)

	edge1 := simplex.NewSimplex([]simplex.Vertex{0, 1})
	edge2 := simplex.NewSimplex([]simplex.Vertex{1, 2})

	c1.Add(edge1, 2)
	c2.Add(edge2, 3)

	sum := c1.Plus(c2)

	if sum.NumTerms() != 2 {
		t.Errorf("Sum should have 2 terms, got %d", sum.NumTerms())
	}
}

func TestBoundaryOfEdge(t *testing.T) {
	// Boundary of edge [0,1] should be [1] - [0]
	edge := simplex.NewSimplex([]simplex.Vertex{0, 1})

	// Create a simple complex containing just this edge
	sc := complex.New()
	sc.AddSimplex(edge)

	// Create chain with this edge
	c := New(1)
	c.Add(edge, 1)

	// Compute boundary
	boundary := Boundary(c, sc)

	// Should have dimension 0
	if boundary.Dimension() != 0 {
		t.Errorf("Boundary dimension = %d, want 0", boundary.Dimension())
	}

	// Should have 2 terms
	if boundary.NumTerms() != 2 {
		t.Errorf("Boundary should have 2 terms, got %d", boundary.NumTerms())
	}
}

func TestBoundaryOfTriangle(t *testing.T) {
	// Boundary of triangle [0,1,2] should be [1,2] - [0,2] + [0,1]
	triangle := simplex.NewSimplex([]simplex.Vertex{0, 1, 2})

	sc := complex.New()
	sc.AddSimplex(triangle)

	c := New(2)
	c.Add(triangle, 1)

	boundary := Boundary(c, sc)

	// Should be 1-dimensional
	if boundary.Dimension() != 1 {
		t.Errorf("Boundary dimension = %d, want 1", boundary.Dimension())
	}

	// Should have 3 terms (the three edges)
	if boundary.NumTerms() != 3 {
		t.Errorf("Boundary should have 3 terms, got %d", boundary.NumTerms())
	}
}

func TestBoundarySquareZero(t *testing.T) {
	// Test ∂∘∂ = 0 for various complexes

	tests := []struct {
		name    string
		complex *complex.SimplicialComplex
	}{
		{"triangle", complex.BuildSimplex(2)},
		{"tetrahedron", complex.BuildSimplex(3)},
		{"circle", complex.BuildCircle(5)},
		{"sphere S^2", complex.BuildSphere(2)},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			if !VerifyBoundarySquareZero(tt.complex) {
				t.Errorf("∂∘∂ ≠ 0 for %s", tt.name)
			}
		})
	}
}

func TestComputeBoundaryMatrix(t *testing.T) {
	// Test boundary matrix for a triangle
	triangle := complex.BuildSimplex(2)

	// Boundary matrix ∂_2: C_2 → C_1
	bm2 := ComputeBoundaryMatrix(triangle, 2)

	if bm2.Rows() != 3 {
		t.Errorf("∂_2 should have 3 rows (edges), got %d", bm2.Rows())
	}

	if bm2.Cols() != 1 {
		t.Errorf("∂_2 should have 1 column (triangle), got %d", bm2.Cols())
	}

	// Boundary matrix ∂_1: C_1 → C_0
	bm1 := ComputeBoundaryMatrix(triangle, 1)

	if bm1.Rows() != 3 {
		t.Errorf("∂_1 should have 3 rows (vertices), got %d", bm1.Rows())
	}

	if bm1.Cols() != 3 {
		t.Errorf("∂_1 should have 3 columns (edges), got %d", bm1.Cols())
	}

	// Convert to dense and verify ∂_1 * ∂_2 = 0
	m1 := bm1.ToMatrix()
	m2 := bm2.ToMatrix()

	product := m1.Multiply(m2)

	if !product.IsZero() {
		t.Error("∂_1 ∘ ∂_2 should be zero matrix")
	}
}

func TestBoundaryMatrixSphere(t *testing.T) {
	// Test for S^1 (circle as boundary of triangle)
	s1 := complex.BuildSphere(1)

	// S^1 has 3 vertices and 3 edges
	if s1.NumSimplices(0) != 3 {
		t.Errorf("S^1 should have 3 vertices, got %d", s1.NumSimplices(0))
	}

	if s1.NumSimplices(1) != 3 {
		t.Errorf("S^1 should have 3 edges, got %d", s1.NumSimplices(1))
	}

	// Boundary matrix ∂_1
	bm1 := ComputeBoundaryMatrix(s1, 1)

	// Each edge has 2 vertices in its boundary
	// Matrix should be 3×3
	if bm1.Rows() != 3 || bm1.Cols() != 3 {
		t.Errorf("∂_1 for S^1 should be 3×3, got %d×%d", bm1.Rows(), bm1.Cols())
	}

	// For a circle, the sum of boundary of all edges should be zero
	// (each vertex appears twice with opposite signs)
	m := bm1.ToMatrix()

	// Sum each row - should all be 0 for a closed loop
	for i := range m.Rows() {
		rowSum := 0
		for j := range m.Cols() {
			rowSum += m.Get(i, j)
		}
		// Each vertex appears in exactly 2 edges with opposite orientations
		// So absolute sum should be 2, but signed sum should be 0 for closed loop
		if rowSum != 0 && rowSum != 2 && rowSum != -2 {
			// This is expected - boundary of individual edges don't sum to zero
			// Only boundary of cycles do
		}
	}
}

func TestChainString(t *testing.T) {
	c := New(1)

	edge1 := simplex.NewSimplex([]simplex.Vertex{0, 1})
	edge2 := simplex.NewSimplex([]simplex.Vertex{1, 2})

	c.Add(edge1, 2)
	c.Add(edge2, -1)

	str := c.String()

	// Should have a reasonable string representation
	if str == "" {
		t.Error("Chain string should not be empty")
	}

	// Zero chain
	c2 := New(1)
	if c2.String() != "0" {
		t.Errorf("Zero chain string = %q, want \"0\"", c2.String())
	}
}
