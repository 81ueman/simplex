package simplex

import (
	"testing"
)

func TestNewSimplex(t *testing.T) {
	tests := []struct {
		name     string
		vertices []Vertex
		wantSign int
		wantDim  int
	}{
		{
			name:     "empty simplex",
			vertices: []Vertex{},
			wantSign: 1,
			wantDim:  -1,
		},
		{
			name:     "single vertex (0-simplex)",
			vertices: []Vertex{5},
			wantSign: 1,
			wantDim:  0,
		},
		{
			name:     "edge in canonical order",
			vertices: []Vertex{0, 1},
			wantSign: 1,
			wantDim:  1,
		},
		{
			name:     "edge in reverse order",
			vertices: []Vertex{1, 0},
			wantSign: -1,
			wantDim:  1,
		},
		{
			name:     "triangle canonical [0,1,2]",
			vertices: []Vertex{0, 1, 2},
			wantSign: 1,
			wantDim:  2,
		},
		{
			name:     "triangle [1,0,2] - one swap",
			vertices: []Vertex{1, 0, 2},
			wantSign: -1,
			wantDim:  2,
		},
		{
			name:     "triangle [2,1,0] - three swaps",
			vertices: []Vertex{2, 1, 0},
			wantSign: -1,
			wantDim:  2,
		},
		{
			name:     "triangle [1,2,0] - two swaps",
			vertices: []Vertex{1, 2, 0},
			wantSign: 1,
			wantDim:  2,
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			s := NewSimplex(tt.vertices)

			if s.Sign() != tt.wantSign {
				t.Errorf("NewSimplex(%v) sign = %d, want %d", tt.vertices, s.Sign(), tt.wantSign)
			}

			if s.Dimension() != tt.wantDim {
				t.Errorf("NewSimplex(%v) dimension = %d, want %d", tt.vertices, s.Dimension(), tt.wantDim)
			}

			// Verify vertices are sorted
			verts := s.Vertices()
			for i := 1; i < len(verts); i++ {
				if verts[i] < verts[i-1] {
					t.Errorf("Vertices not sorted: %v", verts)
				}
			}
		})
	}
}

func TestSimplexFaces(t *testing.T) {
	tests := []struct {
		name       string
		simplex    []Vertex
		wantFaces  []string
		wantSigns  []int
	}{
		{
			name:       "0-simplex has empty face",
			simplex:    []Vertex{5},
			wantFaces:  []string{"[]"},
			wantSigns:  []int{1},
		},
		{
			name:       "edge [0,1]",
			simplex:    []Vertex{0, 1},
			wantFaces:  []string{"[1]", "[0]"},
			wantSigns:  []int{1, -1},
		},
		{
			name:       "triangle [0,1,2]",
			simplex:    []Vertex{0, 1, 2},
			wantFaces:  []string{"[1,2]", "[0,2]", "[0,1]"},
			wantSigns:  []int{1, -1, 1},
		},
		{
			name:       "triangle [2,1,0] with negative orientation",
			simplex:    []Vertex{2, 1, 0},
			wantFaces:  []string{"[1,2]", "[0,2]", "[0,1]"},
			wantSigns:  []int{-1, 1, -1},
		},
		{
			name:       "tetrahedron [0,1,2,3]",
			simplex:    []Vertex{0, 1, 2, 3},
			wantFaces:  []string{"[1,2,3]", "[0,2,3]", "[0,1,3]", "[0,1,2]"},
			wantSigns:  []int{1, -1, 1, -1},
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			s := NewSimplex(tt.simplex)
			faces := s.Faces()

			if len(faces) != len(tt.wantFaces) {
				t.Errorf("Faces() returned %d faces, want %d", len(faces), len(tt.wantFaces))
				return
			}

			for i, face := range faces {
				faceStr := face.String()

				// Build expected string with sign
				var wantStr string
				if tt.wantSigns[i] < 0 {
					wantStr = "-" + tt.wantFaces[i]
				} else {
					wantStr = tt.wantFaces[i]
				}

				if faceStr != wantStr {
					t.Errorf("Face %d: got %s, want %s", i, faceStr, wantStr)
				}

				if face.Sign() != tt.wantSigns[i] {
					t.Errorf("Face %d: sign = %d, want %d", i, face.Sign(), tt.wantSigns[i])
				}
			}
		})
	}
}

func TestBoundarySquareIsZero(t *testing.T) {
	// Test that ∂∂ = 0 for a triangle
	// ∂([0,1,2]) = [1,2] - [0,2] + [0,1]
	// ∂([1,2]) = [2] - [1]
	// ∂([0,2]) = [2] - [0]
	// ∂([0,1]) = [1] - [0]
	// So ∂∂([0,1,2]) = ([2]-[1]) - ([2]-[0]) + ([1]-[0]) = 0 ✓

	triangle := NewSimplex([]Vertex{0, 1, 2})
	edges := triangle.Faces()

	// Collect all vertices from boundary of edges (with signs)
	vertexCount := make(map[Vertex]int)

	for _, edge := range edges {
		vertices := edge.Faces()
		for _, vertex := range vertices {
			// Add contribution with sign
			key := vertex.vertices[0]
			vertexCount[key] += vertex.sign
		}
	}

	// All coefficients should be zero
	for vertex, count := range vertexCount {
		if count != 0 {
			t.Errorf("∂∂ not zero: vertex %d has coefficient %d", vertex, count)
		}
	}
}

func TestSimplexEqual(t *testing.T) {
	s1 := NewSimplex([]Vertex{0, 1, 2})
	s2 := NewSimplex([]Vertex{0, 1, 2})
	s3 := NewSimplex([]Vertex{1, 0, 2}) // Different order, same canonical form
	s4 := NewSimplex([]Vertex{0, 1, 3}) // Different vertices

	if !s1.Equal(s2) {
		t.Error("Equal simplices not detected as equal")
	}

	if !s1.Equal(s3) {
		t.Error("Simplices with same canonical form should be equal (ignoring orientation)")
	}

	if s1.Equal(s4) {
		t.Error("Different simplices detected as equal")
	}
}

func TestSimplexEqualOriented(t *testing.T) {
	s1 := NewSimplex([]Vertex{0, 1, 2})    // sign = +1
	s2 := NewSimplex([]Vertex{0, 1, 2})    // sign = +1
	s3 := NewSimplex([]Vertex{1, 0, 2})    // sign = -1 (one swap)

	if !s1.EqualOriented(s2) {
		t.Error("Equal oriented simplices not detected")
	}

	if s1.EqualOriented(s3) {
		t.Error("Oppositely oriented simplices should not be equal (oriented)")
	}

	if !s1.Equal(s3) {
		t.Error("Should be equal when ignoring orientation")
	}
}

func TestSimplexNegate(t *testing.T) {
	s := NewSimplex([]Vertex{0, 1, 2})
	negS := s.Negate()

	if !s.Equal(negS) {
		t.Error("Negated simplex should have same vertices")
	}

	if s.Sign() == negS.Sign() {
		t.Error("Negated simplex should have opposite sign")
	}

	if s.Sign()*negS.Sign() != -1 {
		t.Errorf("Signs should multiply to -1: %d * %d = %d", s.Sign(), negS.Sign(), s.Sign()*negS.Sign())
	}
}

func TestSimplexContains(t *testing.T) {
	triangle := NewSimplex([]Vertex{0, 1, 2})
	edge := NewSimplex([]Vertex{0, 1})
	vertex := NewSimplex([]Vertex{1})
	outside := NewSimplex([]Vertex{3})

	if !triangle.Contains(edge) {
		t.Error("Triangle should contain edge [0,1]")
	}

	if !triangle.Contains(vertex) {
		t.Error("Triangle should contain vertex [1]")
	}

	if triangle.Contains(outside) {
		t.Error("Triangle should not contain vertex [3]")
	}
}

func TestSimplexString(t *testing.T) {
	tests := []struct {
		vertices []Vertex
		want     string
	}{
		{[]Vertex{}, "[]"},
		{[]Vertex{5}, "[5]"},
		{[]Vertex{0, 1}, "[0,1]"},
		{[]Vertex{1, 0}, "-[0,1]"},  // Reversed order -> negative sign
		{[]Vertex{0, 1, 2}, "[0,1,2]"},
		{[]Vertex{2, 1, 0}, "-[0,1,2]"},  // Reversed order -> negative sign
	}

	for _, tt := range tests {
		s := NewSimplex(tt.vertices)
		if got := s.String(); got != tt.want {
			t.Errorf("NewSimplex(%v).String() = %q, want %q", tt.vertices, got, tt.want)
		}
	}
}
