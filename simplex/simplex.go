package simplex

import (
	"fmt"
	"slices"
	"strings"
)

// Vertex represents a vertex (0-simplex) in a simplicial complex.
type Vertex int

// Simplex represents an oriented simplex via its canonical vertex ordering.
// Internally, vertices are stored in sorted order (the canonical form).
// The sign field tracks the orientation relative to this canonical ordering.
type Simplex struct {
	vertices []Vertex // Always stored in sorted (canonical) order
	sign     int      // +1 or -1, representing orientation
}

// NewSimplex creates an oriented simplex from a list of vertices.
// It computes the canonical ordering (sorted) and tracks the sign
// based on the permutation parity of the input ordering.
func NewSimplex(vertices []Vertex) Simplex {
	if len(vertices) == 0 {
		return Simplex{vertices: []Vertex{}, sign: 1}
	}

	// Create a copy and compute the permutation sign
	canonical := make([]Vertex, len(vertices))
	copy(canonical, vertices)

	// Compute sign via bubble sort counting swaps
	sign := computePermutationSign(canonical)

	// Sort to canonical form
	slices.Sort(canonical)

	return Simplex{
		vertices: canonical,
		sign:     sign,
	}
}

// NewSimplexCanonical creates a simplex from already-sorted vertices with explicit sign.
// This is useful for internal operations where we know the vertices are canonical.
func NewSimplexCanonical(vertices []Vertex, sign int) Simplex {
	return Simplex{
		vertices: vertices,
		sign:     sign,
	}
}

// computePermutationSign computes the sign of a permutation by counting inversions.
// Returns +1 for even permutations, -1 for odd permutations.
func computePermutationSign(vertices []Vertex) int {
	inversions := 0
	n := len(vertices)

	for i := range n {
		for j := i + 1; j < n; j++ {
			if vertices[i] > vertices[j] {
				inversions++
			}
		}
	}

	if inversions%2 == 0 {
		return 1
	}
	return -1
}

// Dimension returns k for a k-simplex (dimension = number of vertices - 1).
func (s Simplex) Dimension() int {
	return len(s.vertices) - 1
}

// Vertices returns a copy of the canonical vertex list.
func (s Simplex) Vertices() []Vertex {
	result := make([]Vertex, len(s.vertices))
	copy(result, s.vertices)
	return result
}

// Sign returns the orientation sign relative to canonical ordering.
func (s Simplex) Sign() int {
	return s.sign
}

// Negate returns a new simplex with opposite orientation.
func (s Simplex) Negate() Simplex {
	return Simplex{
		vertices: s.vertices, // Share the slice (it's immutable after creation)
		sign:     -s.sign,
	}
}

// Faces returns all (k-1)-dimensional faces with correct orientation.
// For a k-simplex [v0, v1, ..., vk], the i-th face is obtained by
// removing the i-th vertex, with sign (-1)^i.
func (s Simplex) Faces() []Simplex {
	if len(s.vertices) == 0 {
		return []Simplex{}
	}

	faces := make([]Simplex, len(s.vertices))

	for i := 0; i < len(s.vertices); i++ {
		// Create face by omitting vertex i
		faceVertices := make([]Vertex, 0, len(s.vertices)-1)
		for j := 0; j < len(s.vertices); j++ {
			if j != i {
				faceVertices = append(faceVertices, s.vertices[j])
			}
		}

		// Face sign: (-1)^i * s.sign
		faceSign := s.sign
		if i%2 == 1 {
			faceSign = -faceSign
		}

		faces[i] = Simplex{
			vertices: faceVertices,
			sign:     faceSign,
		}
	}

	return faces
}

// Contains checks if the given simplex is a face of this simplex.
// This checks only the vertex sets, ignoring orientation.
func (s Simplex) Contains(face Simplex) bool {
	for _, v := range face.vertices {
		if !slices.Contains(s.vertices, v) {
			return false
		}
	}
	return true
}

// Equal checks if two simplices have the same canonical vertices.
// This ignores orientation (treats them as unoriented simplices).
func (s Simplex) Equal(other Simplex) bool {
	if len(s.vertices) != len(other.vertices) {
		return false
	}
	return slices.Equal(s.vertices, other.vertices)
}

// EqualOriented checks if two simplices are equal including orientation.
func (s Simplex) EqualOriented(other Simplex) bool {
	return s.Equal(other) && s.sign == other.sign
}

// Less provides a canonical ordering for simplices (for sorting/maps).
// Compares by dimension first, then lexicographically by vertices.
func (s Simplex) Less(other Simplex) bool {
	if len(s.vertices) != len(other.vertices) {
		return len(s.vertices) < len(other.vertices)
	}
	return slices.Compare(s.vertices, other.vertices) < 0
}

// String provides a readable representation.
// Examples: "[0,1,2]" for positive orientation, "-[0,1,2]" for negative.
func (s Simplex) String() string {
	if len(s.vertices) == 0 {
		return "[]"
	}

	vertexStrs := make([]string, len(s.vertices))
	for i, v := range s.vertices {
		vertexStrs[i] = fmt.Sprintf("%d", v)
	}

	vertexList := strings.Join(vertexStrs, ",")

	if s.sign < 0 {
		return fmt.Sprintf("-[%s]", vertexList)
	}
	return fmt.Sprintf("[%s]", vertexList)
}

// Hash returns a hash value for use in maps.
// Two simplices that are Equal will have the same hash.
func (s Simplex) Hash() string {
	vertexStrs := make([]string, len(s.vertices))
	for i, v := range s.vertices {
		vertexStrs[i] = fmt.Sprintf("%d", v)
	}
	return strings.Join(vertexStrs, ",")
}
