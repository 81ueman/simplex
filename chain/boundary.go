package chain

import (
	"github.com/81ueman/simplex/complex"
	"github.com/81ueman/simplex/matrix"
	"github.com/81ueman/simplex/simplex"
)

// BoundaryMatrix represents the boundary operator ∂_k: C_k → C_{k-1}.
// Stored in sparse format as a map.
type BoundaryMatrix struct {
	dimension int              // k (source dimension)
	rows      int              // number of (k-1)-simplices
	cols      int              // number of k-simplices
	entries   map[[2]int]int  // (row, col) -> coefficient
}

// ComputeBoundaryMatrix constructs the boundary operator ∂_k for a simplicial complex.
// The matrix has rows indexed by (k-1)-simplices and columns indexed by k-simplices.
func ComputeBoundaryMatrix(sc *complex.SimplicialComplex, k int) *BoundaryMatrix {
	if k <= 0 {
		// Boundary of 0-simplices is the empty -1-simplex (dimension -1)
		// Return zero matrix
		return &BoundaryMatrix{
			dimension: k,
			rows:      0,
			cols:      sc.NumSimplices(0),
			entries:   make(map[[2]int]int),
		}
	}

	kSimplices := sc.Simplices(k)
	kMinus1Simplices := sc.Simplices(k - 1)

	if kSimplices == nil {
		kSimplices = []simplex.Simplex{}
	}
	if kMinus1Simplices == nil {
		kMinus1Simplices = []simplex.Simplex{}
	}

	bm := &BoundaryMatrix{
		dimension: k,
		rows:      len(kMinus1Simplices),
		cols:      len(kSimplices),
		entries:   make(map[[2]int]int),
	}

	// For each k-simplex (column)
	for colIdx, kSimplex := range kSimplices {
		// Compute its boundary: ∂(σ) = Σ(-1)^i * face_i
		faces := kSimplex.Faces()

		for _, face := range faces {
			// Find the index of this face in the (k-1)-simplices
			rowIdx, ok := sc.Index(face)
			if !ok {
				// This shouldn't happen if the complex is valid
				panic("Face not found in complex")
			}

			// The matrix entry accounts for:
			// 1. The alternating sign from the boundary formula (face.Sign())
			// Note: All simplices in the complex are stored in canonical form with sign +1,
			// so we don't need to account for their orientation
			bm.entries[[2]int{rowIdx, colIdx}] = face.Sign()
		}
	}

	return bm
}

// Rows returns the number of rows (number of (k-1)-simplices).
func (bm *BoundaryMatrix) Rows() int {
	return bm.rows
}

// Cols returns the number of columns (number of k-simplices).
func (bm *BoundaryMatrix) Cols() int {
	return bm.cols
}

// Dimension returns k (the source dimension of the boundary operator).
func (bm *BoundaryMatrix) Dimension() int {
	return bm.dimension
}

// Get returns the matrix entry at (row, col).
func (bm *BoundaryMatrix) Get(row, col int) int {
	return bm.entries[[2]int{row, col}]
}

// ToMatrix converts the sparse boundary matrix to a dense integer matrix.
func (bm *BoundaryMatrix) ToMatrix() *matrix.IntMatrix {
	m := matrix.New(bm.rows, bm.cols)

	for pos, val := range bm.entries {
		m.Set(pos[0], pos[1], val)
	}

	return m
}

// Boundary computes the boundary of a chain: ∂(c).
// Returns a chain in dimension k-1.
func Boundary(c *Chain, sc *complex.SimplicialComplex) *Chain {
	k := c.Dimension()

	if k <= 0 {
		// Boundary of 0-chains is zero (maps to -1-dimensional chain)
		return New(-1)
	}

	result := New(k - 1)

	// For each term in the chain
	for _, term := range c.Terms() {
		s := term.Simplex
		coeff := term.Coefficient

		// Compute boundary of this simplex
		faces := s.Faces()

		for _, face := range faces {
			// Add face with appropriate coefficient
			// The face already has the correct sign from the boundary formula
			result.Add(face, coeff)
		}
	}

	return result
}

// VerifyBoundarySquareZero verifies that ∂∘∂ = 0 for the complex.
// This is a fundamental property of boundary operators.
// Returns true if the property holds for all dimensions.
func VerifyBoundarySquareZero(sc *complex.SimplicialComplex) bool {
	maxDim := sc.MaxDimension()

	for k := 0; k <= maxDim; k++ {
		kSimplices := sc.Simplices(k)
		if kSimplices == nil {
			continue
		}

		for _, s := range kSimplices {
			// Create a chain with just this simplex
			c := New(k)
			c.Add(s, 1)

			// Compute ∂(∂(c))
			boundary1 := Boundary(c, sc)
			boundary2 := Boundary(boundary1, sc)

			// Should be zero
			if !boundary2.IsZero() {
				return false
			}
		}
	}

	return true
}
