package complex

import (
	"fmt"
	"sort"

	"github.com/81ueman/simplex/simplex"
)

// SimplicialComplex represents a simplicial complex: a collection of simplices
// closed under taking faces.
type SimplicialComplex struct {
	// Store simplices organized by dimension
	simplices map[int][]simplex.Simplex

	// Index mapping: simplex hash -> (dimension, index within that dimension)
	// Needed for efficient boundary matrix construction
	indexMap map[string]int

	// Maximum dimension of any simplex in the complex
	maxDim int
}

// New creates an empty simplicial complex.
func New() *SimplicialComplex {
	return &SimplicialComplex{
		simplices: make(map[int][]simplex.Simplex),
		indexMap:  make(map[string]int),
		maxDim:    -1,
	}
}

// AddSimplex adds a simplex and all its faces (closure) to the complex.
// Returns an error if the simplex is invalid.
func (sc *SimplicialComplex) AddSimplex(s simplex.Simplex) error {
	// Add the simplex itself
	sc.addSimplexInternal(s)

	// Recursively add all faces
	for _, face := range s.Faces() {
		sc.addSimplexInternal(face)
		// Recursively add faces of faces (including -1-dimensional empty simplex)
		if face.Dimension() >= 0 {
			sc.AddSimplex(face)
		}
	}

	return nil
}

// addSimplexInternal adds a simplex without checking for faces.
// Used internally to avoid duplicate work.
// Always stores simplices in canonical form (positive orientation).
func (sc *SimplicialComplex) addSimplexInternal(s simplex.Simplex) {
	dim := s.Dimension()
	hash := s.Hash()

	// Check if already present
	if _, exists := sc.indexMap[hash]; exists {
		return
	}

	// Add to dimension map
	if _, ok := sc.simplices[dim]; !ok {
		sc.simplices[dim] = []simplex.Simplex{}
	}

	// Get index for this simplex
	index := len(sc.simplices[dim])

	// Store simplex in canonical form (positive orientation)
	canonical := simplex.NewSimplexCanonical(s.Vertices(), 1)
	sc.simplices[dim] = append(sc.simplices[dim], canonical)

	// Store index
	sc.indexMap[hash] = index

	// Update max dimension
	if dim > sc.maxDim {
		sc.maxDim = dim
	}
}

// AddSimplices adds multiple simplices to the complex.
func (sc *SimplicialComplex) AddSimplices(simplices []simplex.Simplex) error {
	for _, s := range simplices {
		if err := sc.AddSimplex(s); err != nil {
			return err
		}
	}
	return nil
}

// Simplices returns all k-simplices in the complex.
// Returns nil if there are no simplices of that dimension.
func (sc *SimplicialComplex) Simplices(dim int) []simplex.Simplex {
	if simplices, ok := sc.simplices[dim]; ok {
		// Return a copy to prevent modification
		result := make([]simplex.Simplex, len(simplices))
		copy(result, simplices)
		return result
	}
	return nil
}

// NumSimplices returns the number of k-simplices in the complex.
func (sc *SimplicialComplex) NumSimplices(dim int) int {
	if simplices, ok := sc.simplices[dim]; ok {
		return len(simplices)
	}
	return 0
}

// Index returns the index of a simplex within its dimension.
// Returns (index, true) if found, (0, false) otherwise.
func (sc *SimplicialComplex) Index(s simplex.Simplex) (int, bool) {
	hash := s.Hash()
	index, ok := sc.indexMap[hash]
	return index, ok
}

// MaxDimension returns the highest simplex dimension in the complex.
// Returns -1 for an empty complex.
func (sc *SimplicialComplex) MaxDimension() int {
	return sc.maxDim
}

// IsValid checks if the complex is closed under taking faces.
// This should always return true if simplices were added via AddSimplex,
// but can be used to validate complexes constructed in other ways.
func (sc *SimplicialComplex) IsValid() bool {
	// For each simplex, check that all its faces are in the complex
	for dim := 0; dim <= sc.maxDim; dim++ {
		simplices := sc.simplices[dim]
		for _, s := range simplices {
			for _, face := range s.Faces() {
				if _, ok := sc.Index(face); !ok {
					return false
				}
			}
		}
	}
	return true
}

// EulerCharacteristic computes the alternating sum of simplex counts:
// χ = n₀ - n₁ + n₂ - n₃ + ...
// This equals the alternating sum of Betti numbers for connected complexes.
func (sc *SimplicialComplex) EulerCharacteristic() int {
	chi := 0
	for dim := 0; dim <= sc.maxDim; dim++ {
		count := sc.NumSimplices(dim)
		if dim%2 == 0 {
			chi += count
		} else {
			chi -= count
		}
	}
	return chi
}

// String returns a readable representation of the complex.
func (sc *SimplicialComplex) String() string {
	if sc.maxDim == -1 {
		return "Empty simplicial complex"
	}

	result := fmt.Sprintf("Simplicial complex (dim %d):\n", sc.maxDim)

	// Get all dimensions in sorted order
	dims := make([]int, 0, len(sc.simplices))
	for dim := range sc.simplices {
		dims = append(dims, dim)
	}
	sort.Ints(dims)

	for _, dim := range dims {
		simplices := sc.simplices[dim]
		result += fmt.Sprintf("  %d-simplices (%d): ", dim, len(simplices))

		// Show first few simplices
		maxShow := 10
		for i, s := range simplices {
			if i >= maxShow {
				result += "..."
				break
			}
			if i > 0 {
				result += ", "
			}
			result += s.String()
		}
		result += "\n"
	}

	result += fmt.Sprintf("Euler characteristic: χ = %d\n", sc.EulerCharacteristic())

	return result
}

// AllSimplices returns all simplices in the complex, organized by dimension.
// Returns a map from dimension to slice of simplices.
func (sc *SimplicialComplex) AllSimplices() map[int][]simplex.Simplex {
	result := make(map[int][]simplex.Simplex)
	for dim, simplices := range sc.simplices {
		result[dim] = make([]simplex.Simplex, len(simplices))
		copy(result[dim], simplices)
	}
	return result
}

// NumVertices returns the number of distinct vertices in the complex.
func (sc *SimplicialComplex) NumVertices() int {
	return sc.NumSimplices(0)
}
