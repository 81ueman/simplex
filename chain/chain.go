package chain

import (
	"fmt"
	"sort"
	"strings"

	"github.com/81ueman/simplex/simplex"
)

// Chain represents a formal Z-linear combination of simplices.
// It's an element of the chain group C_k for some dimension k.
// For example: 3*[0,1,2] - 2*[1,2,3] + [0,2,3]
type Chain struct {
	dim          int                    // Dimension of the chain
	coefficients map[string]int         // simplex hash -> coefficient
	simplices    map[string]simplex.Simplex // simplex hash -> simplex (for retrieval)
}

// New creates a zero chain in dimension k.
func New(dim int) *Chain {
	return &Chain{
		dim:          dim,
		coefficients: make(map[string]int),
		simplices:    make(map[string]simplex.Simplex),
	}
}

// Dimension returns the dimension of the chain.
func (c *Chain) Dimension() int {
	return c.dim
}

// Add adds a simplex with the given coefficient to the chain.
// If the simplex is already present, coefficients are added.
// If the resulting coefficient is zero, the simplex is removed.
func (c *Chain) Add(s simplex.Simplex, coeff int) {
	if s.Dimension() != c.dim {
		panic(fmt.Sprintf("Cannot add %d-simplex to %d-chain", s.Dimension(), c.dim))
	}

	hash := s.Hash()

	// Add coefficient (considering orientation)
	totalCoeff := c.coefficients[hash] + coeff*s.Sign()

	if totalCoeff == 0 {
		// Remove if coefficient becomes zero
		delete(c.coefficients, hash)
		delete(c.simplices, hash)
	} else {
		c.coefficients[hash] = totalCoeff
		// Store the canonical (positive) version of the simplex
		if _, exists := c.simplices[hash]; !exists {
			// Store with positive orientation
			canonical := simplex.NewSimplexCanonical(s.Vertices(), 1)
			c.simplices[hash] = canonical
		}
	}
}

// IsZero returns true if the chain is the zero chain.
func (c *Chain) IsZero() bool {
	return len(c.coefficients) == 0
}

// Terms returns all (simplex, coefficient) pairs in the chain.
// The coefficient already accounts for the simplex orientation.
func (c *Chain) Terms() []struct {
	Simplex     simplex.Simplex
	Coefficient int
} {
	result := make([]struct {
		Simplex     simplex.Simplex
		Coefficient int
	}, 0, len(c.coefficients))

	for hash, coeff := range c.coefficients {
		s := c.simplices[hash]
		result = append(result, struct {
			Simplex     simplex.Simplex
			Coefficient int
		}{
			Simplex:     s,
			Coefficient: coeff,
		})
	}

	// Sort for consistent ordering
	sort.Slice(result, func(i, j int) bool {
		return result[i].Simplex.Less(result[j].Simplex)
	})

	return result
}

// Negate returns the negation of the chain.
func (c *Chain) Negate() *Chain {
	result := New(c.dim)
	for hash, coeff := range c.coefficients {
		result.coefficients[hash] = -coeff
		result.simplices[hash] = c.simplices[hash]
	}
	return result
}

// Scale returns the chain scaled by a constant.
func (c *Chain) Scale(k int) *Chain {
	if k == 0 {
		return New(c.dim)
	}

	result := New(c.dim)
	for hash, coeff := range c.coefficients {
		result.coefficients[hash] = k * coeff
		result.simplices[hash] = c.simplices[hash]
	}
	return result
}

// Plus returns the sum of two chains.
func (c *Chain) Plus(other *Chain) *Chain {
	if c.dim != other.dim {
		panic(fmt.Sprintf("Cannot add chains of different dimensions: %d and %d", c.dim, other.dim))
	}

	result := New(c.dim)

	// Add terms from first chain
	for hash, coeff := range c.coefficients {
		result.coefficients[hash] = coeff
		result.simplices[hash] = c.simplices[hash]
	}

	// Add terms from second chain
	for hash, coeff := range other.coefficients {
		totalCoeff := result.coefficients[hash] + coeff
		if totalCoeff == 0 {
			delete(result.coefficients, hash)
			delete(result.simplices, hash)
		} else {
			result.coefficients[hash] = totalCoeff
			if _, exists := result.simplices[hash]; !exists {
				result.simplices[hash] = other.simplices[hash]
			}
		}
	}

	return result
}

// Minus returns the difference of two chains.
func (c *Chain) Minus(other *Chain) *Chain {
	return c.Plus(other.Negate())
}

// String returns a readable representation of the chain.
// Example: "3*[0,1,2] - 2*[1,2,3] + [0,2,3]"
func (c *Chain) String() string {
	if c.IsZero() {
		return "0"
	}

	terms := c.Terms()
	parts := make([]string, 0, len(terms))

	for i, term := range terms {
		coeff := term.Coefficient
		s := term.Simplex

		var part string
		if coeff == 1 {
			if i == 0 {
				part = s.String()
			} else {
				part = " + " + s.String()
			}
		} else if coeff == -1 {
			if i == 0 {
				part = "-" + s.String()
			} else {
				part = " - " + s.String()
			}
		} else if coeff > 0 {
			if i == 0 {
				part = fmt.Sprintf("%d*%s", coeff, s.String())
			} else {
				part = fmt.Sprintf(" + %d*%s", coeff, s.String())
			}
		} else { // coeff < 0
			if i == 0 {
				part = fmt.Sprintf("%d*%s", coeff, s.String())
			} else {
				part = fmt.Sprintf(" - %d*%s", -coeff, s.String())
			}
		}

		parts = append(parts, part)
	}

	return strings.Join(parts, "")
}

// Copy creates a deep copy of the chain.
func (c *Chain) Copy() *Chain {
	result := New(c.dim)
	for hash, coeff := range c.coefficients {
		result.coefficients[hash] = coeff
		result.simplices[hash] = c.simplices[hash]
	}
	return result
}

// NumTerms returns the number of non-zero terms in the chain.
func (c *Chain) NumTerms() int {
	return len(c.coefficients)
}
