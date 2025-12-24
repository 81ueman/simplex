package homology

import (
	"fmt"
	"strings"

	"github.com/81ueman/simplex/chain"
	"github.com/81ueman/simplex/complex"
	"github.com/81ueman/simplex/matrix"
)

// HomologyGroup represents H_k = Z^{β_k} ⊕ (Z/t_1 Z) ⊕ ... ⊕ (Z/t_m Z)
// where β_k is the Betti number (rank of free part) and t_i are torsion coefficients.
type HomologyGroup struct {
	dimension    int
	bettiNumber  int
	torsion      []int // torsion coefficients (each > 1)
}

// HomologyResult contains all homology groups for a simplicial complex.
type HomologyResult struct {
	groups map[int]*HomologyGroup
	maxDim int
}

// ComputeHomology computes all homology groups H_k for a simplicial complex.
func ComputeHomology(sc *complex.SimplicialComplex) *HomologyResult {
	maxDim := sc.MaxDimension()

	result := &HomologyResult{
		groups: make(map[int]*HomologyGroup),
		maxDim: maxDim,
	}

	// Compute homology for each dimension
	for k := 0; k <= maxDim+1; k++ {
		hg := ComputeHomologyGroup(sc, k)
		result.groups[k] = hg
	}

	return result
}

// ComputeHomologyGroup computes the k-th homology group H_k.
//
// Mathematical formula:
// H_k = ker(∂_k) / im(∂_{k+1})
//
// Using Smith Normal Form:
// - Let ∂_k have rank r_k and ∂_{k+1} have rank r_{k+1}
// - β_k = n_k - r_k - r_{k+1} where n_k is the number of k-simplices
// - Torsion comes from invariant factors > 1 in SNF(∂_k)
func ComputeHomologyGroup(sc *complex.SimplicialComplex, k int) *HomologyGroup {
	nK := sc.NumSimplices(k)

	// Compute boundary matrices
	bmK := chain.ComputeBoundaryMatrix(sc, k)
	bmKPlus1 := chain.ComputeBoundaryMatrix(sc, k+1)

	// Convert to dense matrices for SNF
	mK := bmK.ToMatrix()
	mKPlus1 := bmKPlus1.ToMatrix()

	// Compute Smith Normal Form
	snfK := matrix.SmithNormalForm(mK)
	snfKPlus1 := matrix.SmithNormalForm(mKPlus1)

	// Extract ranks
	rankK := snfK.Rank
	rankKPlus1 := snfKPlus1.Rank

	// Betti number: β_k = n_k - rank(∂_k) - rank(∂_{k+1})
	bettiNumber := nK - rankK - rankKPlus1

	// Torsion coefficients: invariant factors > 1 from ∂_{k+1}
	// These are the non-zero, non-unit diagonal entries in SNF(∂_{k+1})
	torsion := []int{}
	for _, factor := range snfKPlus1.InvariantFactors {
		if factor > 1 {
			torsion = append(torsion, factor)
		}
	}

	return &HomologyGroup{
		dimension:   k,
		bettiNumber: bettiNumber,
		torsion:     torsion,
	}
}

// Dimension returns the dimension k of this homology group H_k.
func (hg *HomologyGroup) Dimension() int {
	return hg.dimension
}

// BettiNumber returns the rank of the free part (β_k).
func (hg *HomologyGroup) BettiNumber() int {
	return hg.bettiNumber
}

// Torsion returns the torsion coefficients.
func (hg *HomologyGroup) Torsion() []int {
	return hg.torsion
}

// IsTrivial returns true if H_k = 0.
func (hg *HomologyGroup) IsTrivial() bool {
	return hg.bettiNumber == 0 && len(hg.torsion) == 0
}

// IsFree returns true if there's no torsion (H_k ≅ Z^β_k).
func (hg *HomologyGroup) IsFree() bool {
	return len(hg.torsion) == 0
}

// String returns a readable representation like "Z^2 ⊕ Z/2Z ⊕ Z/3Z".
func (hg *HomologyGroup) String() string {
	if hg.IsTrivial() {
		return "0"
	}

	parts := []string{}

	// Free part
	if hg.bettiNumber > 0 {
		if hg.bettiNumber == 1 {
			parts = append(parts, "Z")
		} else {
			parts = append(parts, fmt.Sprintf("Z^%d", hg.bettiNumber))
		}
	}

	// Torsion part
	for _, t := range hg.torsion {
		parts = append(parts, fmt.Sprintf("Z/%dZ", t))
	}

	return strings.Join(parts, " ⊕ ")
}

// Group returns the k-th homology group.
func (hr *HomologyResult) Group(k int) *HomologyGroup {
	if hg, ok := hr.groups[k]; ok {
		return hg
	}
	// Return trivial group if not computed
	return &HomologyGroup{
		dimension:   k,
		bettiNumber: 0,
		torsion:     []int{},
	}
}

// BettiNumbers returns all Betti numbers as a map.
func (hr *HomologyResult) BettiNumbers() map[int]int {
	result := make(map[int]int)
	for k, hg := range hr.groups {
		result[k] = hg.bettiNumber
	}
	return result
}

// EulerCharacteristic computes the Euler characteristic from Betti numbers:
// χ = Σ(-1)^k * β_k
func (hr *HomologyResult) EulerCharacteristic() int {
	chi := 0
	for k, hg := range hr.groups {
		if k%2 == 0 {
			chi += hg.bettiNumber
		} else {
			chi -= hg.bettiNumber
		}
	}
	return chi
}

// String returns a readable representation of all homology groups.
func (hr *HomologyResult) String() string {
	var sb strings.Builder

	sb.WriteString("Homology Groups:\n")

	for k := 0; k <= hr.maxDim; k++ {
		hg := hr.Group(k)
		if !hg.IsTrivial() || k <= hr.maxDim {
			sb.WriteString(fmt.Sprintf("  H_%d = %s\n", k, hg.String()))
		}
	}

	// Add Betti numbers summary
	sb.WriteString("\nBetti Numbers: ")
	bettiParts := []string{}
	for k := 0; k <= hr.maxDim; k++ {
		bettiParts = append(bettiParts, fmt.Sprintf("β_%d=%d", k, hr.Group(k).BettiNumber()))
	}
	sb.WriteString(strings.Join(bettiParts, ", "))

	sb.WriteString(fmt.Sprintf("\nEuler Characteristic: χ = %d\n", hr.EulerCharacteristic()))

	return sb.String()
}
