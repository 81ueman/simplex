package matrix

import (
	"sort"
)

// SNFResult contains the Smith Normal Form decomposition and related data.
type SNFResult struct {
	S                *IntMatrix // Smith normal form (diagonal matrix)
	U                *IntMatrix // Left transformation matrix
	V                *IntMatrix // Right transformation matrix
	Rank             int        // Number of non-zero diagonal entries
	InvariantFactors []int      // Non-zero diagonal entries (d_1 | d_2 | ... | d_r)
}

// SmithNormalForm computes the Smith Normal Form of an integer matrix A.
// Returns S, U, V such that S = U * A * V, where S is diagonal.
// The diagonal entries satisfy d_1 | d_2 | ... | d_r (divisibility chain).
func SmithNormalForm(A *IntMatrix) *SNFResult {
	m, n := A.Rows(), A.Cols()

	// Make copies for computation
	S := A.Copy()
	U := Identity(m)
	V := Identity(n)

	// Reduce to diagonal form
	minDim := m
	if n < m {
		minDim = n
	}

	for i := 0; i < minDim; i++ {
		// Reduce the i-th diagonal position
		if !reducePosition(S, U, V, i) {
			// No more non-zero entries, done
			break
		}
	}

	// Ensure divisibility: d_i | d_{i+1}
	ensureDivisibility(S, U, V)

	// Make diagonal entries positive
	for i := 0; i < minDim; i++ {
		if S.Get(i, i) < 0 {
			S.MultiplyRow(i, -1)
			U.MultiplyRow(i, -1)
		}
	}

	// Extract invariant factors and rank
	factors := []int{}
	rank := 0
	for i := 0; i < minDim; i++ {
		d := S.Get(i, i)
		if d != 0 {
			factors = append(factors, Abs(d))
			rank++
		}
	}

	return &SNFResult{
		S:                S,
		U:                U,
		V:                V,
		Rank:             rank,
		InvariantFactors: factors,
	}
}

// reducePosition reduces the matrix at position (i,i) to make it diagonal.
// Returns true if there's a non-zero entry to work with, false otherwise.
func reducePosition(S, U, V *IntMatrix, i int) bool {
	// Find a non-zero entry in the submatrix starting at (i,i)
	if !movePivotToPosition(S, U, V, i) {
		return false // All entries in submatrix are zero
	}

	// Clear row i and column i
	maxIterations := 1000 // Prevent infinite loops
	for iter := 0; iter < maxIterations; iter++ {
		// Check if row i and column i are already clear (except diagonal)
		if isRowColClear(S, i) {
			break
		}

		// Clear row i (to the right of diagonal)
		clearRow(S, U, V, i)

		// Clear column i (below diagonal)
		clearColumn(S, U, V, i)
	}

	return true
}

// movePivotToPosition finds the smallest (by absolute value) non-zero entry
// in the submatrix starting at (i,i) and moves it to position (i,i).
func movePivotToPosition(S, U, V *IntMatrix, i int) bool {
	m, n := S.Rows(), S.Cols()

	// Find smallest non-zero entry
	minVal := 0
	minRow, minCol := -1, -1

	for row := i; row < m; row++ {
		for col := i; col < n; col++ {
			val := Abs(S.Get(row, col))
			if val > 0 && (minVal == 0 || val < minVal) {
				minVal = val
				minRow, minCol = row, col
			}
		}
	}

	if minVal == 0 {
		return false // No non-zero entry found
	}

	// Move to position (i,i) via swaps
	if minRow != i {
		S.SwapRows(i, minRow)
		U.SwapRows(i, minRow)
	}
	if minCol != i {
		S.SwapCols(i, minCol)
		V.SwapCols(i, minCol)
	}

	return true
}

// isRowColClear checks if row i and column i are zero except at (i,i).
func isRowColClear(S *IntMatrix, i int) bool {
	n := S.Cols()

	// Check row i
	for j := i + 1; j < n; j++ {
		if S.Get(i, j) != 0 {
			return false
		}
	}

	// Check column i
	for row := i + 1; row < S.Rows(); row++ {
		if S.Get(row, i) != 0 {
			return false
		}
	}

	return true
}

// clearRow clears row i to the right of the diagonal using GCD operations.
func clearRow(S, U, V *IntMatrix, i int) {
	n := S.Cols()
	pivot := S.Get(i, i)

	if pivot == 0 {
		return
	}

	for j := i + 1; j < n; j++ {
		if S.Get(i, j) == 0 {
			continue
		}

		// Use GCD to clear S[i,j]
		a, b := S.Get(i, i), S.Get(i, j)
		gcd, x, y := GCD(a, b)

		if gcd == 0 {
			continue
		}

		// Perform column operations to make S[i,j] = 0
		// We want: x*a + y*b = gcd, and after transformation S[i,i] = gcd, S[i,j] = 0

		aDiv := a / gcd
		bDiv := b / gcd

		// Column i becomes: x * col_i + y * col_j
		// Column j becomes: -bDiv * col_i + aDiv * col_j

		for row := 0; row < S.Rows(); row++ {
			oldI := S.Get(row, i)
			oldJ := S.Get(row, j)
			S.Set(row, i, x*oldI+y*oldJ)
			S.Set(row, j, -bDiv*oldI+aDiv*oldJ)
		}

		// Update V accordingly
		for row := 0; row < V.Rows(); row++ {
			oldI := V.Get(row, i)
			oldJ := V.Get(row, j)
			V.Set(row, i, x*oldI+y*oldJ)
			V.Set(row, j, -bDiv*oldI+aDiv*oldJ)
		}
	}
}

// clearColumn clears column i below the diagonal using GCD operations.
func clearColumn(S, U, V *IntMatrix, i int) {
	m := S.Rows()
	pivot := S.Get(i, i)

	if pivot == 0 {
		return
	}

	for row := i + 1; row < m; row++ {
		if S.Get(row, i) == 0 {
			continue
		}

		// Use GCD to clear S[row,i]
		a, b := S.Get(i, i), S.Get(row, i)
		gcd, x, y := GCD(a, b)

		if gcd == 0 {
			continue
		}

		aDiv := a / gcd
		bDiv := b / gcd

		// Row i becomes: x * row_i + y * row_row
		// Row 'row' becomes: -bDiv * row_i + aDiv * row_row

		for col := 0; col < S.Cols(); col++ {
			oldI := S.Get(i, col)
			oldRow := S.Get(row, col)
			S.Set(i, col, x*oldI+y*oldRow)
			S.Set(row, col, -bDiv*oldI+aDiv*oldRow)
		}

		// Update U accordingly
		for col := 0; col < U.Cols(); col++ {
			oldI := U.Get(i, col)
			oldRow := U.Get(row, col)
			U.Set(i, col, x*oldI+y*oldRow)
			U.Set(row, col, -bDiv*oldI+aDiv*oldRow)
		}
	}
}

// ensureDivisibility ensures that d_i | d_{i+1} for all diagonal entries.
// This is a required property of Smith Normal Form.
func ensureDivisibility(S, U, V *IntMatrix) {
	minDim := S.Rows()
	if S.Cols() < minDim {
		minDim = S.Cols()
	}

	for i := 0; i < minDim-1; i++ {
		d_i := S.Get(i, i)
		d_next := S.Get(i+1, i+1)

		if d_i == 0 {
			continue
		}

		// Check if d_i divides d_next
		if d_next%d_i != 0 {
			// Fix divisibility by adding row i to row i+1
			// This preserves the Smith form but ensures divisibility
			S.AddRow(i+1, i, 1)
			U.AddRow(i+1, i, 1)

			// Re-reduce this position
			reducePosition(S, U, V, i)
		}
	}

	// Sort diagonal entries to ensure divisibility order
	sortDiagonal(S, U, V)
}

// sortDiagonal sorts the diagonal entries to ensure d_1 | d_2 | ... | d_r.
func sortDiagonal(S, U, V *IntMatrix) {
	minDim := S.Rows()
	if S.Cols() < minDim {
		minDim = S.Cols()
	}

	// Extract diagonal entries with their indices
	type entry struct {
		value int
		index int
	}
	entries := []entry{}
	for i := 0; i < minDim; i++ {
		entries = append(entries, entry{Abs(S.Get(i, i)), i})
	}

	// Sort by absolute value
	sort.Slice(entries, func(i, j int) bool {
		// Zero entries go last
		if entries[i].value == 0 {
			return false
		}
		if entries[j].value == 0 {
			return true
		}
		return entries[i].value < entries[j].value
	})

	// Apply permutation to rows and columns
	for i := 0; i < minDim; i++ {
		if entries[i].index != i {
			// Find where to swap
			j := entries[i].index
			S.SwapRows(i, j)
			S.SwapCols(i, j)
			U.SwapRows(i, j)
			V.SwapCols(i, j)

			// Update entries to reflect the swap
			for k := i + 1; k < minDim; k++ {
				if entries[k].index == i {
					entries[k].index = j
					break
				}
			}
		}
	}
}
