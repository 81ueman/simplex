package matrix

import (
	"testing"
)

func TestGCD(t *testing.T) {
	tests := []struct {
		a, b         int
		expectedGCD  int
		checkBezout  bool
	}{
		{12, 8, 4, true},
		{15, 10, 5, true},
		{7, 3, 1, true},
		{100, 50, 50, true},
		{0, 5, 5, true},
		{5, 0, 5, true},
		{-12, 8, 4, true},
		{12, -8, 4, true},
		{-12, -8, 4, true},
	}

	for _, tt := range tests {
		gcd, x, y := GCD(tt.a, tt.b)

		if gcd != tt.expectedGCD {
			t.Errorf("GCD(%d, %d) = %d, want %d", tt.a, tt.b, gcd, tt.expectedGCD)
		}

		if tt.checkBezout {
			// Verify Bézout's identity: gcd = a*x + b*y
			result := tt.a*x + tt.b*y
			if result != gcd {
				t.Errorf("Bézout identity failed for GCD(%d, %d): %d*%d + %d*%d = %d, want %d",
					tt.a, tt.b, tt.a, x, tt.b, y, result, gcd)
			}
		}
	}
}

func TestIntMatrixBasics(t *testing.T) {
	m := New(2, 3)

	if m.Rows() != 2 || m.Cols() != 3 {
		t.Errorf("New(2,3) dimensions: got %d×%d, want 2×3", m.Rows(), m.Cols())
	}

	m.Set(0, 1, 5)
	if m.Get(0, 1) != 5 {
		t.Errorf("Get/Set failed: got %d, want 5", m.Get(0, 1))
	}
}

func TestIdentity(t *testing.T) {
	id := Identity(3)

	for i := 0; i < 3; i++ {
		for j := 0; j < 3; j++ {
			expected := 0
			if i == j {
				expected = 1
			}
			if id.Get(i, j) != expected {
				t.Errorf("Identity(%d,%d) = %d, want %d", i, j, id.Get(i, j), expected)
			}
		}
	}
}

func TestMatrixMultiply(t *testing.T) {
	// Test that identity matrix is neutral
	m := FromSlice([][]int{
		{1, 2},
		{3, 4},
	})

	id := Identity(2)
	result := m.Multiply(id)

	for i := 0; i < 2; i++ {
		for j := 0; j < 2; j++ {
			if result.Get(i, j) != m.Get(i, j) {
				t.Errorf("M * I ≠ M at (%d,%d)", i, j)
			}
		}
	}
}

func TestSwapRows(t *testing.T) {
	m := FromSlice([][]int{
		{1, 2, 3},
		{4, 5, 6},
	})

	m.SwapRows(0, 1)

	if m.Get(0, 0) != 4 || m.Get(0, 1) != 5 || m.Get(0, 2) != 6 {
		t.Error("SwapRows failed for row 0")
	}

	if m.Get(1, 0) != 1 || m.Get(1, 1) != 2 || m.Get(1, 2) != 3 {
		t.Error("SwapRows failed for row 1")
	}
}

func TestSwapCols(t *testing.T) {
	m := FromSlice([][]int{
		{1, 2, 3},
		{4, 5, 6},
	})

	m.SwapCols(0, 2)

	if m.Get(0, 0) != 3 || m.Get(0, 2) != 1 {
		t.Error("SwapCols failed for row 0")
	}

	if m.Get(1, 0) != 6 || m.Get(1, 2) != 4 {
		t.Error("SwapCols failed for row 1")
	}
}

func TestSmithNormalFormIdentity(t *testing.T) {
	// Identity matrix should already be in SNF
	m := Identity(3)
	result := SmithNormalForm(m)

	// Check S is identity
	for i := 0; i < 3; i++ {
		if result.S.Get(i, i) != 1 {
			t.Errorf("SNF of identity: diagonal[%d] = %d, want 1", i, result.S.Get(i, i))
		}
	}

	if result.Rank != 3 {
		t.Errorf("SNF of identity: rank = %d, want 3", result.Rank)
	}
}

func TestSmithNormalFormSimple(t *testing.T) {
	// Test with a simple 2x2 matrix
	// [2 4]  should reduce to [2 0]
	// [0 6]                    [0 6]  or better
	m := FromSlice([][]int{
		{2, 4},
		{0, 6},
	})

	result := SmithNormalForm(m)

	// Check that S is diagonal
	if result.S.Get(0, 1) != 0 || result.S.Get(1, 0) != 0 {
		t.Error("SNF result is not diagonal")
	}

	// Check divisibility: d_1 | d_2
	d1 := result.S.Get(0, 0)
	d2 := result.S.Get(1, 1)

	if d1 != 0 && d2 != 0 && d2%d1 != 0 {
		t.Errorf("Divisibility violated: %d does not divide %d", d1, d2)
	}

	// Verify S = U * A * V
	UAV := result.U.Multiply(m).Multiply(result.V)
	for i := 0; i < 2; i++ {
		for j := 0; j < 2; j++ {
			if UAV.Get(i, j) != result.S.Get(i, j) {
				t.Errorf("S ≠ UAV at (%d,%d): S=%d, UAV=%d", i, j, result.S.Get(i, j), UAV.Get(i, j))
			}
		}
	}
}

func TestSmithNormalFormZeroMatrix(t *testing.T) {
	m := New(2, 3)
	result := SmithNormalForm(m)

	if result.Rank != 0 {
		t.Errorf("Rank of zero matrix should be 0, got %d", result.Rank)
	}

	if len(result.InvariantFactors) != 0 {
		t.Errorf("Zero matrix should have no invariant factors, got %d", len(result.InvariantFactors))
	}
}

func TestSmithNormalFormRankOneMatrix(t *testing.T) {
	// Matrix with rank 1
	// [2 4 6]
	// [1 2 3]
	m := FromSlice([][]int{
		{2, 4, 6},
		{1, 2, 3},
	})

	result := SmithNormalForm(m)

	if result.Rank != 1 {
		t.Errorf("Rank should be 1, got %d", result.Rank)
	}

	// First diagonal should be the GCD of all entries
	// GCD(2,4,6,1,2,3) = 1
	if result.S.Get(0, 0) != 1 {
		t.Errorf("First diagonal entry should be 1, got %d", result.S.Get(0, 0))
	}
}

func TestSmithNormalFormWithTorsion(t *testing.T) {
	// Matrix that should have torsion
	// [2 0]
	// [0 3]
	m := FromSlice([][]int{
		{2, 0},
		{0, 3},
	})

	result := SmithNormalForm(m)

	// Should have rank 2
	if result.Rank != 2 {
		t.Errorf("Rank should be 2, got %d", result.Rank)
	}

	// Invariant factors should be [1, 6] or [2, 3] depending on divisibility
	if len(result.InvariantFactors) != 2 {
		t.Errorf("Should have 2 invariant factors, got %d", len(result.InvariantFactors))
	}

	// Check divisibility
	if len(result.InvariantFactors) == 2 {
		d1 := result.InvariantFactors[0]
		d2 := result.InvariantFactors[1]
		if d2%d1 != 0 {
			t.Errorf("Divisibility violated: %d should divide %d", d1, d2)
		}
	}
}

func TestSmithNormalFormRectangular(t *testing.T) {
	// Test with rectangular matrix (more rows than columns)
	// [1 2]
	// [3 4]
	// [5 6]
	m := FromSlice([][]int{
		{1, 2},
		{3, 4},
		{5, 6},
	})

	result := SmithNormalForm(m)

	// Rank should be 2 (columns limit)
	if result.Rank > 2 {
		t.Errorf("Rank should be at most 2, got %d", result.Rank)
	}

	// Verify S = U * A * V
	UAV := result.U.Multiply(m).Multiply(result.V)
	for i := 0; i < m.Rows(); i++ {
		for j := 0; j < m.Cols(); j++ {
			if UAV.Get(i, j) != result.S.Get(i, j) {
				t.Errorf("S ≠ UAV at (%d,%d)", i, j)
			}
		}
	}
}

func TestSmithNormalFormNegativeEntries(t *testing.T) {
	// Test with negative entries
	// [-2  4]
	// [ 6 -8]
	m := FromSlice([][]int{
		{-2, 4},
		{6, -8},
	})

	result := SmithNormalForm(m)

	// All diagonal entries should be positive
	for i := 0; i < 2; i++ {
		if result.S.Get(i, i) < 0 {
			t.Errorf("Diagonal entry %d is negative: %d", i, result.S.Get(i, i))
		}
	}

	// Verify S = U * A * V
	UAV := result.U.Multiply(m).Multiply(result.V)
	for i := 0; i < 2; i++ {
		for j := 0; j < 2; j++ {
			if UAV.Get(i, j) != result.S.Get(i, j) {
				t.Errorf("S ≠ UAV at (%d,%d): S=%d, UAV=%d", i, j, result.S.Get(i, j), UAV.Get(i, j))
			}
		}
	}
}

func TestSmithNormalFormInvariantFactors(t *testing.T) {
	// Test that invariant factors are in divisibility order
	tests := []struct {
		name   string
		matrix [][]int
	}{
		{
			name: "diagonal matrix",
			matrix: [][]int{
				{6, 0, 0},
				{0, 12, 0},
				{0, 0, 24},
			},
		},
		{
			name: "general matrix",
			matrix: [][]int{
				{2, 4, 6},
				{4, 8, 12},
				{6, 12, 18},
			},
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			m := FromSlice(tt.matrix)
			result := SmithNormalForm(m)

			// Check divisibility chain
			for i := 0; i < len(result.InvariantFactors)-1; i++ {
				if result.InvariantFactors[i+1]%result.InvariantFactors[i] != 0 {
					t.Errorf("Invariant factors not in divisibility order: %v", result.InvariantFactors)
				}
			}
		})
	}
}
