package homology

import (
	"testing"

	"github.com/81ueman/simplex/complex"
)

func TestPointHomology(t *testing.T) {
	// A single point: H_0 = Z, all others = 0
	point := complex.BuildSimplex(0)

	result := ComputeHomology(point)

	// H_0 should be Z
	h0 := result.Group(0)
	if h0.BettiNumber() != 1 {
		t.Errorf("H_0(point): β_0 = %d, want 1", h0.BettiNumber())
	}
	if !h0.IsFree() {
		t.Errorf("H_0(point) should be free, got torsion: %v", h0.Torsion())
	}

	// H_1 should be trivial
	h1 := result.Group(1)
	if !h1.IsTrivial() {
		t.Errorf("H_1(point) should be trivial, got %s", h1.String())
	}
}

func TestIntervalHomology(t *testing.T) {
	// Interval [0,1]: contractible, H_0 = Z, all others = 0
	interval := complex.BuildSimplex(1)

	result := ComputeHomology(interval)

	// H_0 = Z
	h0 := result.Group(0)
	if h0.BettiNumber() != 1 {
		t.Errorf("H_0(interval): β_0 = %d, want 1", h0.BettiNumber())
	}

	// H_1 = 0
	h1 := result.Group(1)
	if !h1.IsTrivial() {
		t.Errorf("H_1(interval) should be trivial, got %s", h1.String())
	}
}

func TestCircleHomology(t *testing.T) {
	// Circle S^1: H_0 = Z, H_1 = Z, all others = 0
	circle := complex.BuildCircle(6)

	result := ComputeHomology(circle)

	// H_0 = Z
	h0 := result.Group(0)
	if h0.BettiNumber() != 1 {
		t.Errorf("H_0(S^1): β_0 = %d, want 1", h0.BettiNumber())
	}

	// H_1 = Z
	h1 := result.Group(1)
	if h1.BettiNumber() != 1 {
		t.Errorf("H_1(S^1): β_1 = %d, want 1", h1.BettiNumber())
	}
	if !h1.IsFree() {
		t.Errorf("H_1(S^1) should be free, got torsion: %v", h1.Torsion())
	}

	// H_2 = 0
	h2 := result.Group(2)
	if !h2.IsTrivial() {
		t.Errorf("H_2(S^1) should be trivial, got %s", h2.String())
	}
}

func TestSphere2Homology(t *testing.T) {
	// 2-Sphere S^2: H_0 = Z, H_1 = 0, H_2 = Z
	s2 := complex.BuildSphere(2)

	result := ComputeHomology(s2)

	// H_0 = Z
	h0 := result.Group(0)
	if h0.BettiNumber() != 1 {
		t.Errorf("H_0(S^2): β_0 = %d, want 1", h0.BettiNumber())
	}

	// H_1 = 0
	h1 := result.Group(1)
	if !h1.IsTrivial() {
		t.Errorf("H_1(S^2) should be trivial, got %s", h1.String())
	}

	// H_2 = Z
	h2 := result.Group(2)
	if h2.BettiNumber() != 1 {
		t.Errorf("H_2(S^2): β_2 = %d, want 1", h2.BettiNumber())
	}
	if !h2.IsFree() {
		t.Errorf("H_2(S^2) should be free, got torsion: %v", h2.Torsion())
	}
}

func TestTorusHomology(t *testing.T) {
	// Torus T^2: H_0 = Z, H_1 = Z⊕Z, H_2 = Z
	torus := complex.BuildTorus()

	result := ComputeHomology(torus)

	// H_0 = Z
	h0 := result.Group(0)
	if h0.BettiNumber() != 1 {
		t.Errorf("H_0(T^2): β_0 = %d, want 1", h0.BettiNumber())
	}

	// H_1 = Z⊕Z (two independent 1-cycles)
	h1 := result.Group(1)
	if h1.BettiNumber() != 2 {
		t.Errorf("H_1(T^2): β_1 = %d, want 2", h1.BettiNumber())
	}
	if !h1.IsFree() {
		t.Errorf("H_1(T^2) should be free, got torsion: %v", h1.Torsion())
	}

	// H_2 = Z
	h2 := result.Group(2)
	if h2.BettiNumber() != 1 {
		t.Errorf("H_2(T^2): β_2 = %d, want 1", h2.BettiNumber())
	}
}

func TestProjectivePlaneHomology(t *testing.T) {
	// Real projective plane RP^2:
	// H_0 = Z, H_1 = Z/2Z (torsion!), H_2 = 0
	rp2 := complex.BuildProjectivePlane()

	result := ComputeHomology(rp2)

	// H_0 = Z
	h0 := result.Group(0)
	if h0.BettiNumber() != 1 {
		t.Errorf("H_0(RP^2): β_0 = %d, want 1", h0.BettiNumber())
	}

	// H_1 = Z/2Z
	h1 := result.Group(1)
	if h1.BettiNumber() != 0 {
		t.Errorf("H_1(RP^2): β_1 = %d, want 0 (torsion only)", h1.BettiNumber())
	}
	if len(h1.Torsion()) != 1 || h1.Torsion()[0] != 2 {
		t.Errorf("H_1(RP^2) should have Z/2Z torsion, got %v", h1.Torsion())
	}

	// H_2 = 0 (non-orientable, so top homology vanishes)
	h2 := result.Group(2)
	if !h2.IsTrivial() {
		t.Errorf("H_2(RP^2) should be trivial, got %s", h2.String())
	}
}

func TestDisjointUnionHomology(t *testing.T) {
	// Two disjoint points: H_0 = Z⊕Z
	point := complex.BuildSimplex(0)
	twoPoints := complex.BuildDisjointUnion(point, point)

	result := ComputeHomology(twoPoints)

	// H_0 = Z⊕Z (two connected components)
	h0 := result.Group(0)
	if h0.BettiNumber() != 2 {
		t.Errorf("H_0(two points): β_0 = %d, want 2", h0.BettiNumber())
	}
}

func TestEulerCharacteristic(t *testing.T) {
	tests := []struct {
		name     string
		complex  *complex.SimplicialComplex
		expected int
	}{
		{"point", complex.BuildSimplex(0), 1},
		{"interval", complex.BuildSimplex(1), 1},
		{"triangle", complex.BuildSimplex(2), 1},
		{"circle", complex.BuildCircle(6), 0},
		{"sphere S^2", complex.BuildSphere(2), 2},
		{"torus", complex.BuildTorus(), 0},
		{"RP^2", complex.BuildProjectivePlane(), 1},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			result := ComputeHomology(tt.complex)
			chi := result.EulerCharacteristic()
			if chi != tt.expected {
				t.Errorf("χ(%s) = %d, want %d", tt.name, chi, tt.expected)
			}
		})
	}
}

func TestHomologyGroupString(t *testing.T) {
	tests := []struct {
		name        string
		bettiNumber int
		torsion     []int
		expected    string
	}{
		{"trivial", 0, []int{}, "0"},
		{"Z", 1, []int{}, "Z"},
		{"Z^2", 2, []int{}, "Z^2"},
		{"Z/2Z", 0, []int{2}, "Z/2Z"},
		{"Z ⊕ Z/2Z", 1, []int{2}, "Z ⊕ Z/2Z"},
		{"Z^2 ⊕ Z/2Z ⊕ Z/3Z", 2, []int{2, 3}, "Z^2 ⊕ Z/2Z ⊕ Z/3Z"},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			hg := &HomologyGroup{
				dimension:   0,
				bettiNumber: tt.bettiNumber,
				torsion:     tt.torsion,
			}

			if hg.String() != tt.expected {
				t.Errorf("String() = %q, want %q", hg.String(), tt.expected)
			}
		})
	}
}

func TestBettiNumbers(t *testing.T) {
	torus := complex.BuildTorus()
	result := ComputeHomology(torus)

	betti := result.BettiNumbers()

	if betti[0] != 1 {
		t.Errorf("β_0 = %d, want 1", betti[0])
	}
	if betti[1] != 2 {
		t.Errorf("β_1 = %d, want 2", betti[1])
	}
	if betti[2] != 1 {
		t.Errorf("β_2 = %d, want 1", betti[2])
	}
}
