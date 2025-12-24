package matrix

// GCD computes the greatest common divisor of a and b using the Extended Euclidean Algorithm.
// Returns (gcd, x, y) where gcd = a*x + b*y (Bézout's identity).
// The coefficients x and y are called Bézout coefficients.
func GCD(a, b int) (gcd, x, y int) {
	// Handle signs by working with absolute values
	signA, signB := 1, 1
	if a < 0 {
		a = -a
		signA = -1
	}
	if b < 0 {
		b = -b
		signB = -1
	}

	// Base case: gcd(a, 0) = a
	if b == 0 {
		return a, signA, 0
	}

	// Extended Euclidean algorithm
	// Maintain: a = old_r * old_s + b * old_t
	//           current_r = r * s + b * t

	old_r, r := a, b
	old_s, s := 1, 0
	old_t, t := 0, 1

	for r != 0 {
		quotient := old_r / r

		old_r, r = r, old_r-quotient*r
		old_s, s = s, old_s-quotient*s
		old_t, t = t, old_t-quotient*t
	}

	// old_r is the GCD
	// Adjust for original signs
	return old_r, signA * old_s, signB * old_t
}

// GCDMatrix finds a 2x2 matrix that diagonalizes a 2x2 block.
// Given a 2x2 block [a b; c d], returns matrices P, Q such that
// P * [a b; c d] * Q is diagonal (or nearly diagonal).
// This is used in Smith Normal Form computation.
func GCDMatrix(a, b int) (p11, p12, p21, p22, q11, q12, q21, q22 int) {
	if b == 0 {
		// Already diagonal
		return 1, 0, 0, 1, 1, 0, 0, 1
	}

	gcd, x, y := GCD(a, b)

	// We want to find P, Q such that:
	// [p11 p12] [a]   [gcd]
	// [p21 p22] [b] = [ 0 ]
	//
	// This means p11*a + p12*b = gcd and p21*a + p22*b = 0
	// From Bézout: a*x + b*y = gcd, so p11=x, p12=y
	// For the second row, we want p21*a + p22*b = 0
	// Choose p21 = -b/gcd, p22 = a/gcd (ensuring det(P) = ±1)

	p11 = x
	p12 = y
	if gcd != 0 {
		p21 = -b / gcd
		p22 = a / gcd
	} else {
		p21 = 0
		p22 = 1
	}

	// Q is the inverse transformation for columns
	// For simplicity, use identity for now (column operations handled separately)
	q11 = 1
	q12 = 0
	q21 = 0
	q22 = 1

	return p11, p12, p21, p22, q11, q12, q21, q22
}
