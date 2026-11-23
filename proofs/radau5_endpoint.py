"""Verify the RADAU5 returned-endpoint polynomial using exact fractions.

The compression cone and the matrix-valued von Neumann inequality reduce the
dissipative bound to S = kappa*I + (A**(-1) + t*I)**(-1) at z = i*y, with
kappa,t >= 0. The separate scalar-matrix case S = p*I has norm at most one
immediately. This script checks the remaining compression family without
using SymPy, the archived certificate, or any solver trajectories.

We first form the rational function in a formal real-coefficient variable z.
On the imaginary axis, conjugation replaces z by -z. After multiplying the
determinant and Gram terms, even powers of z pick up alternating signs at
z = i*y. The resulting numerator of 1 - ||(I-z*S)**(-1) 1||_Pi**2 has
positive coefficients in y**2, kappa and t.
"""

from collections import defaultdict
from fractions import Fraction
from math import factorial


def add(*polynomials):
    result = defaultdict(Fraction)
    for polynomial in polynomials:
        for powers, coefficient in polynomial.items():
            result[powers] += coefficient
    return {powers: coefficient for powers, coefficient in result.items() if coefficient}


def scale(polynomial, factor):
    return {
        powers: factor * coefficient
        for powers, coefficient in polynomial.items()
        if factor * coefficient
    }


def product(*polynomials):
    result = {(0, 0, 0): Fraction(1)}
    for polynomial in polynomials:
        next_result = defaultdict(Fraction)
        for (i, j, k), coefficient in result.items():
            for (a, b, c), other in polynomial.items():
                next_result[i + a, j + b, k + c] += coefficient * other
        result = {powers: coefficient for powers, coefficient in next_result.items() if coefficient}
    return result


def negate_z(polynomial):
    return {(i, j, k): (-1) ** i * c for (i, j, k), c in polynomial.items()}


def main():
    one = {(0, 0, 0): Fraction(1)}
    z = {(1, 0, 0): Fraction(1)}
    kappa = {(0, 1, 0): Fraction(1)}
    t = {(0, 0, 1): Fraction(1)}
    a = add(one, scale(product(kappa, z), -1))
    d = add(product(t, a), scale(z, -1))

    # (I - z*S)^(-1) = (I + t*A) (a*I + d*A)^(-1).
    # The tableau characteristic polynomial is X^3 - p*X^2 + q*X - r.
    p, q, r = Fraction(3, 5), Fraction(3, 20), Fraction(1, 60)
    determinant = add(
        product(a, a, a),
        scale(product(a, a, d), p),
        scale(product(a, d, d), q),
        scale(product(d, d, d), r),
    )
    # Multiplication of B(X) = b0 + b1*X + b2*X^2 by a+d*X gives
    # determinant + d^3 times the characteristic polynomial.
    b0 = add(product(a, a), scale(product(a, d), p), scale(product(d, d), q))
    b1 = add(scale(product(a, d), -1), scale(product(d, d), -p))
    b2 = product(d, d)
    # Reduce (1+t*X) B(X) modulo the same characteristic polynomial.
    numerator = [
        add(b0, scale(product(t, b2), r)),
        add(b1, product(t, b0), scale(product(t, b2), -q)),
        add(b2, product(t, b1), scale(product(t, b2), p)),
    ]
    # Radau quadrature gives the Gram matrix of (1, A*1, A^2*1) in Pi.
    norm_numerator = add(*(
        scale(
            product(numerator[i], negate_z(numerator[j])),
            Fraction(1, factorial(i) * factorial(j) * (i + j + 1)),
        )
        for i in range(3)
        for j in range(3)
    ))
    difference = add(product(determinant, negate_z(determinant)), scale(norm_numerator, -1))
    if any(i % 2 for i, _, _ in difference):
        raise ArithmeticError("The numerator must be even in z.")
    difference_y = {(i, j, k): (-1) ** (i // 2) * c for (i, j, k), c in difference.items()}
    if len(difference_y) != 69 or any(c <= 0 for c in difference_y.values()):
        raise ArithmeticError("Expected 69 strictly positive nonzero coefficients.")
    slow_mode = {i: c for (i, j, k), c in difference_y.items() if j == k == 0}
    if slow_mode != {6: Fraction(1, 3600)}:
        raise ArithmeticError("Unexpected slow-mode numerator.")
    print("Returned-endpoint certificate: 69 nonzero monomials, all positive, all y powers even.")
    print("Slow-mode numerator: y^6/3600.")


if __name__ == "__main__":
    main()
