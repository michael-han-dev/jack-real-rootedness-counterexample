#!/usr/bin/env python3
"""Exact counterexample to the Jack hit-polynomial real-rootedness conjecture.

Run with Python 3.8 or later:
    python jack_counterexample.py

Only the Python standard library is required. All arithmetic is exact.
The script reconstructs the polynomial from a nine-term Jack formula; it
does not merely check the roots of a supplied list of coefficients.
All checks are explicit and remain active with python -O or python -OO.

TARGET AND SCOPE
================
Per Alexandersson, James Haglund, and George Wang,
"Some conjectures on the Schur expansion of Jack polynomials",
Journal of Combinatorics 12(2) (2021), 215-233,
DOI: https://doi.org/10.4310/JOC.2021.v12.n2.a2
Author preprint: https://arxiv.org/abs/1810.12763
Conjecture 1: preprint page 2; journal page 217.
https://arxiv.org/pdf/1810.12763#page=2

Let J_mu^(a) be the integral Jack symmetric function in the usual
Macdonald parameter convention, and let <.,.> be the ordinary Hall scalar
product, for which Schur functions are orthonormal. Define

    F(a) = <a^n J_mu^(1/a), s_lambda>
         = sum_{k=0}^{n-1} c_k * binom(a+k,n).

The real-rootedness clause of Conjecture 1 asserts that H(z)=sum c_k z^k
has only real zeros. This file disproves that clause with

    n=16, mu=(8,8), lambda=(2,2,2,2,2,2,2,2).

Here c_k is called a_k in the paper. The paper writes H's sum through n,
although its defining expansion ends at n-1; we use the zero extension
c_n=0. The verifier explicitly checks c_16=0.

All c_k in this example are nonnegative integers. This file addresses
only the real-rootedness clause of Conjecture 1.

The authors report computational confirmation of Conjecture 1
through n=11 (preprint page 5, Section 3.1, after Proposition 3.1).
Our n=16 example lies outside that reported range.

DERIVATION OF THE JACK COEFFICIENT
================================
This derivation supplies the bridge between the published conjecture and
the elementary arithmetic performed below. The original discovery used
a different method, the Jack operator in the Schur basis. An independent
calculation in an elementary-function basis also gave the same result.

1. The two-column Jack polynomial.

Put r=8 and write m_k=m_(2^k,1^(16-2k)), for k=0,...,8. Here m_rho is a
monomial symmetric function. For N>=16 variables, the Jack operator

    D_a = (a/2) sum_i x_i^2 d_i^2
          + sum_{i!=j} x_i^2/(x_i-x_j) d_i

acts on these monomials by

    D_a m_k = theta_k m_k + (18-2k)(17-2k) m_(k-1),
    theta_k = a*k + 16*N
              - ((16-k)(17-k)+k(k+1))/2.

The second term is absent for k=0. The off-diagonal term comes from
splitting an exponent 2 into two exponents 1. The partitions dominated
by (2^8) are precisely these nine shapes, and

    theta_8 - theta_k = (8-k)(a+8-k).

The monic triangular eigenvector recurrence therefore gives

    P_(2^8)^(a)
      = sum_{t=0}^8 (2t)! / (t! prod_{j=1}^t(a+j))
                    * m_(2^(8-t),1^(2t)).

The integral normalization is the hook product 8! prod_{j=1}^8(a+j).
Multiplying cancels the denominators and proves the polynomial identity

    J_(2^8)^(a)
      = sum_{t=0}^8 C_t(a) m_(2^(8-t),1^(2t)),
    C_t(a) = 8! (2t)!/t! * prod_{j=t+1}^8(a+j).

2. Jack duality and Jacobi-Trudi.

Define omega_a on power sums by omega_a(p_j)=(-1)^(j-1)*a*p_j.
Standard Jack duality states

    omega_a(J_(2^8)^(a)) = a^16 J_(8,8)^(1/a).

Since omega_a is self-adjoint for the Hall scalar product and
omega_a(s_(2^8))=s_(8,8)[aX], this gives

    F(a)=<J_(2^8)^(a), s_(8,8)[aX]>.

The brackets [aX] mean plethystic substitution p_j -> a*p_j.
The Jacobi-Trudi identity gives

    s_(8,8)[aX]=h_8[aX]^2-h_9[aX]*h_7[aX],

where h_j is the complete homogeneous symmetric function.

3. A finite elementary sum.

The bases m_rho and h_sigma are Hall-dual. Also

    sum_{j>=0} h_j[aX] u^j = (1+h_1*u+h_2*u^2+...)^a.

Only h_1 and h_2 can contribute to the monomials needed in the pairing.
Define, using the falling factorial (a)_d=a(a-1)...(a-d+1),

    M(a;i,j)=(a)_(i+j)/(i!j!),
    T_w(a;k,l)=sum_{i=0}^k M(a;i,w-2i)
                           * M(a;k-i,l-w+2i),

with terms omitted if either lower index is negative. Then

    F(a)=sum_{t=0}^8 C_t(a)
         * (T_8(a;8-t,2t)-T_9(a;8-t,2t)).                 (*)

Each summand has degree at most (8-t)+(8+t)=16. At a nonnegative integer
m, M(m;i,j)=binom(m,i)*binom(m-i,j), so (*) uses integers alone.
The function jack_schur_coefficient() implements exactly this formula.

4. The resulting identities.

The script verifies at the 17 distinct arguments a=0,...,16 that (*) is

    F(a)=112*a^2*(a-1)^2*(a-2)^2*(a-3)^2*(a+1)*(2a+1)
         *(104*a^6-684*a^5+2258*a^4-2901*a^3
           +8033*a^2+4530*a+12600).

Both sides have degree at most 16, so this is a polynomial identity,
not merely numerical evidence. It then recovers the binomial-basis
coefficients, and verifies their reconstruction at those same 17 points.
The binomial-basis polynomial also has degree at most 16. Thus this second
comparison likewise certifies an identity for every parameter a.

The answer is H(z)=2090188800*z*p(z), with

    p(z)=385*z^11+32780*z^10+750200*z^9+7283070*z^8
         +32657731*z^7+70179928*z^6+73942876*z^5
         +38111080*z^4+9240610*z^3+958976*z^2+35038*z+286.

WHY THIS DISPROVES REAL-ROOTEDNESS
================================
If a nonzero real polynomial p has only real roots r_j, repeated according
to multiplicity, then away from its roots

    (p'(x)^2-p(x)*p''(x))/p(x)^2 = sum_j 1/(x-r_j)^2 >= 0.

Continuity gives the same nonnegative inequality at the roots. Here,
however, exact integer arithmetic at x=-11 gives

    p(-11)   =  9200624449280,
    p'(-11)  = -8809140411200,
    p''(-11) = 10499161857440,

    p'(-11)^2-p(-11)*p''(-11)
      = -18997890498273576785203200 < 0.

Therefore p has a nonreal zero, so H does too. For orientation only, the
nonreal pair is approximately -10.52898876935464 +/- 2.39070820940634*i.
Those numerical approximations are not used in the proof.

PROOF CHECKS AND REGRESSION CHECKS
================================
The Conjecture 1 proof uses the derived finite Jack formula, its
mathematically proved degree bound, the exact binomial-basis identity,
and the strict inequality p'(x)^2-p(x)*p''(x)<0 at x=-11.
Checking 17 values alone cannot establish the degree bound; the
derivation above is essential.

Comparisons with the displayed compact F, fixed coefficient lists,
common factors, derivative values, and the published negative integer
are labeled regression checks. They detect changes to the reported
example; they are not substitutes for the proof checks.

STATUS
======
Prepared 2026-11-27. Targeted literature searches did not locate a prior
disproof. The September 2025 version of Chen, Khare, and Sahi's
"Majorization via positivity of Jack and Macdonald polynomial differences"
records the AHW conjecture in Section 4.3, Conjecture 5:
https://arxiv.org/html/2509.19649v1
The coauthor-maintained page
https://www.symmetricfunctions.com/jack.htm
also states the conjecture in the sources checked. These observations
are not proof that no one found an earlier disproof. This note makes
no claim of publication priority and has not received external peer
review. The exact polynomial identity and negative certificate above
are the mathematical result.
"""

from functools import reduce
from math import comb, factorial, gcd, prod


R = 8
n = 2 * R


def check(condition, message):
    """Fail explicitly; unlike assert, this is not disabled by python -O."""
    if not condition:
        raise SystemExit("FAIL: " + message)


def multinomial_12(m, twos, ones):
    """Coefficient of h_2^twos h_1^ones in (1+h_1+h_2)^m."""
    if min(twos, ones) < 0 or twos + ones > m:
        return 0
    return comb(m, twos) * comb(m - twos, ones)


def h_pair_coefficient(m, twos, ones, first_degree):
    """[h_2^twos h_1^ones] h_w[mX] h_(16-w)[mX]."""
    result = 0
    for i in range(twos + 1):
        j = first_degree - 2 * i
        if 0 <= j <= ones:
            result += multinomial_12(m, i, j) * multinomial_12(
                m, twos - i, ones - j
            )
    return result


def jack_schur_coefficient(m):
    """Evaluate the derived nine-term formula (*) at integer m >= 0."""
    check(isinstance(m, int) and m >= 0, "input m must be a nonnegative integer")
    result = 0
    for t in range(R + 1):
        monomial_coefficient = (
            factorial(R)
            * factorial(2 * t)
            // factorial(t)
            * prod(m + j for j in range(t + 1, R + 1))
        )
        pairing = h_pair_coefficient(m, R - t, 2 * t, R)
        pairing -= h_pair_coefficient(m, R - t, 2 * t, R + 1)
        result += monomial_coefficient * pairing
    return result


def factored_coefficient(a):
    """The compact degree-16 expression for the target Schur coefficient."""
    sextic = (
        104 * a**6 - 684 * a**5 + 2258 * a**4 - 2901 * a**3
        + 8033 * a**2 + 4530 * a + 12600
    )
    return (
        112 * a**2 * (a - 1)**2 * (a - 2)**2 * (a - 3)**2
        * (a + 1) * (2 * a + 1) * sextic
    )


def evaluate(coefficients, x):
    """Horner evaluation of coefficients in ascending degree order."""
    answer = 0
    for coefficient in reversed(coefficients):
        answer = answer * x + coefficient
    return answer


def derivative(coefficients):
    return [i * coefficients[i] for i in range(1, len(coefficients))]


def main():
    # Essential mathematical input: the formula derived in the docstring
    # is a polynomial of degree at most n, since each summand has degree
    # at most (R-t)+(R+t)=n. The code does not infer this from samples.
    # This proved degree bound makes the n+1 point identity checks below
    # conclusive. Here n=16 is the degree bound; N in the docstring's
    # Jack differential operator is instead the number of variables.
    values = [jack_schur_coefficient(m) for m in range(n + 1)]

    # Regression check against a second, compact expression for F.
    # The proof also reconstructs the binomial-basis identity directly
    # from the derived Jack formula, independently of this fixed form.
    check(values == [factored_coefficient(m) for m in range(n + 1)],
          "regression: derived F agrees with the displayed compact expression")
    print("PASS: regression check of the compact degree-16 F(a).")

    # At a=m, binom(m+k,16)=0 for k<16-m, and the diagonal entry is 1.
    # Including c_16 at a=0 also explicitly verifies that it is zero.
    c = [0] * (n + 1)
    for m in range(n + 1):
        k = n - m
        c[k] = values[m] - sum(
            c[j] * comb(m + j, n) for j in range(k + 1, n + 1)
        )
    check(c[n] == 0, "Conjecture 1 proof: zero extension c_16=0")
    check(all(coefficient >= 0 for coefficient in c),
          "Conjecture 1: coefficients remain nonnegative integers")
    for m in range(n + 1):
        check(
            values[m] == sum(
                coefficient * comb(m + k, n)
                for k, coefficient in enumerate(c)
            ),
            "Conjecture 1 proof: binomial-basis identity at a=%d" % m,
        )
    print("PASS: binomial-basis identity reconstructed exactly.")
    print("PASS: the paper's extra coefficient c_16 is zero.")
    print("Hit coefficients c_0,...,c_16:", c)

    content = reduce(gcd, c)
    check(content > 0, "Conjecture 1 proof: H is nonzero")
    primitive = [coefficient // content for coefficient in c]
    check(primitive[0] == 0, "Conjecture 1 proof: H has the factor z")
    p = primitive[1:]
    while p and p[-1] == 0:
        p.pop()
    check(bool(p), "Conjecture 1 proof: the residual polynomial is nonzero")

    # Regression checks of the polynomial displayed in the write-up.
    # These constants are not inputs to the Jack coefficient calculation.
    check(content == 2090188800, "regression: displayed common factor of H")
    check(p == [
        286, 35038, 958976, 9240610, 38111080, 73942876,
        70179928, 32657731, 7283070, 750200, 32780, 385,
    ], "regression: displayed coefficients of p")
    print("PASS: H(z)=2090188800*z*p(z), with p of degree 11.")
    print("Primitive p coefficients, ascending degree:", p)

    dp = derivative(p)
    ddp = derivative(dp)
    x = -11
    p0, p1, p2 = evaluate(p, x), evaluate(dp, x), evaluate(ddp, x)
    laguerre = p1**2 - p0 * p2

    # Proof check: this strict inequality contradicts real-rootedness.
    check(laguerre < 0, "Conjecture 1 proof: exact Laguerre value is negative")

    # Regression checks of the values quoted in the write-up. The proof
    # needs the strict sign above, not equality with these fixed numbers.
    check((p0, p1, p2) == (
        9200624449280, -8809140411200, 10499161857440
    ), "regression: displayed p(-11), p'(-11), and p''(-11)")
    check(laguerre == -18997890498273576785203200,
          "regression: displayed negative Laguerre value")
    print("p(-11), p'(-11), p''(-11):", (p0, p1, p2))
    print("Exact Laguerre expression:", laguerre)
    print("VERIFIED: the hit polynomial has a nonreal zero.")


if __name__ == "__main__":
    main()
