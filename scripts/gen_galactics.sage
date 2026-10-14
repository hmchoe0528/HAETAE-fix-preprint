"""
GALACTICS polynomial approximation adapted for HAETAE.

Adapted from the companion code of GALACTICS (Barthe, Belaid, Espitau, Fouque,
Rossi, Tibouchi, CCS 2019):
https://github.com/espitau/GALACTICS/blob/master/Artifacts/Polyomial_Generation/polynomial_approximation.sage
Changes: port from Python 2 (Sage 8.3) to Python 3, output format, and the
parameters at the end of the file (function, interval, coefficient size,
target precision). The algorithm is unchanged. As in the original (where
Sage's round() falls back to a double for these values), the Babai
coefficients are rounded through a double; res_gen_galactics.txt is the
output with SageMath 10.9.

Goal: find degree-d polynomial P on z in [0, 333/512] such that
  max_{z in I} (P(z) - exp(-z)) / exp(-z)  is minimized,
  with integer coefficients up to nbits bits.

We target K >= 45 bits of relative precision.
"""

from sage.all import *

class GALACTICS_approximation():

    def __init__(self, a, b, prec, target_precision, nbits, f,
                 fdiff=None, invf=None, invfdiff=None):
        self.a = a
        self.b = b
        gp.set("a", a)
        gp.set("b", b)
        self.C = 2
        self.Cs = b - a
        gp.set("Cs", self.Cs)
        self.prec = prec
        gp.set_precision(prec)
        self.Fprec = ComplexBallField(prec)
        self.R = PolynomialRing(self.Fprec, 'z')
        self.target_precision = target_precision
        self.nbits = nbits
        gp("f(x) = " + f)
        if fdiff is None:
            gp("fdiff(x) = deriv(f)(x)")
        else:
            gp("fdiff(x) =" + fdiff)
        if invf is None:
            gp("invf(x) = 1 / f(x)")
        else:
            gp("invf(x) = " + invf)
        if invfdiff is None:
            gp("invfdiff(x) = deriv(invf)(x)")
        else:
            gp("invfdiff(x) =" + invfdiff)

    def get_coeffs(self, P):
        coeffs = P.coefficients(sparse=False)
        return sum([self.Fprec(coeffs[i]).squash().mid() * x ^ i
                    for i in range(len(coeffs))])

    def sobolev_scalar_product(self, u, v):
        def du(x):
            return u(x).derivative()
        def dv(x):
            return v(x).derivative()
        gp.set("u(x)", self.get_coeffs(u(x)))
        gp.set("v(x)", self.get_coeffs(v(x)))
        gp.set("du(x)", self.get_coeffs(du(x)))
        gp.set("dv(x)", self.get_coeffs(dv(x)))
        gp("W(x) = u(x) * v(x) * invf(x) ^ 2 / Cs +(u(x) * invfdiff(x)\
            + du(x) * invf(x)) * (v(x) * invfdiff(x) + dv(x) * invf(x))\
             * Cs")
        val = self.Fprec(gp("intnum(x = a, b, W(x))"))
        return val

    def sobolev_scalar_product_with_f(self, u):
        gp.set("u(x)", self.get_coeffs(u(x)))
        def du(x):
            return u(x).derivative()
        gp.set("du(x)", self.get_coeffs(du(x)))
        gp("W(x) = u(x) * invf(x) / Cs + \
            (u(x) * invfdiff(x) + du(x) * invf(x)) \
            * (f(x) * invfdiff(x) + fdiff(x) * invf(x))\
             * Cs")
        val = self.Fprec(gp("intnum(x=a, b, W(x))"))
        return val

    def find_degree(self, force_degree=None):
        z = self.R.gen()
        ortho_basis = []
        ortho_coeffs = []
        precision = -1
        projection = 0
        print("iteration on the degrees :\n")
        i = 0
        while(precision <= self.target_precision or
              (force_degree is not None and i <= force_degree)):
            can_basis = z ^ i
            projection_on_basis = sum([self.sobolev_scalar_product(b, can_basis) /
                                       c * b for (c, b) in
                                       zip(ortho_coeffs, ortho_basis)])
            g = can_basis - projection_on_basis
            norm_g = self.sobolev_scalar_product(g, g)
            ortho_basis.append(g)
            ortho_coeffs.append(norm_g)
            projection += self.sobolev_scalar_product_with_f(g) / norm_g * g
            precision = self.precision_proj(projection)
            print("degree %d -> precision %d" % (i, precision))
            if (gp("f(x) == f(- x)")):
                i += 2
            else:
                i += 1
        print("Found a degree !\n")
        return precision, i, projection

    def precision_proj(self, g):
        gp.set("g(x)", self.get_coeffs(g(x)))
        gp.set("dg(x)", self.get_coeffs(g.derivative()(x)))
        gp("W(x) = (g(x) * invf(x) - 1) ^ 2 / Cs + (g(x) * invfdiff(x) + \
            dg(x) * invf(x)) ^ 2 * Cs")
        d = self.Fprec(gp("intnum(x = a, b, W(x))"))
        d = d * self.C
        return ceil((- log(d, 2) / 2).squash().mid())

    def compute_gram_matrix(self, Basis):
        d = len(Basis)
        gram = [[self.sobolev_scalar_product(lambda x: Basis[i],
                                             lambda x: Basis[j])
                for j in range(d)] for i in range(d)]
        return matrix(gram)

    def rationalize(self, elt):
        return Rational(real(elt.squash().mid()))

    def integer_mat(self, G):
        d = G.nrows()
        dens = []
        for i in range(d):
            for j in range(d):
                dens.append(self.rationalize(G[i, j]).denominator())
        denom = lcm(dens)
        return matrix(ZZ, denom * (G.apply_map(self.rationalize))), denom

    def gen_lll_reduced_lattice(self, m):
        d = len(m)
        z = self.R.gen()
        if(gp("f(x) == f(- x)")):
            B = ([m[2 * i] * z ^ (2 * i) for i in range(floor(d / 2))])
        else:
            B = ([m[i] * z ^ i for i in range(d)])
        G = self.compute_gram_matrix(B)
        G, denom = self.integer_mat(G)
        U = G.LLL_gram()
        U = matrix(self.R, U)
        return (U.T) * vector(B)

    def babai_reduce(self, L, float_proj):
        d = len(L)
        reduced_basis = L
        gram_vectors = []
        for i in range(d):
            gram_vectors.append(reduced_basis[i])
            for j in range(i):
                c = (self.sobolev_scalar_product(lambda x: gram_vectors[i],
                                                 lambda x: gram_vectors[j]) /
                     self.sobolev_scalar_product(lambda x: gram_vectors[j],
                                                 lambda x: gram_vectors[j]))
                gram_vectors[i] -= c * gram_vectors[j]
        b = float_proj
        for i in range(d):
            c = (self.sobolev_scalar_product(
                lambda x: b, lambda x: gram_vectors[d - 1 - i]) /
                self.sobolev_scalar_product(
                lambda x: gram_vectors[d - 1 - i],
                lambda x: gram_vectors[d - 1 - i]))
            c = int(round(float(c.squash().mid().real())))
            b = b - self.Fprec(c) * reduced_basis[d - 1 - i]
        return float_proj - b

    def find_best_m(self, float_proj, d):
        m = [0 for i in range(d)]
        for i in range(d):
            if (gp("f(x) == f(- x)")):
                if i % 2 == 0:
                    m[i] = 2 ^ (ceil(
                        log(abs(
                            float_proj.coefficients(sparse=false)[i].squash().mid() *
                                2 ^ self.prec), 2)) - self.prec - self.nbits)
                else:
                    m[i] = 1
            else:
                m[i] = 2 ^ (ceil(
                    log(abs(float_proj.coefficients(sparse=false)[i].squash().mid() *
                            2 ^ self.prec), 2)) - self.prec - self.nbits)
        print("log(m[i]) = ", [log(m[i], 2) for i in range(d)])
        return m

    def integer_coefficients(self, poly, m):
        return [int(poly.coefficients(sparse=False)[i].squash().mid().real() / m[i])
                for i in range(len(poly.coefficients(sparse=False)))]

    def update_m(self, coeffs, m):
        new_coeffs = coeffs
        new_m = m
        for i in range(len(coeffs)):
            coeff = coeffs[i]
            if coeff != 0.:
                j = 0
                while (coeff >> j) % 2 == 0:
                    j += 1
                new_m[i] *= 2 ** j
                new_coeffs[i] = new_coeffs[i] >> j
        return new_coeffs, new_m

    def approximate(self, force_degree=None):
        print("....................................")
        print("Step 1 : look for a polynomial with float coefficients")
        print("that gives more than %i bits of relative precision\n" % self.target_precision)
        preci, d, float_proj = self.find_degree(force_degree)
        print("Conclusion: degree %i polynomial achieves %i bits of precision\n" % (d - 1, preci))
        print("Float polynomial P =")
        print(self.get_coeffs(float_proj))
        print("\n....................................")

        print("Step 2 : Round float coefficients to integers (LLL + Babai)")
        print("Generating Lattice...")
        m = self.find_best_m(float_proj, d)
        L = self.gen_lll_reduced_lattice(m)
        print("LLL reduction Done\n")
        print("Babai Rounding...\n")
        rounded_proj = self.babai_reduce(L, float_proj)

        coeffs = self.integer_coefficients(rounded_proj, m)
        coeffs, m = self.update_m(coeffs, m)
        z = self.R.gen()
        rounded_proj = self.R(sum([self.Fprec(coeffs[i]).squash() * m[i] * z ^ i
                                   for i in range(len(coeffs))]))
        max_size_coefficients = ceil(max(
            [log(abs(RR(coeff)), 2) for coeff in coeffs if RR(coeff) != 0.0]))
        final_security = self.precision_proj(rounded_proj)
        print(" -----------------------")
        print(" | Final security : %s  |" % final_security)
        print(" | Max size coeffs : %s |" % max_size_coefficients)
        print(" -----------------------")
        print("....................................\n")

        print("Exact polynomial (integer * 2^scale):")
        for i in range(len(coeffs)):
            if coeffs[i] != 0:
                print("  d_%d = %d * 2^%d  (= %.6e)" % (
                    i, coeffs[i], log(m[i], 2),
                    float(coeffs[i]) * float(2**int(log(m[i], 2)))))

        return coeffs, [log(m[i], 2) for i in range(len(coeffs))]


# ── HAETAE parameters ────────────────────────────────────────────────────────
# f(z) = exp(-z) on z in [0, 333/512]
# 333/512 = X_max / 2^48  where X_max = 166 * 2^39
# target: relative precision K >= 45 bits
# coefficient size: 48 bits (smulh48 operates on 48-bit values)

a = 0
b = RR(333) / RR(512)          # ≈ 0.650390625
f      = "exp(-x)"
invf   = "exp(x)"
fdiff  = "-exp(-x)"
invfdiff = "exp(x)"
nbits  = 48
prec   = 256
target_precision = 45

print("=" * 60)
print("GALACTICS for HAETAE: f(z) = exp(-z) on [0, 333/512]")
print("Target: K >= %d bits,  coeff size <= %d bits" % (target_precision, nbits))
print("=" * 60)

galactics = GALACTICS_approximation(a, b, prec, target_precision,
                                    nbits, f, fdiff, invf, invfdiff)
galactics.approximate()
