#!/usr/bin/env python3
# Distributed under the MIT software license, see the accompanying
# file COPYING or https://www.opensource.org/licenses/mit-license.php.
"""Generate test vectors for field, scalar and group arithmetic.

All expected values are computed with Python integers, so they do not depend
on the C code in any way. The output is deterministic.

Usage: tests_arith_generate.py <bits> > src/tests_arith_vectors_<bits>.h
"""

import hashlib
import math
import sys

CURVES = {
    256: {
        "p": 2**256 - 2**32 - 977,
        "n": 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141,
        "lambda": 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72,
        "beta": 0x7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE,
        "b": 7,
        "g": (0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
              0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8),
    },
    384: {
        "p": 2**384 - 225114369,
        "n": 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFE267AD6B9071C17330362EA374CBD1D5136432C91592E0C71,
        "lambda": 0x1ED8C9E3EE45B84875020EEA10BAB47A8688231FF136628392FCFBFE630B58519D3A4D5BD879C1D4C5C7F45BB95B0608,
        "beta": 0x7096ECCEFA2057C85292100CF31E330D82BA2E5A7FA3ED0D44A178F27282F01B4B1AC1A17616E57647A1CF30EFA78CFC,
        "b": 7,
        "g": (1, 0x74CA6FBA6612E219B7E2E1100CA93B9CA808C90A692DF81D671C842FCEEAED9422614BEE9AECE32569BD9F8E6EEF0065),
    },
}

# Limb widths used by the C implementations. Values next to multiples of these
# sit on limb boundaries.
LIMB_BITS = (52, 56, 62, 64)


class Rng:
    """Deterministic byte source: SHA256(tag || counter)."""

    def __init__(self, tag):
        self.tag = tag.encode()
        self.counter = 0

    def bits(self, nbits):
        out = b""
        while 8 * len(out) < nbits:
            out += hashlib.sha256(self.tag + self.counter.to_bytes(8, "big")).digest()
            self.counter += 1
        return int.from_bytes(out, "big") >> (8 * len(out) - nbits)

    def below(self, bound):
        return self.bits(bound.bit_length() + 64) % bound


def edge_values(bits, modulus):
    """Values that are likely to hit carries, reductions and limb boundaries."""
    full = 2**bits - 1
    vals = [0, 1, 2, 3, modulus - 2, modulus - 1, modulus, modulus + 1, full, full - 1,
            modulus // 2, modulus // 2 + 1, modulus // 3, full - modulus, full - modulus + 1]
    for w in LIMB_BITS:
        for i in range(1, bits // w + 1):
            if i * w < bits:
                vals += [2**(i * w) - 1, 2**(i * w)]
    # Alternating all-ones and all-zeros limbs, in both phases.
    for w in (52, 56, 64):
        for phase in (0, 1):
            v = 0
            for i in range(bits // w + 1):
                if i % 2 == phase:
                    v |= (2**w - 1) << (i * w)
            vals.append(v & full)
    # The modulus with single bits cleared or set near the top and bottom.
    vals += [modulus - 2**(bits - 1), modulus - 2**64, modulus ^ 2**(bits // 2)]
    # Remove duplicates, keep the order.
    return list(dict.fromkeys(v for v in vals if 0 <= v <= full))


def pairs(edges, rng, bits, nrandom):
    """Pairs of inputs: edge with edge, edge with random, random with random."""
    full = 2**bits - 1
    out = []
    critical = edges[:2] + edges[5:9]
    out += [(a, b) for a in critical for b in critical]
    for i, a in enumerate(edges):
        out.append((a, edges[(7 * i + 3) % len(edges)] if i % 2 else rng.bits(bits)))
    for _ in range(nrandom):
        out.append((rng.bits(bits), rng.bits(bits)))
    assert all(0 <= a <= full and 0 <= b <= full for a, b in out)
    return list(dict.fromkeys(out))


class Split:
    """Model of secp256k1_scalar_split_lambda, see src/scalar_impl.h.

    The constants are derived from the trace of Frobenius, in the same way as
    find_split_constants_explicit_tof in sage/gen_split_lambda_constants.sage.
    """

    def __init__(self, bits, p, n, lam):
        assert p % 3 == 1 and (lam * lam + lam + 1) % n == 0
        t = p + 1 - n
        c = math.isqrt((4 * p - t * t) // 3)
        assert 3 * c * c == 4 * p - t * t
        self.a1, self.b1 = (t - c) // 2 - 1, -c
        self.a2, self.b2 = (t + c) // 2 - 1, (t - c) // 2 - 1
        assert (self.a1 + self.b1 * lam) % n == 0
        assert (self.a2 + self.b2 * lam) % n == 0
        assert self.a1 * self.b2 - self.b1 * self.a2 == n
        assert self.b1 < 0 < self.b2
        self.n, self.lam, self.half = n, lam, bits // 2
        self.shift = bits + bits // 2
        self.g1 = (2**self.shift * self.b2 + n // 2) // n
        self.g2 = (2**self.shift * -self.b1 + n // 2) // n

    def __call__(self, k):
        n = self.n
        c1 = mul_shift(k, self.g1, self.shift)
        c2 = mul_shift(k, self.g2, self.shift)
        r2 = (c1 * -self.b1 + c2 * -self.b2) % n
        r1 = (k - r2 * self.lam) % n
        assert min(r1, n - r1) < 2**self.half and min(r2, n - r2) < 2**self.half
        return r1, r2


def rounding_edges(split):
    """Scalars whose lambda split changes if g1 or g2 is off by one, in either direction.

    g1 is close to 2^shift * b2 / n. For odd t and k = n * (2*b2 - t) / (2*b2),
    the number k * g1 / 2^shift is close to b2 - t/2, which is a rounding
    boundary. The same holds for g2 with -b1 in place of b2. The search keeps
    the first such k for each of the four one-off errors.
    """
    def r2(k, d1, d2):
        c1 = mul_shift(k, split.g1 + d1, split.shift)
        c2 = mul_shift(k, split.g2 + d2, split.shift)
        return (c1 * -split.b1 + c2 * -split.b2) % split.n
    found = {}
    for b, errors in ((split.b2, ((-1, 0), (1, 0))), (-split.b1, ((0, -1), (0, 1)))):
        for t in range(1, 200, 2):
            k = (split.n * (2 * b - t) + b) // (2 * b)
            for error in errors:
                if error not in found and r2(k, *error) != r2(k, 0, 0):
                    found[error] = k
    assert len(found) == 4
    return [found[error] for error in sorted(found)]


def mul_shift(a, b, shift):
    """round(a * b / 2^shift), with halves rounded up."""
    return ((a * b) >> shift) + (((a * b) >> (shift - 1)) & 1)


def fe_vector(p, a, b, i):
    am, bm = a % p, b % p
    addint_k = (0, 1, 7, 0x7FFF)[i % 4]
    mulint_k = (0, 1, 2, 3, 8, 31, 32)[i % 7]
    return [
        ("a", a), ("b", b),
        ("a_is_canonical", int(a < p)),
        ("a_mod", am),
        ("add", (am + bm) % p),
        ("neg", -am % p),
        ("mul", am * bm % p),
        ("sqr", am * am % p),
        ("inv", pow(am, p - 2, p)),
        ("half", am * ((p + 1) // 2) % p),
        ("sqrt", pow(am, (p + 1) // 4, p)),
        ("a_is_square", int(am == 0 or pow(am, (p - 1) // 2, p) == 1)),
        ("cmp", (am > bm) - (am < bm)),
        ("addint_k", addint_k), ("addint", (am + addint_k) % p),
        ("mulint_k", mulint_k), ("mulint", am * mulint_k % p),
    ]


def scalar_vector(bits, n, split, a, b, i):
    am, bm = a % n, b % n
    shifts = (bits, bits + 1, bits + 63, bits + 64, bits + 65, bits + bits // 2, 2 * bits - 1, 2 * bits)
    shift = shifts[i % len(shifts)]
    r1, r2 = split(am)
    return [
        ("a", a), ("b", b),
        ("a_overflow", int(a >= n)),
        ("a_mod", am),
        ("add", (am + bm) % n),
        ("add_overflow", int(am + bm >= n)),
        ("neg", -am % n),
        ("mul", am * bm % n),
        ("inv", pow(am, n - 2, n)),
        ("half", am * ((n + 1) // 2) % n),
        ("is_high", int(am > n // 2)),
        ("split_lo", am % 2**(bits // 2)), ("split_hi", am >> (bits // 2)),
        ("lambda_r1", r1), ("lambda_r2", r2),
        ("shift", shift), ("mul_shift", mul_shift(am, bm, shift)),
    ]


def pt_add(p, P, Q):
    """Sum of two points in affine coordinates. None is the point at infinity."""
    if P is None:
        return Q
    if Q is None:
        return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        slope = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def pt_mul(p, k, P):
    R = None
    for bit in bin(k)[2:]:
        R = pt_add(p, R, R)
        if bit == "1":
            R = pt_add(p, R, P)
    return R


def ge_vectors(bits, curve):
    p, n, lam, beta, b, G = (curve[k] for k in ("p", "n", "lambda", "beta", "b", "g"))
    rng = Rng("secp256k1/arith/ge/%d" % bits)

    def on_curve(P):
        return P is None or (P[1] * P[1] - P[0]**3 - b) % p == 0

    def neg(P):
        return None if P is None else (P[0], -P[1] % p)

    def endo(P):
        return beta * P[0] % p, P[1]

    def rand_point():
        return pt_mul(p, 1 + rng.below(n - 1), G)

    assert on_curve(G) and pt_mul(p, n, G) is None and pt_mul(p, lam, G) == endo(G)
    P1, P2, P3 = rand_point(), rand_point(), rand_point()
    pairs = [(G, G), (G, neg(G)), (G, pt_add(p, G, G)), (None, G), (G, None), (None, None),
             (P1, endo(P1)), (P1, endo(endo(P1))), (P1, neg(endo(P1))),
             (P2, P2), (P2, neg(P2)), (P3, None), (None, P3)]
    pairs += [(rand_point(), rand_point()) for _ in range(12)]
    scalars = [0, 1, 2, 3, n - 1, n - 2, lam, n // 2, 2**(bits // 2), 2**(bits // 2) - 1]
    gscalars = [1, n - 1, 2**(bits // 2), 0, lam, 2, (n + 1) // 2, 2**(bits // 2) - 1, n - 2, 3]

    def coords(prefix, P):
        x, y = P if P is not None else (0, 0)
        return [(prefix + "x", x), (prefix + "y", y), (prefix + "inf", int(P is None))]

    vectors = []
    for i, (P, Q) in enumerate(pairs):
        k = scalars[i] if i < len(scalars) else rng.below(n)
        kg = gscalars[i] if i < len(gscalars) else rng.below(n)
        total, double, multiple = pt_add(p, P, Q), pt_add(p, P, P), pt_mul(p, k, P)
        gen = pt_mul(p, kg, G)
        combined = pt_add(p, multiple, gen)
        assert all(on_curve(R) for R in (P, Q, total, double, multiple, gen, combined))
        vectors.append(coords("p", P) + coords("q", Q) + coords("sum_", total) + coords("dbl_", double)
                       + [("lam_x", 0 if P is None else endo(P)[0]), ("k", k)] + coords("mul_", multiple)
                       + [("kg", kg)] + coords("gen_", gen) + coords("lin_", combined))
    return vectors


INT_FIELDS = ("a_is_canonical", "a_is_square", "cmp", "addint_k", "mulint_k",
              "a_overflow", "add_overflow", "is_high", "shift",
              "pinf", "qinf", "sum_inf", "dbl_inf", "mul_inf", "gen_inf", "lin_inf")


def emit(name, vectors, nbytes):
    print("static const struct %s %ss[] = {" % (name, name))
    for vec in vectors:
        items = []
        for key, value in vec:
            if key in INT_FIELDS:
                items.append("%d" % value)
            else:
                items.append('"%0*x"' % (2 * nbytes, value))
        print("    {" + ", ".join(items) + "},")
    print("};")


def main():
    if len(sys.argv) != 2 or int(sys.argv[1]) not in CURVES:
        sys.exit("Usage: %s <%s>" % (sys.argv[0], "|".join(map(str, CURVES))))
    bits = int(sys.argv[1])
    p, n, lam = (CURVES[bits][k] for k in ("p", "n", "lambda"))
    assert p % 4 == 3
    split = Split(bits, p, n, lam)

    fe_rng = Rng("secp256k1/arith/fe/%d" % bits)
    fe_pairs = pairs(edge_values(bits, p), fe_rng, bits, 24)
    sc_rng = Rng("secp256k1/arith/scalar/%d" % bits)
    sc_edges = edge_values(bits, n) + [lam, n - lam] + rounding_edges(split)
    sc_pairs = pairs(list(dict.fromkeys(sc_edges)), sc_rng, bits, 24)

    print("/* Note: this file was autogenerated using tools/tests_arith_generate.py. Do not edit. */")
    print("")
    emit("arith_fe_vector", [fe_vector(p, a, b, i) for i, (a, b) in enumerate(fe_pairs)], bits // 8)
    print("")
    emit("arith_scalar_vector",
         [scalar_vector(bits, n, split, a, b, i) for i, (a, b) in enumerate(sc_pairs)], bits // 8)
    print("")
    emit("arith_ge_vector", ge_vectors(bits, CURVES[bits]), bits // 8)


if __name__ == "__main__":
    main()
