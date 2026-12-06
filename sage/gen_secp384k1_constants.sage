""" Prints the constants that the C code uses for secp384k1.

Compare the output with the values in the source files that are named in it.
"""

load("secp384k1_params.sage")

def words(v, n=12, per_line=4, indent="    "):
    """v as n 32-bit words in C syntax, most significant word first."""
    w = ["0x%08xul" % ((int(v) >> (32 * i)) & 0xffffffff) for i in reversed(range(n))]
    return "\n".join(indent + ", ".join(w[i:i + per_line]) + ("," if i + per_line < n else "") for i in range(0, n, per_line))

FOLD = 2^384 - P
E = (P + 1) // 4
ones = len(E.binary()) - len(E.binary().lstrip('1'))

print("Field prime, used in src/field_7x56_impl.h and src/field_7x56_int128_impl.h:")
print("  2^384 - p                = 0x%X" % FOLD)
print("  2^384 - p - 1            = 0x%X" % (FOLD - 1))
print("  (2^384 - p) << 8         = 0x%X" % (FOLD << 8))
print("  lowest 56 bits of p      = 0x%X" % (P % 2^56))
print("  p^-1 mod 2^62            = 0x%X" % inverse_mod(P, 2^62))
print("  2^384 / 2^(6*62)         = %d" % (2^384 // 2^372))
print()
print("Square root exponent, used in src/field_k384_impl.h:")
print("  (p+1)/4 mod 4 = %d, %d leading ones, then %s" % (E % 4, ones, E.binary()[ones:]))
print()
print("Field constants, used in src/field_k384.h:")
print("  lowest 32 bits of p      = 0x%x" % (P % 2^32))
print("  beta =")
print(words(BETA))

def limbs64(v, n):
    """v as n 64-bit limbs, least significant limb first."""
    return ", ".join("0x%016X" % ((int(v) >> (64 * i)) & (2^64 - 1)) for i in range(n))

print()
print("Group order, used in src/scalar_6x64_impl.h (64-bit limbs, least significant first):")
print("  n          = " + limbs64(N, 6))
print("  2^384 - n  = " + limbs64(2^384 - N, 4))
print("  n >> 1     = " + limbs64(N >> 1, 6))

def signed62(v):
    """v as seven signed 62-bit limbs, least significant first.

    A run of limbs with all bits set below the top limb is written as zeros,
    with the carry added to the top limb and 2^62 subtracted from the limb
    below the run. This is the form the moduli have in the C code.
    """
    d = [(int(v) >> (62 * i)) & (2^62 - 1) for i in range(7)]
    i = 5
    while i > 0 and d[i] == 2^62 - 1:
        i -= 1
    if i < 5:
        d[i] -= 2^62
        for j in range(i + 1, 6):
            d[j] = 0
        d[6] += 1
    assert sum(d[i] * 2^(62 * i) for i in range(7)) == v
    return ", ".join(("-0x%X" % -x) if x < 0 else ("0x%X" % x) for x in d)

print()
print("Moduli for the modular inversion (signed 62-bit limbs, least significant first):")
print("  p, in src/field_7x56_impl.h  = " + signed62(P))
print("  n, in src/scalar_6x64_impl.h = " + signed62(N))
print("  n^-1 mod 2^62                = 0x%X" % inverse_mod(N, 2^62))
