"""Prime order of finite field underlying secp384k1 (2^384 - 225114369)"""
P = 2^384 - 225114369

"""Finite field underlying secp384k1"""
F = FiniteField(P)

"""Elliptic curve secp384k1: y^2 = x^3 + 7"""
C = EllipticCurve([F(0), F(7)])

"""Base point of secp384k1"""
G = C.lift_x(1)
if int(G[1]) & 1 == 0:
    # G.y is odd
    G = -G

"""Prime order of secp384k1"""
N = C.order()

"""Finite field of scalars of secp384k1"""
Z = FiniteField(N)

""" Beta value of secp384k1 non-trivial endomorphism: lambda * (x, y) = (beta * x, y)"""
BETA = F(2)^((P-1)/3)

""" Lambda value of secp384k1 non-trivial endomorphism: lambda * (x, y) = (beta * x, y)"""
LAMBDA = Z(3)^((N-1)/3)

assert is_prime(P)
assert is_prime(N)

assert G[1] == 0x74CA6FBA6612E219B7E2E1100CA93B9CA808C90A692DF81D671C842FCEEAED9422614BEE9AECE32569BD9F8E6EEF0065
assert N == 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFE267AD6B9071C17330362EA374CBD1D5136432C91592E0C71

assert BETA != F(1)
assert BETA^3 == F(1)
assert BETA^2 + BETA + 1 == 0

assert LAMBDA != Z(1)
assert LAMBDA^3 == Z(1)
assert LAMBDA^2 + LAMBDA + 1 == 0

assert Integer(LAMBDA)*G == C(BETA*G[0], G[1])
