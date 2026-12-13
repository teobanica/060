"""Exact certificate for the degree-eight lemma. Run with Python 3 and SymPy."""
from sympy import Matrix, Poly, Symbol, ZZ, eye, zeros
from sympy.polys.matrices import DomainMatrix

if not __debug__:
    raise RuntimeError("Run without -O so that all assertions are checked.")

t = Symbol("t")
vertices = tuple(range(8))


def pairings(points):
    if not points:
        yield ()
        return
    i = points[0]
    for j in points[1:]:
        rest = tuple(k for k in points[1:] if k != j)
        for q in pairings(rest):
            yield ((i, j),) + q


def adjacent(p):
    return any(j - i in (1, 7) for i, j in p)


def relabel(p, f):
    return tuple(sorted(tuple(sorted((f(i), f(j)))) for i, j in p))


def cap(p, i, j):
    """Delete i,j and join their partners. Return the pairing and loop count."""
    rest = []
    ends = []
    for edge in p:
        if i in edge or j in edge:
            ends.extend(k for k in edge if k != i and k != j)
        else:
            rest.append(edge)
    if not ends:
        return tuple(rest), 1
    rest.append(tuple(sorted(ends)))
    return tuple(sorted(rest)), 0


def loops(p, q):
    total = 0
    for i, j in q:
        p, extra = cap(p, i, j)
        total += extra
    assert not p
    return total


P = sorted(pairings(vertices), key=lambda p: not adjacent(p))
index = {p: j for j, p in enumerate(P)}
n = len(P)
h = sum(map(adjacent, P))
assert (n, h) == (105, 74)


def diagrams():
    # The matrix columns are the images of the basis vectors.
    L, K = zeros(n), zeros(n)
    for col, p in enumerate(P):
        for i in vertices:
            for step, M in [(1, L), (2, K)]:
                j = (i + step) % 8
                q, extra = cap(p, i, j)
                q = tuple(sorted(q + (tuple(sorted((i, j))),)))
                M[index[q], col] += t**extra
            j = (i + 2) % 8
            q = relabel(p, lambda a: {i: j, j: i}.get(a, a))
            K[index[q], col] -= 1
    assert L[h:, :] == zeros(n - h, n)
    Q = 16*eye(n) + (t + 1)*(t**2 - 2)*K
    return L, Q


def endpoint(N, L, Q):
    L, Q = L.subs(t, N), Q.subs(t, N)
    G = Matrix(n, n, lambda i, j: N**loops(P[i], P[j]))
    assert G*L == L.T*G and G*Q == Q.T*G
    U = (-L[:h, :h].inv(method="DM") * L[:h, h:]).col_join(eye(n - h))
    assert L*U == zeros(n, n - h)
    H, J = U.T*G*U, U.T*G*Q*U
    assert J == J.T
    r = H.to_DM().rank()
    assert r == {3: 17, 4: 31}[N]
    # Signs of det(x I + J), from its leading term down.
    coeff = (-J).charpoly().all_coeffs()
    assert all(c > 0 for c in coeff[:r+1]) and all(c == 0 for c in coeff[r+1:])
    # All actual zero tensors give zero pairings with Q.
    assert (G*U).to_DM().rank() == r
    print("N =", N, "  rank =", r, "  positive coefficients =", r+1,
          "  trailing zeros =", n-h-r)


def action(f):
    return eye(n)[:, [index[relabel(p, f)] for p in P]]


def certificate(B):
    # Split into rational rotation types, then reflection signs.
    I = eye(n)
    R = action(lambda i: (i+1) % 8)
    S = action(lambda i: (-i) % 8)
    assert B*R == R*B and B*S == S*B
    A = I + R**4
    projectors = [A*(I+R**2)*(I+R), A*(I+R**2)*(I-R), A*(I-R**2), I-R**4]
    sizes, degrees, bases = [], [], []
    for order, C in zip([1, 2, 4, 8], projectors):
        for sign in [1, -1]:
            Y = C*(I+sign*S)
            ids = list(Y.rref()[1])
            Z = Y[:, ids]
            M = Z[ids, :].inv() * B[ids, :] * Z
            assert (B*Z - Z*M).applyfunc(lambda v: v.expand()).is_zero_matrix
            bases.append(Z)
            D = DomainMatrix.from_Matrix(M).convert_to(ZZ[t])
            det = D.domain.to_sympy(D.det())
            shifted = Poly(det.subs(t, t+4), t)
            assert all(a > 0 for a in shifted.all_coeffs())
            sizes.append(Z.cols)
            degrees.append(shifted.degree())
            print("order", order, "  sign", sign, "  size", Z.cols,
                  "  degree", shifted.degree(), "  all coefficients positive")
    assert Matrix.hstack(*bases).to_DM().rank() == n
    assert sizes == [17, 1, 4, 13, 15, 15, 20, 20]
    assert degrees == [30, 1, 10, 21, 28, 28, 32, 32]
    print("Total degree", sum(degrees))


if __name__ == "__main__":
    L, Q = diagrams()
    for N in [3, 4]:
        endpoint(N, L, Q)
    certificate(L[:h, :].col_join(Q[h:, :]))
    print("All checks passed.")
