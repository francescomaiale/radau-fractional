"""The affine block matrix used for the monotonicity certificates in Appendix A.10."""

def matmul(X, Y, zero):
    n, m, p = len(X), len(Y), len(Y[0])
    return [[sum((X[i][k]*Y[k][j] for k in range(m)), zero) for j in range(p)] for i in range(n)]


def transpose(X):
    return [list(r) for r in zip(*X)]


def Lprime(A, theta, d, c, kind, one, zero):
    """Construct L'(theta) = [[c^2 Pi, A^T D Z/2], [Z^T D A/2, sym(A^T D Z) - E]]."""
    s = len(A)
    b = A[s - 1]
    Z = [[(one - theta if i == j else zero) + theta*A[i][j] for j in range(s)] for i in range(s)]
    D = [[d[i] if i == j else zero for j in range(s)] for i in range(s)]
    At = transpose(A)
    G = matmul(matmul(At, D, zero), Z, zero)              # A^T D Z
    if kind == "end":
        E = [[b[i]*b[j] for j in range(s)] for i in range(s)]
    else:
        Pi = [[b[i] if i == j else zero for j in range(s)] for i in range(s)]
        E = matmul(matmul(At, Pi, zero), A, zero)
    n = 2*s
    M = [[zero]*n for _ in range(n)]
    half = one/2
    for i in range(s):
        for j in range(s):
            M[i][j] = c*c*b[i] if i == j else zero
            M[i][s + j] = G[i][j]*half
            M[s + j][i] = G[i][j]*half
            M[s + i][s + j] = (G[i][j] + G[j][i])*half - E[i][j]
    return M
