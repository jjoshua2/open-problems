def gpd_bareiss(M):
    """Exact PD test, fraction-free Bareiss on Hermitian Gaussian integers M (pairs of int)."""
    n = len(M)
    A = [[(int(M[i][j][0]), int(M[i][j][1])) for j in range(n)] for i in range(n)]
    prev = 1
    for k in range(n):
        p = A[k][k][0]
        if p <= 0:
            return False
        for i in range(k + 1, n):
            aik = A[i][k]
            for j in range(i, n):
                akj = A[k][j]
                # aik * conj? Bareiss: A_ij <- (p*A_ij - A_ik * A_kj) / prev, with A_kj = conj(A_jk)
                # For Hermitian elimination use A_ik * conj(A_jk)? Standard: A_ij' = (p A_ij - A_ik A_kj)/prev where A_kj = conj(A_jk)
                bkj = (A[j][k][0], -A[j][k][1])
                pr0 = aik[0] * bkj[0] - aik[1] * bkj[1]
                pr1 = aik[0] * bkj[1] + aik[1] * bkj[0]
                x0 = p * A[i][j][0] - pr0
                x1 = p * A[i][j][1] - pr1
                if x0 % prev or x1 % prev:
                    raise ArithmeticError('Bareiss division not exact')
                A[i][j] = (x0 // prev, x1 // prev)
                if i != j:
                    A[j][i] = (A[i][j][0], -A[i][j][1])
        prev = p
    return True
