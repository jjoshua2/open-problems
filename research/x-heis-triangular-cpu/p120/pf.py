import numpy as np

def pfaffian(A):
    A = np.array(A, dtype=complex)
    n = A.shape[0]
    pf = 1.0 + 0j
    for k in range(0, n - 1, 2):
        p = k + 1 + int(np.argmax(np.abs(A[k + 1:, k])))
        if abs(A[p, k]) < 1e-300:
            return 0.0 + 0j
        if p != k + 1:
            A[[k + 1, p], :] = A[[p, k + 1], :]
            A[:, [k + 1, p]] = A[:, [p, k + 1]]
            pf = -pf
        pf *= A[k, k + 1]
        if k + 2 < n:
            tau = A[k + 2:, k] / A[k + 1, k]
            w = A[k + 2:, k + 1]
            A[k + 2:, k + 2:] += np.outer(tau, w) - np.outer(w, tau)
    return pf

if __name__ == '__main__':
    rng = np.random.default_rng(0)
    for n in (2, 4, 6, 8, 12):
        M = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
        A = M - M.T
        pf = pfaffian(A)
        det = np.linalg.det(A)
        print(n, abs(pf * pf - det) / abs(det))
