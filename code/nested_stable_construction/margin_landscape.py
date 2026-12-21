import numpy as np

n0 = 6
N6 = np.array([
    [0,0,0,0,1,1],[0,0,0,0,0,1],[0,0,0,0,0,1],
    [1,1,0,0,1,0],[0,0,1,1,0,0],[0,0,0,1,1,0],
])
A6 = np.zeros((n0, n0), dtype=int)
for i in range(n0):
    for j in range(n0):
        if i != j:
            A6[i, j] = 1 - N6[j, i]

def build_W(A, eps, delta):
    n = A.shape[0]
    W = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            W[i, j] = (-1 + eps) if A[j, i] == 1 else (-1 - delta)
    return W

def margin(A, eps, delta, theta=1.0):
    n = A.shape[0]
    W = build_W(A, eps, delta)
    M = np.eye(n) - W
    try:
        x = np.linalg.solve(M, theta * np.ones(n))
    except np.linalg.LinAlgError:
        return None, None
    if not np.all(x > 0):
        return None, None
    J = -np.eye(n) + W
    eigs = np.linalg.eigvals(J)
    return np.max(eigs.real), x

print("Scanning the FULL (eps,delta) legal plane broadly for the best (most negative) margin:")
best = (np.inf, None, None)
for eps in np.linspace(0.001, 0.9, 200):
    delta_min = eps / (1 - eps)
    for delta in np.linspace(delta_min*1.001, delta_min*20, 200):
        maxre, x = margin(A6, eps, delta)
        if maxre is not None and maxre < best[0]:
            best = (maxre, eps, delta)
print(f"Best (most stable) margin found: {best[0]:.6f} at eps={best[1]:.6f}, delta={best[2]:.6f}")

# Zoom near the best point
eps0, delta0 = best[1], best[2]
print(f"\nZooming near eps={eps0}, delta={delta0}:")
best2 = (np.inf, None, None)
for eps in np.linspace(max(1e-6,eps0*0.3), eps0*3, 100):
    delta_min = eps/(1-eps)
    for delta in np.linspace(max(delta_min*1.001, delta0*0.3), delta0*3, 100):
        if delta <= delta_min:
            continue
        maxre, x = margin(A6, eps, delta)
        if maxre is not None and maxre < best2[0]:
            best2 = (maxre, eps, delta)
print(f"Refined best margin: {best2[0]:.8f} at eps={best2[1]:.8f}, delta={best2[2]:.8f}")
