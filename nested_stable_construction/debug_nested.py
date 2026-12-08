import numpy as np
import itertools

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

def make_7node_graph(incoming_pattern):
    A7 = np.zeros((7, 7), dtype=int)
    A7[:6, :6] = A6
    for j in range(6):
        if incoming_pattern[j]:
            A7[j, 6] = 1
    return A7

def margin(A, eps, delta, theta=1.0):
    n = A.shape[0]
    W = build_W(A, eps, delta)
    M = np.eye(n) - W
    try:
        x = np.linalg.solve(M, theta * np.ones(n))
    except np.linalg.LinAlgError:
        return None, None, None
    pos = np.all(x > 0)
    J = -np.eye(n) + W
    eigs = np.linalg.eigvals(J)
    maxre = np.max(eigs.real)
    return pos, maxre, x

# First sanity check: original 6-node alone, at the known-good parameters
eps, delta = 0.01, 29/2500
pos, maxre, x = margin(A6, eps, delta)
print(f"Sanity check (original 6 nodes alone): positive={pos}, max_re_eig={maxre:.8f}")

# Now try ALL 64 patterns at exactly this (eps,delta), look at best margin
print("\nScanning all 64 patterns at the known-good (eps,delta) for the 6-block:")
best = (-np.inf, None)
for pattern in itertools.product([0,1], repeat=6):
    A7 = make_7node_graph(pattern)
    pos, maxre, x = margin(A7, eps, delta)
    if pos and maxre is not None:
        if maxre > best[0]:
            best = (maxre, pattern)
print(f"Best max_re_eig over all patterns (want <0): {best[0]:.8f}  pattern={best[1]}")

# Try a finer grid of eps and delta/eps-ratio, tracking best margin per pattern
print("\nFiner grid search across eps and delta/eps ratio, all 64 patterns:")
best_overall = (-np.inf, None, None, None)
for pattern in itertools.product([0,1], repeat=6):
    A7 = make_7node_graph(pattern)
    for eps in [0.3,0.2,0.1,0.05,0.02,0.01,0.005,0.002,0.001,0.0005,0.0002,0.0001,0.00005,0.00001]:
        for ratio in np.linspace(1.01, 5.0, 40):
            delta = ratio*eps
            if not (delta>0 and 0<eps<delta/(1+delta)):
                continue
            pos, maxre, x = margin(A7, eps, delta)
            if pos and maxre is not None and maxre > best_overall[0]:
                best_overall = (maxre, pattern, eps, delta)
print(f"Best overall: max_re_eig={best_overall[0]:.8f} at pattern={best_overall[1]}, eps={best_overall[2]}, delta={best_overall[3]}")
