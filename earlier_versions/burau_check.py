"""The computation in the remark on the torus knots T(4,n).  Exact arithmetic in Z[i], standard library only.

rho is the unreduced Burau representation of B_4 at t = i.  The program confirms
  rho(sigma_j)^4 = 1;   rho(delta^4) = 1 + N with N != 0, N^2 = 0, central in the image (delta = sigma_1 sigma_2 sigma_3);
  the image of <sigma_1, sigma_2> has 96 elements;
  if rho(y)^4 = 1 + m N with an integer m, then |m| <= 4 for y = h sigma_3^{+-1} and |m| <= 8 for y = a sigma_3 b sigma_3^{-1}
  (h, a, b in <sigma_1, sigma_2>)."""
R = range(4)


def mul(A, B):
    return tuple(tuple((sum(A[i][k][0] * B[k][j][0] - A[i][k][1] * B[k][j][1] for k in R),
                        sum(A[i][k][0] * B[k][j][1] + A[i][k][1] * B[k][j][0] for k in R)) for j in R) for i in R)


def sub(A, B):
    return tuple(tuple((a[0] - b[0], a[1] - b[1]) for a, b in zip(r, q)) for r, q in zip(A, B))


def power(A, n):
    P = I
    for _ in range(n):
        P = mul(P, A)
    return P


def sigma(j):                                   # the block [[1-t, t], [1, 0]] at the place j, t = i
    M = [list(r) for r in I]
    M[j][j], M[j][j + 1], M[j + 1][j], M[j + 1][j + 1] = (1, -1), (0, 1), (1, 0), (0, 0)
    return tuple(map(tuple, M))


def multiple(A):
    """the integer m with A = 1 + m N, or None"""
    B = sub(A, I)
    m, r = divmod(B[p][q][e], N[p][q][e])
    return m if r == 0 and B == tuple(tuple((m * a, m * b) for a, b in row) for row in N) else None


I = tuple(tuple((int(i == j), 0) for j in R) for i in R)
O = sub(I, I)
s = [sigma(j) for j in range(3)]
inv = [power(x, 3) for x in s]
assert all(power(x, 4) == I for x in s)
assert mul(mul(s[0], s[1]), s[0]) == mul(mul(s[1], s[0]), s[1]) and mul(mul(s[1], s[2]), s[1]) == mul(mul(s[2], s[1]), s[2])
assert mul(s[0], s[2]) == mul(s[2], s[0])
delta4 = power(mul(mul(s[0], s[1]), s[2]), 4)
N = sub(delta4, I)
assert N != O and mul(N, N) == O and all(mul(delta4, x) == mul(x, delta4) for x in s)
p, q, e = next((a, b, c) for a in R for b in R for c in (0, 1) if N[a][b][c])
G, todo = {I}, [I]
while todo:
    x = todo.pop()
    for g in s[:2]:
        y = mul(x, g)
        if y not in G:
            G.add(y); todo.append(y)
assert len(G) == 96
m1 = {multiple(power(mul(h, x), 4)) for h in G for x in (s[2], inv[2])} - {None}
left = [mul(a, s[2]) for a in G]
right = [mul(b, inv[2]) for b in G]
m2 = {multiple(power(mul(a, b), 4)) for a in left for b in right} - {None}
print('h sigma_3^{+-1}:            m in', sorted(m1))
print('a sigma_3 b sigma_3^{-1}:   m in', sorted(m2))
assert max(map(abs, m1)) == 4 and max(map(abs, m2)) == 8
print('OK')
