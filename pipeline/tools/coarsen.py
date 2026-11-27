"""Coarsen a structured C-grid in SU2 format by taking every other point in both directions.

Usage: python coarsen.py <input.su2> <output.su2> <Ni> <Nj>
  e.g. python coarsen.py grids/n0012_897-257.su2 grids/n0012_449-129.su2 897 257
NASA's grid family is built this way; applied twice to the 897x257 grid this reproduces NASA's
official 225x65 grid exactly (same nodes, cells and airfoil edges).
"""
import sys, numpy as np
src, dst, Ni, Nj = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
L = open(src).read().split('\n')
k = 0
def nxt():
    global k
    while not L[k].strip(): k += 1
    k += 1; return L[k-1]
assert nxt().startswith('NDIME')
ne = int(nxt().split('=')[1]); el = np.array([list(map(int, nxt().split()[1:5])) for _ in range(ne)])
npn = int(nxt().split('=')[1]); co = np.array([list(map(float, nxt().split()[:2])) for _ in range(npn)])
nm = int(nxt().split('=')[1]); marks = {}
for _ in range(nm):
    tag = nxt().split('=')[1].strip(); m = int(nxt().split('=')[1])
    marks[tag] = np.array([list(map(int, nxt().split()[1:3])) for _ in range(m)])
assert ne == (Ni-1)*(Nj-1), (ne, Ni, Nj)
ids = -np.ones((Ni, Nj), int)
for e in range(ne):
    i, j = e % (Ni-1), e // (Ni-1)
    for (di, dj), n in zip(((0,0),(1,0),(1,1),(0,1)), el[e]):
        if ids[i+di, j+dj] < 0: ids[i+di, j+dj] = n
        else: assert ids[i+di, j+dj] == n, ("ordering mismatch", e)
I = np.arange(0, Ni, 2); J = np.arange(0, Nj, 2)
sub = ids[np.ix_(I, J)]
used = np.unique(sub); new = -np.ones(npn, int); new[used] = np.arange(len(used))
nc = co[used]; s = new[sub]
quads = [[s[a,b], s[a+1,b], s[a+1,b+1], s[a,b+1]] for b in range(len(J)-1) for a in range(len(I)-1)]
airset = set(marks['airfoil'].ravel())
air = [(s[a,0], s[a+1,0]) for a in range(len(I)-1) if sub[a,0] in airset and sub[a+1,0] in airset and s[a,0] != s[a+1,0]]
far = [(s[a,-1], s[a+1,-1]) for a in range(len(I)-1)] + [(s[0,b], s[0,b+1]) for b in range(len(J)-1)] + [(s[-1,b], s[-1,b+1]) for b in range(len(J)-1)]
with open(dst, 'w') as f:
    f.write(f"NDIME= 2\nNELEM= {len(quads)}\n")
    for e, q in enumerate(quads): f.write(f"9 {q[0]} {q[1]} {q[2]} {q[3]} {e}\n")
    f.write(f"NPOIN= {len(nc)}\n")
    for t, c in enumerate(nc): f.write(f"{c[0]:.15e} {c[1]:.15e} {t}\n")
    f.write(f"NMARK= 2\nMARKER_TAG= airfoil\nMARKER_ELEMS= {len(air)}\n")
    for a, b in air: f.write(f"3 {a} {b}\n")
    f.write(f"MARKER_TAG= farfield\nMARKER_ELEMS= {len(far)}\n")
    for a, b in far: f.write(f"3 {a} {b}\n")
p = nc[np.array(quads)]
area = 0.5*np.sum(p[:,:,0]*np.roll(p[:,:,1],-1,1)-np.roll(p[:,:,0],-1,1)*p[:,:,1],1)
print(dst, "nodes", len(nc), "quads", len(quads), "airfoil edges", len(air), "orig airfoil edges", len(marks['airfoil']), "areas same sign:", bool((area>0).all() or (area<0).all()))
