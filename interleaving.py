"""
Computations for "The Interleaving Graph and the Two-Page Crossing Number of Complete Graphs".

Usage:
    python interleaving.py          # n = 5..8 (a few seconds)
    python interleaving.py --n9     # also n = 9 (about a minute)

Reproduces: Table 1 (MaxCut vs Z(n)), Table 2 (optimal colouring counts, incl. D_n orbits),
Table 3 / chord-length observations, Table 4 (simple rules), Table 5 (spectral bounds),
and the n = 9 result of Section 7.2.

Requires: numpy.
Complexity of the exhaustive search: O(C(n,4) * 2^k) time, k = n(n-3)/2; the chunked
search below uses O(2^chunk_bits) memory instead of O(2^k).
"""
import sys
from itertools import combinations
from math import comb
import numpy as np

#Guy's formula: (1/4) floor(n/2) floor((n-1)/2) floor((n-2)/2) floor((n-3)/2).
def Z(n):
    return (n // 2) * ((n - 1) // 2) * ((n - 2) // 2) * ((n - 3) // 2) // 4


# check whether two edges interleave: edges e=(i,j), f=(k,l) with i<j, k<l interleave iff i<k<j<l or k<i<l<j.
def interleave(e, f):
    return (e[0] < f[0] < e[1] < f[1]) or (f[0] < e[0] < f[1] < e[1])

# method 1 of constructing: this is an independent construction of I_n straight from Definition 3.4 (used as a cross-check).
def build_from_definition(n):
    #generating all edges of K_n
    edges = list(combinations(range(1, n + 1), 2))

    #we only keep edges which interleave with at least one other edge
    active = [e for e in edges if any(interleave(e, f) for f in edges if f != e)]

    #if the endpoints of active edges interleave, we connect them
    ed = [(a, b) for a, b in combinations(range(len(active)), 2)
          if interleave(active[a], active[b])]
    return active, ed



#method 2 of constructing: here we construct interleaving graph using the bijection with 4-subsets
def build(n):

    #generate active edges by excluding boundary edges
    active = [(i, j) for i, j in combinations(range(1, n + 1), 2) if j - i > 1 and (i, j) != (1, n)]

    #then map every active edge to the index in the list
    index = {e: i for i, e in enumerate(active)}

    #every four vertices a < b < c < d produces exactly one interleaving pair: (a,c) and (b,d) 
    ed = [(index[(a, c)], index[(b, d)]) for a, b, c, d in combinations(range(1, n + 1), 4)]
    return active, ed

# exhaustive search over all 2^k colourings 
def optimal_colourings_chunked(k, ed, chunk_bits=18):
    #we use one bit per active edge (0=P1, 1=P2)
    best, opt = None, []
    # process blocks of at most 2^18 instead of storing all 2^k colourings
    size = 1 << min(chunk_bits, k)
    for start in range(0, 1 << k, size):
        codes = np.arange(start, start + size, dtype=np.int64)
        cr = np.zeros(size, dtype=np.int32)

        # extract the two bits; if they match there is a crossing NumPy does this for every colouring in the block at once
        for a, b in ed:
            cr += (((codes >> a) & 1) == ((codes >> b) & 1))
        m = int(cr.min())
        if best is None or m < best: # found a better minimum, so reset the list
            best, opt = m, []
        if m == best:# keep all the colourings that give this minimum
            opt.extend(codes[cr == m].tolist())
    return best, opt

#working out where each active edge goes under f
def edge_permutation(active, f):
    index = {e: i for i, e in enumerate(active)}
    # sort the endpoints so they match the keys in index
    return [index[tuple(sorted((f(i), f(j))))] for (i, j) in active]


def apply_perm(code, perm, k):
    out = 0
    for i in range(k):
        if (code >> i) & 1:
            out |= 1 << perm[i]
    return out


#grouping the optimal colourings by rotation, reflection and page swap.
def orbits_under_Dn_and_swap(opt, active, n):

    k = len(active)
    #rotate by one step: n goes back to 1
    rot = edge_permutation(active, lambda v: v % n + 1)
    #reverse vertex order
    ref = edge_permutation(active, lambda v: n + 1 - v)

    #k ones in binary (XOR with this flips every bit)
    full = (1 << k) - 1
    opt_set = set(opt)                       # build once
    seen, sizes = set(), []
    for c in opt:
        # already counted this orbit?
        if c in seen:
            continue
        orbit, stack = {c}, [c]
        # keep applying the 3 symmetries until nothing new is found
        while stack:
            x = stack.pop()
            for y in (apply_perm(x, rot, k), apply_perm(x, ref, k), x ^ full):
                if y not in orbit:
                    orbit.add(y)
                    stack.append(y)
        assert orbit <= opt_set, #symmetry should map optima to optima
        seen |= orbit
        sizes.append(len(orbit))
    return sorted(sizes)


def chord_profile(code, active):
    #counts of each chord length on P1 and P2
    prof = {}
    for i, (a, b) in enumerate(active):
        prof.setdefault(b - a, [0, 0])[(code >> i) & 1] += 1
    return {d: tuple(v) for d, v in sorted(prof.items())}

def canonical_profile(p):
    """Treat profiles that differ only by a page swap as the same."""

    original = tuple((d, (a, b)) for d, (a, b) in p.items())
    swapped = tuple((d, (b, a)) for d, (a, b) in p.items())

    # important: swap ALL lengths together, not one at a time
    return min(original, swapped)

# profiles from the paper, to check against the search results
TABLE3 = {
    5: {2: (2, 1), 3: (1, 1)},
    6: {2: (3, 1), 3: (1, 2), 4: (1, 1)},
    7: {2: (4, 1), 3: (2, 2), 4: (1, 2), 5: (1, 1)},
    8: {2: (4, 2), 3: (3, 2), 4: (2, 2), 5: (1, 2), 6: (0, 2)},
}


# simple rules to try (True = P1)
# short-arc and threshold are the same for odd n
RULES = {
    "Parity": lambda i, j, n: (i + j) % 2 == 0,
    "Short-arc": lambda i, j, n: (j - i) <= n // 2,
    "Threshold": lambda i, j, n: (j - i) < -(-n // 2),
}

def rule_crossings(rule, active, ed, n):
    #measure crossing count for a particular rule

    side = [rule(i, j, n) for (i, j) in active]
    return sum(side[a] == side[b] for a, b in ed)

def spectral_bounds(active, ed, n):
    #Find 2 numerical spectral lower bounds

    k = len(active)
    # adjacency matrix of I_n
    M = np.zeros((k, k))

    for a, b in ed:
        M[a, b] = M[b, a] = 1

    E = comb(n, 4)

    lam_min = np.linalg.eigvalsh(M).min()
    # row sums give the degrees, so this gives L = D - M
    L = np.diag(M.sum(axis=1)) - M

    lam_max = np.linalg.eigvalsh(L).max()

    # use the smallest adjacency and largest Laplacian eigenvalues
    adj = E / 2 + k / 4 * lam_min
    lap = E - k / 4 * lam_max

    return adj, lap

if __name__ == "__main__":

    # n=5,...,8 by default; --n9 also includes 9
    ns = list(range(5, 9)) + ([9] if "--n9" in sys.argv else [])

    print("n  |V| |E|  MaxCut nu2  Z(n) | #opt  /swap  /D_n+swap  orbit sizes")

    # save the search results to reuse later
    cache = {}
    for n in ns:
        active, ed = build(n)
        k, E = len(active), len(ed)

        # check the vertex and edge counts
        assert k == n * (n - 3) // 2 and E == comb(n, 4)

        # cross-check the construction using the definition
        active_def, ed_def = build_from_definition(n)
        assert active == active_def and len(ed) == len(set(ed)) and set(ed) == set(ed_def)

        nu2, opt = optimal_colourings_chunked(k, ed)

        maxcut = E - nu2

        # compare with the known value AFTER finding the minimum
        assert nu2 == Z(n)
        
        sizes = orbits_under_Dn_and_swap(opt, active, n)
        cache[n] = (active, ed, opt)

        print(f"{n}  {k:3d} {E:3d}  {maxcut:5d} {nu2:5d} {Z(n):5d} | "
              f"{len(opt):4d} {len(opt)//2:5d} {len(sizes):8d}     {sizes}")

    print("\nChord-length profiles over ALL optimal colourings (up to a global page swap)")

    for n in ns:
        active, ed, opt = cache[n]
        profiles, d2_both = set(), True

        for c in opt:
            p = chord_profile(c, active)

            # count profiles up to a global page swap
            profiles.add(canonical_profile(p))
            # are the d=2 chords on both pages in every optimum?
            d2_both &= 0 not in p[2]

        # check that the example in the paper is actually optimal
        row = ("; Table 3 row is a real optimal profile: "
               f"{canonical_profile(TABLE3[n]) in profiles}") if n in TABLE3 else ""

        print(f"n={n}: {len(profiles)} distinct profile(s); d=2 on both pages in every optimum: "
              f"{d2_both}{row}")

        if n == 8:
            for pr in sorted(profiles):
                print("    ", pr)
                
    print("\nSimple rules (resulting crossing count; optimal = Z(n))")
    print("Rule       " + "  ".join(f"n={n}" for n in ns))

    for name, rule in RULES.items():
        vals = []
        for n in ns:
            active, ed, _ = cache[n]
            vals.append(rule_crossings(rule, active, ed, n))
        print(f"{name:10s} " + "  ".join(f"{v:3d}" for v in vals))

    print("\nSpectral lower bounds on nu2 (adjacency / Laplacian), rounded up in brackets")

    for n in ns:
        active, ed, _ = cache[n]
        adj, lap = spectral_bounds(active, ed, n)

        # round up with a small numerical tolerance (not a certified error bound)
        print(f"n={n}: Z={Z(n):2d}  adjacency {adj:7.3f} [{int(np.ceil(adj - 1e-9))}]   "
              f"Laplacian {lap:7.3f} [{int(np.ceil(lap - 1e-9))}]")

