"""All three rectangles or one random rectangle. Derived from the bounded predicate enumeration."""
import sys
import math
import itertools
from fractions import Fraction
from itertools import combinations

RESULTS = []


def chk(label, ok, detail=""):
    RESULTS.append((label, bool(ok)))
    print("CHK %-58s %-4s %s" % (label, "PASS" if ok else "FAIL", detail))
    return ok


# ---------------------------------------------------------------------------
# Exact 8th-root arithmetic.  For even exponent e, zeta8**e is a 4th root:
#   e mod 8 : 0 -> 1, 2 -> i, 4 -> -1, 6 -> -i     stored as (re, im) integers.
# ---------------------------------------------------------------------------
_FOURTH = {0: (1, 0), 2: (0, 1), 4: (-1, 0), 6: (0, -1)}


def z4(e):
    assert e % 2 == 0
    return _FOURTH[e % 8]


R_ORDER = [(1, 0), (-1, 0), (0, 1), (0, -1)]  # values 1, -1, i, -i


# ===========================================================================
# PART 1 -- the 32 invariant predicates on a 2x2 sign matrix
# ===========================================================================
# Cells in order c0=(0,0)=a_i, c1=(0,1)=a_j, c2=(1,0)=b_i, c3=(1,1)=b_j.
# A configuration is a 4-bit integer; bit p = 1 means sign -1 at cell p.
def bits_of(cfg):
    return tuple((cfg >> p) & 1 for p in range(4))


def cfg_of(b):
    return sum(b[p] << p for p in range(4))


def g_rowswap(cfg):
    x = bits_of(cfg)
    return cfg_of((x[2], x[3], x[0], x[1]))


def g_colswap(cfg):
    x = bits_of(cfg)
    return cfg_of((x[1], x[0], x[3], x[2]))


def g_invert(cfg):          # global reversal = invert all four signs
    return cfg ^ 15


def orbits(gens):
    seen = [False] * 16
    n = 0
    for c in range(16):
        if seen[c]:
            continue
        n += 1
        stack = [c]
        while stack:
            u = stack.pop()
            if seen[u]:
                continue
            seen[u] = True
            for g in gens:
                stack.append(g(u))
    return n


def invariant_masks(gens):
    out = []
    for mask in range(1 << 16):
        ok = True
        for g in gens:
            for c in range(16):
                if ((mask >> c) & 1) != ((mask >> g(c)) & 1):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            out.append(mask)
    return out


GENS_RC = [g_rowswap, g_colswap]
GENS_FULL = [g_rowswap, g_colswap, g_invert]

n_orb_rc = orbits(GENS_RC)
n_orb_full = orbits(GENS_FULL)
inv_rc = invariant_masks(GENS_RC)
inv_full = invariant_masks(GENS_FULL)

chk("P1 orbits under {row, col} swap", n_orb_rc == 7, "= %d" % n_orb_rc)
chk("P1 orbits under {row, swap, invert}", n_orb_full == 5, "= %d" % n_orb_full)
chk("P1 invariant predicates {row,col} only", len(inv_rc) == 128, "= %d" % len(inv_rc))
chk("P1 invariant predicates {row,col,invert}", len(inv_full) == 32, "= %d" % len(inv_full))

PREDICATES = inv_full

# ---------------------------------------------------------------------------
# The 2x3 sign array (two rows a, b over three columns) and its rectangles.
# ---------------------------------------------------------------------------
WORDS = [(a, b)
         for a in itertools.product((1, -1), repeat=3)
         for b in itertools.product((1, -1), repeat=3)]
COLUMN_PAIRS = [(0, 1), (0, 2), (1, 2)]          # (12, 13, 23)


def rect_cfg(a, b, i, j):
    bits = (1 if a[i] == -1 else 0, 1 if a[j] == -1 else 0,
            1 if b[i] == -1 else 0, 1 if b[j] == -1 else 0)
    return cfg_of(bits)


def pred_true(mask, a, b, i, j):
    return ((mask >> rect_cfg(a, b, i, j)) & 1) == 1


def RH(a, b):
    sa = sum(a)
    sb = sum(b)
    return z4(sa - sb), z4(sa + sb)


def measure_stats(weighted):
    """weighted: list of (word, Fraction weight). Returns (R law, D, total)."""
    tot = Fraction(0)
    rc = {v: Fraction(0) for v in R_ORDER}
    dre = Fraction(0)
    dim = Fraction(0)
    for w, p in weighted:
        tot += p
        R, H = RH(*w)
        rc[R] += p
        dre += p * H[0]
        dim += p * H[1]
    law = [rc[v] / tot for v in R_ORDER]
    return law, (dre / tot, dim / tot), tot


BENCH_R = [Fraction(3, 8), Fraction(1, 8), Fraction(1, 4), Fraction(1, 4)]
BENCH_D_QUARTER = (Fraction(1, 4), Fraction(0))
BENCH_D_ZERO = (Fraction(0), Fraction(0))


def triple_set(mask):
    out = []
    for w in WORDS:
        a, b = w
        if all(pred_true(mask, a, b, i, j) for (i, j) in COLUMN_PAIRS):
            out.append(w)
    return out


# uniform over the whole 2x3 array, as a reference anchor
_law_uni, _D_uni, _ = measure_stats([(w, Fraction(1)) for w in WORDS])
print("INFO P1 uniform-all R law = %s  D = %s"
      % ([str(x) for x in _law_uni], (str(_D_uni[0]), str(_D_uni[1]))))

# ---- simultaneous triple-uniform classification ---------------------------
n_empty = 0
n_matchR = 0
n_matchR_D14 = 0
n_matchR_D0 = 0
n_D14_any = 0
n_D0_any = 0
n_altset = 0
n_alt_matchR = 0
n_alt_matchR_D14 = 0
n_alt_matchR_D0 = 0

for mask in PREDICATES:
    W = triple_set(mask)
    if not W:
        n_empty += 1
    else:
        law, D, _ = measure_stats([(w, Fraction(1)) for w in W])
        mR = (law == BENCH_R)
        mD14 = (D == BENCH_D_QUARTER)
        mD0 = (D == BENCH_D_ZERO)
        if mD14:
            n_D14_any += 1
        if mD0:
            n_D0_any += 1
        if mR:
            n_matchR += 1
            if mD14:
                n_matchR_D14 += 1
            if mD0:
                n_matchR_D0 += 1

    # alternative: choose one column pair uniformly (1/3 each), enforce only it
    Wp = {}
    proper = True
    for (i, j) in COLUMN_PAIRS:
        s = [w for w in WORDS if pred_true(mask, w[0], w[1], i, j)]
        Wp[(i, j)] = s
        if not s:
            proper = False
    if proper:
        n_altset += 1
        wts = {}
        for (i, j), s in Wp.items():
            share = Fraction(1, 3) / len(s)
            for w in s:
                wts[w] = wts.get(w, Fraction(0)) + share
        alaw, aD, _ = measure_stats(list(wts.items()))
        amR = (alaw == BENCH_R)
        if amR:
            n_alt_matchR += 1
            assert mask == (65535 ^ sum(1 << c for c in range(16) if bin(c).count("1") % 2 == 1)), "one-pair rule"
            if aD == BENCH_D_QUARTER:
                n_alt_matchR_D14 += 1
            if aD == BENCH_D_ZERO:
                n_alt_matchR_D0 += 1

print("INFO P1 predicates with empty triple set = %d" % n_empty)
print("INFO P1 uniform over allowed arrays: matchR=%d  D==1/4(any)=%d  D==0(any)=%d  "
      "matchR&D1/4=%d  matchR&D0=%d"
      % (n_matchR, n_D14_any, n_D0_any, n_matchR_D14, n_matchR_D0))
print("INFO P1 one-pair-uniform: proper=%d  matchR=%d  matchR&D1/4=%d  matchR&D0=%d"
      % (n_altset, n_alt_matchR, n_alt_matchR_D14, n_alt_matchR_D0))

chk("P1 partition: nonempty + empty == 32", (32 - n_empty) + n_empty == 32,
    "nonempty=%d" % (32 - n_empty))

# ---- parity: the invariant parity coordinate ------------------------------
mask_odd = sum(1 << c for c in range(16) if bin(c).count("1") % 2 == 1)
mask_even = 65535 ^ mask_odd
chk("P1 parity predicate is invariant", mask_odd in inv_full)

all_odd = [w for w in WORDS
           if all(pred_true(mask_odd, w[0], w[1], i, j) for (i, j) in COLUMN_PAIRS)]
chk("P1 odd parity on all 3 rectangles impossible", len(all_odd) == 0,
    "words=%d" % len(all_odd))

# the exact reason: product of the three rectangle parities is identically +1
identity_ok = True
for (a, b) in WORDS:
    prod_par = 1
    for (i, j) in COLUMN_PAIRS:
        prod_par *= (a[i] * a[j] * b[i] * b[j])
    if prod_par != 1:
        identity_ok = False
        break
chk("P1 product(rect parities over 12,13,23) == +1", identity_ok)



# ===========================================================================

assert all(ok for _,ok in RESULTS)
assert (n_empty,n_matchR,n_D14_any,n_D0_any)==(5,0,1,7),'all rectangles'
assert (n_altset,n_alt_matchR,n_alt_matchR_D14)==(31,1,1),'one rectangle'
def small(W):
    return all(not sum(math.prod((a+b)[i] for i in S) for a,b in W) for S in combinations(range(6),2))
# Global reversal already kills degrees one and three.
assert {m for m in inv_full if triple_set(m) and small(triple_set(m))}=={mask_even,65535},'small marginals'
print('all 32 predicates classified; only one even rectangle reproduces controls')
