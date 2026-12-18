"""Run with python -I -B check_all.py [packet-directory]."""
import io
import runpy
import subprocess
import sys
from ast import literal_eval
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from itertools import product
from pathlib import Path

if not __debug__:
    sys.exit("Assertions must be enabled")
if not (sys.flags.isolated and sys.dont_write_bytecode):
    sys.exit(subprocess.call([sys.executable, "-I", "-B", *sys.argv]))
root = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).parent
if len(sys.argv) > 2:
    sys.exit(__doc__)
sys.argv = sys.argv[:1]


def run(name):
    with redirect_stdout(io.StringIO()) as out:
        ns = runpy.run_path(str(root / (name + ".py")), run_name="__main__")
    return ns, out.getvalue().splitlines()


phase, log = run("phase_test")
metric, traces = run("metric_test")
norm, factors = run("norm_test")
inv, actions = run("invariant_test")
cross, lines = run("crosscheck")
assert traces == ["PASS traces, extensions, gauge ratios, fixed charge, rejected U+W"]
assert [s.split()[:5] for s in actions] == [
    [str(n), str(n**4), "actions,", "4096", "pairs,"] for n in (2, 4)]
assert lines[:6] == """all 311 9216 zero 96 reference 4
positive 310 9120
control 1/50 fixed 4
common exact 0 0 band 0 0 0 close 0 0 0
fixed exact 0 0 band 0 0 0 close 0 0 0
independent exact 0 0 band 35 24448 35 close 7 4608 7""".splitlines()
assert len(lines) == 42
assert "independent 96100 83174400 0 0 35 24448" in log
rate = phase["rate"]
freq = Counter(rate(k) for k in product(range(8), range(12), range(12), range(8)))
assert len(freq) == 311 and freq.pop((0,)*4) == 96
ref, control = rate((0,)*4), rate((0,6,6,0))
assert ref == (784,0,0,0) and control == (16,0,0,0) and freq[control] == freq[ref] == 4
assert cross["compare"](control, ref, F(1,50)) == 0
assert cross["compare"](control, ref, F(1,49)) < 0  # ratio is not share

center, target = F("0.22305"), F(289,1296)
radius = abs(center-target)
low, high = F("0.22282"), F("0.22328")
rows = {}
for line in lines[6:-1]:
    left, u, w, flag, right = map(str.strip, line.split("|"))
    assert not left and not right and flag in ("yes", "no")
    rows[literal_eval(u), literal_eval(w)] = flag
assert len(rows) == 35

def compare(u, w, p):
    return phase["compare"](w, u, p.as_integer_ratio())


strict = tied = band = closer = 0
for u, w in product(freq, repeat=2):
    if compare(u, w, low) < 0 or compare(u, w, high) > 0:
        continue
    assert compare(u, w, target) != 0
    margin = min(compare(u, w, center-radius), -compare(u, w, center+radius))
    assert rows.pop((u,w)) == ("yes" if margin >= 0 else "no")
    strict += margin > 0
    tied += margin == 0
    band += freq[u]*freq[w]
    closer += (margin > 0)*freq[u]*freq[w]
assert not rows and (strict, tied, band, closer) == (7, 0, 24448, 4608)

assert log[-2] == "witness (520, 0, 0, 0) (104, 32, 0, 0) multiplicities 16 32"
for a, b, expected, flipped in [
    ((0,0,3,6), (0,1,11,0), ((200,0,0,0),(364,0,192,0)), ((8,0,0,0),(108,0,0,0))),
    ((0,3,6,3), (0,0,3,0), ((104,32,0,0),(520,0,0,0)), ((296,160,0,0),(72,0,0,0))),
]:
    u, w = rate(a), rate(b)
    assert (u,w) == expected == (cross["rate"](a), cross["rate"](b))
    assert compare(u, w, center-radius) > 0 > compare(u, w, center+radius) and compare(u, w, target) != 0
    if u[0] == 200:
        assert lines[-1] == f"example U,W {a} {b} {u} {w}"
    u, w = (rate((4,)+k[1:]) for k in (a,b))
    assert (u,w) == flipped and (compare(u, w, low) < 0 or compare(u, w, high) > 0)

fourth = [inv["rate"](k, (0,)*4) for k in product(range(4), repeat=4)]
positive = set(fourth) - {0}
assert len(fourth) == 256 and fourth.count(0) == 16
shares = {F(u,u+w) for u,w in product(positive, repeat=2)}
best = F(9,41)
assert best in shares and all(abs(x-center) > abs(best-center) for x in shares-{best})
assert best < low

mul, term = norm["mul"], norm["term"]
assert len(norm["pairs"]) == 4
for name, pair in norm["pairs"].items():
    assert f"{name} factor norms 19, 53, ratio 289/1007" in factors
    w = mul(*pair)
    q = tuple(F(17,1007)*(x if i < 4 else -x) for i,x in enumerate(w))
    assert mul(q,w) == term(17) and norm["norm"](q) == term(F(289,1007))
    assert mul(mul(term(F(17,1007)),w),w) != term(17)

# Trace of the clock squared on four coordinates vs its normalized support state.
clock = metric["w"]
trace = metric["gram"](clock, clock)
projection = tuple(x*x for x in clock)
state = (F(1,2), F(1,2), 0, 0)
assert trace == sum(projection) == 2 and trace/len(clock) == F(1,2)
assert metric["gram"](state, projection) == 1
assert metric["gram"](state, tuple(1-x for x in projection)) == 0

orbit, orbit_log = run("orbit_test")
vertex, vertex_log = run("vertex_test")
assert orbit_log == ["35 ordered rate pairs; 24448 schedule pairs escape above half"]
assert vertex_log == ["PASS vertex arithmetic, 2 ratios above one, 2 closures, muon 34958/11449"]
print("PASS all seven checks, 35 rows, 7 strictly closer, 0 ties, fourth-root best 9/41, "
      "orbit 35 pairs and 24448 escapes, vertex arithmetic")
