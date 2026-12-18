"""Frozen TeX audit a28db899. Run python3 -I -B second_check.py. No file inputs."""
from cmath import exp
from fractions import Fraction as F
from itertools import product
from math import comb, pi, sqrt, isclose

def show(label, *xs):
    print(label, *(f"{float(x):.12g}" for x in xs))

# papers/alpha/alpha.tex 101-148. Odd and even products, then commutators.
a, b = 3**2-1, 2**2-1
mixed = 2*a*b
counts = (mixed+comb(a,2)+comb(b,2), mixed,
          comb(a+1,2)+comb(b+1,2), comb(b,2))
assert counts == (79,48,42,3)
gains = (1,2,3,6)
weight = sum(n*sqrt(k) for n,k in zip(counts,gains))
born = sum(n*k for n,k in zip(counts,gains))
D23 = weight/(a*b*36**2)
show("records, Born, inverse D23", sum(counts), born, 1/D23)

# Parts 08:411-428 and 07:777-779. Weyl X^x Z^z on matched levels.
def faces(d, e):
    m = min(d,e)
    whole = cut = 0
    for x,z,y,w in product(range(d),range(d),range(e),range(e)):
        amp = sum(exp(2j*pi*i*(z/d+w/e)) for i in range(m)
                  if (i+x)%d == (i+y)%e < m)
        if abs(amp) > 1e-10:
            whole += 1
            cut += bool(x or z) and bool(y or w)
    return tuple(F(n,(d*e)**2) for n in (whole,cut))

f,h = faces(3,2)
assert (f,h) == (F(17,36),F(14,36))
show("weak whole, cut squares", f*f,h*h)
W = 8+6+6+8
show("hub, dock offices; stabilizers", (W/201)**2,(W/67)**2,3/8,2/5)
# 08:443-452, instruments.tex 1133-39, 1200-09. Same register cancels.
for R in (born,201,67):
    w = F(W,R)**2
    show("W, Z, sin^2, coherent-sum control",w,2*w,1-w/(2*w),1-w/(4*w))
D24 = (198+90*2+(126+105*2)*sqrt(2))/(45*64**2)
show("D24, D23/D24, same-word ratio", D24,D23/D24,1)

# 07:776-785, 09:85-91,114-117
s,t = faces(3,3)
assert (s,t) == (F(1,9),F(8,81))
r,q = sqrt(2),sqrt(3)
term = 10241/233280000+49*r/1620000
G = 67/82944+25*q/41472
dock = 30885589/4076863488+5761675*q/1019215872
show("strong Z office, junction, proton dock, port",
     s*s*W/(8*6*6*8)**2*(1+term),27*G,dock,dock*16/81)
for n in (268,208):
    show("depth 0..4", *((n+200*q)/(24*36**k) for k in range(5)))

# 10:114-118,148-160,362-383. Control uses neutron via deuteron.
e,mu,tau,p = 79-12,(117-10)*9,(155-8)*27,born*9
for u in (3*e,e):
    show(f"unit {u}: mu/e, tau/e, Koide", (mu/u)**2,(tau/u)**2,
         (u*u+mu*mu+tau*tau)/(u+mu+tau)**2)
# 09:343-351 common port correction cancels
factor = 1+(weight/20736)**2
assert isclose(mu**2*factor/((3*e)**2*factor),103041/4489)
E = e*e+13708610839/477757440000+661*r/36450+5977541*q/23887872000
M = mu*mu+27214907303/5898240000+661*r/225+6301957*q/294912000
T = tau*tau+40721203767/655360000+1983*r/50+6626373*q/32768000
show("body offices mu/e, tau/e, p/e", M/E,T/E,p*p/E)
show("one-link p/e, n(D)/p, direct n/p", (p/e)**2,(born*9/p)**2,(born*27/p)**2)
# 10:1171-1187 separate next-term expressions in dock units
show("next-term offices mu, tau", (mu/e)**2+39502907303/26477199360000
     +649*r/673350+6301957*q/1323859968000,
     (tau/e)**2+65297203767/2941911040000+3233*r/224450+6626373*q/147095552000)
# Illustrative rounded empirical benchmarks only, outside the TeX, never inputs above.
show("on-shell illustration, W implied at same Z (GeV)",1-(80.37/91.1876)**2,
     91.1876*sqrt(1-f*f))
for label,x,ref in (("p/e",(p/e)**2,1836.15267),("mu/e",(mu/e)**2,206.76828),
                    ("tau/e",(tau/e)**2,3477.2)):
    show(label+" relative ppm",1e6*(x/ref-1))
