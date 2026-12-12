# High-precision reference values of the Archimedean copula kernels, written to
# tests/testthat/fixtures/modelB_kernel_mp.csv:
#   python mp_kernel_reference.py modelB_kernel_mp.csv   (mpmath 1.3.0)
# Points i = 1..10: u = 1e-40, 1e-20, 1e-8, 1e-3, 0.3, 0.5, 1 - 1e-3,
# 1 - 1e-8, 1 - 1e-20, 1 - 1e-40. 1300 digits are needed for Gumbel 25.
# Textbook formulas of C, h12, 1 - h12 and c of the Clayton, Gumbel and
# Frank copulas (independent of the numerically stable forms used by the package).
import mpmath as mp, sys
mp.mp.dps = 1300
small = ["1e-40", "1e-20", "1e-8", "1e-3", "0.3", "0.5"]
big = ["1e-3", "1e-8", "1e-20", "1e-40"]   # 1 - u
pts = []
for s in small:
    u = mp.mpf(s); pts.append((u, mp.log(u), mp.log1p(-u)))
for d in big:
    dd = mp.mpf(d); u = 1 - dd; pts.append((u, mp.log1p(-dd), mp.log(dd)))
def clayton(u1, u2, t):
    A = u1**(-t) + u2**(-t) - 1
    C = A**(-1/t)
    h = u2**(-t-1) * A**(-1/t-1)
    c = (1+t) * (u1*u2)**(-t-1) * A**(-1/t-2)
    return C, h, c
def gumbel(u1, u2, t):
    x = -mp.log(u1); y = -mp.log(u2)
    A = x**t + y**t
    C = mp.exp(-A**(1/t))
    h = C * A**(1/t-1) * y**(t-1) / u2
    c = C * (x*y)**(t-1) / (u1*u2) * A**(2/t-2) * (1 + (t-1)*A**(-1/t))
    return C, h, c
def frank(u1, u2, t):
    a = mp.exp(-t*u1) - 1; b = mp.exp(-t*u2) - 1; g = mp.exp(-t) - 1
    C = -mp.log(1 + a*b/g)/t
    h = mp.exp(-t*u2)*a/(g + a*b)
    c = -t*g*mp.exp(-t*(u1+u2))/(g + a*b)**2
    return C, h, c
cases = [("clayton", clayton, t) for t in ["1e-9", "2", "18", "40"]] + \
        [("gumbel", gumbel, t) for t in ["1.2", "10", "25"]] + \
        [("frank", frank, t) for t in ["-60", "1e-7", "38", "80"]]
out = open(sys.argv[1], "w")
out.write("family,theta,i1,i2,C,lh,lhc,logc\n")
f = lambda v: mp.nstr(v, 20, min_fixed=0, max_fixed=0)
for fam, fn, ts in cases:
    t = mp.mpf(ts)
    for i1, (u1, lu1, ls1) in enumerate(pts):
        for i2, (u2, lu2, ls2) in enumerate(pts):
            C, h, c = fn(u1, u2, t)
            out.write(",".join([fam, ts, str(i1+1), str(i2+1), f(C), f(mp.log(h)), f(mp.log(1-h)), f(mp.log(c))]) + "\n")
out.close()
