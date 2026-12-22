"""Numeric exploration of Harborth H8 and Xichuan/eigensolver 42-point configurations.

Stdlib only. Uses double precision only to *explore*; exact verification is in
verify_constructions_exact.py.
"""
import math

def dist2(p, q):
    return (p[0]-q[0])**2 + (p[1]-q[1])**2

def cluster(vals, tol=1e-7):
    vals = sorted(vals)
    clusters = []
    for v in vals:
        if not clusters or abs(v - clusters[-1][-1]) > tol * max(1.0, abs(v)):
            clusters.append([v])
        else:
            clusters[-1].append(v)
    return clusters

def report(name, pts):
    n = len(pts)
    ds = []
    for i in range(n):
        for j in range(i+1, n):
            ds.append(dist2(pts[i], pts[j]))
    cl = cluster(ds)
    print(f"== {name}: n={n}, global distinct squared distances ~ {len(cl)} (distances {len(cl)})")
    print("   cluster means:", [round(sum(c)/len(c), 8) for c in cl])
    print("   multiplicities:", [len(c) for c in cl])
    # local counts
    local = []
    for i in range(n):
        loc = [dist2(pts[i], pts[j]) for j in range(n) if j != i]
        local.append(len(cluster(loc)))
    print("   local distance counts min/max:", min(local), max(local))
    # near collinear check (normalized area)
    minh = 1e9
    for i in range(n):
        for j in range(i+1, n):
            for k in range(j+1, n):
                ax, ay = pts[j][0]-pts[i][0], pts[j][1]-pts[i][1]
                bx, by = pts[k][0]-pts[i][0], pts[k][1]-pts[i][1]
                area2 = abs(ax*by - ay*bx)
                mx = max(ax*ax+ay*ay, bx*bx+by*by, (pts[k][0]-pts[j][0])**2+(pts[k][1]-pts[j][1])**2)
                if mx > 0:
                    minh = min(minh, area2/mx)
    print("   min normalized area2/maxside2:", minh)
    return len(cl), [len(c) for c in cl]

def H8(inward=False, scale=1.0):
    s = 2.0*scale
    pts = [(s,0),(-s,0),(0,s),(0,-s)]
    a = 1.0+math.sqrt(3.0)
    if not inward:
        pts += [(a*scale, a*scale), (-a*scale, a*scale), (-a*scale, -a*scale), (a*scale, -a*scale)]
    else:
        # inward apex on side (s,0)-(0,s): (1-sqrt3, 1-sqrt3)*scale
        b = 1.0-math.sqrt(3.0)
        pts += [(b*scale, b*scale), (-b*scale, b*scale), (-b*scale, -b*scale), (b*scale, -b*scale)]
    return pts

def xichuan(N=21, r=None, half_step=True, scale=1.0):
    if r is None:
        r = 2.0*math.cos(3.0*math.pi/7.0)
        if abs((r**3 - r**2 - 2*r + 1)) > 1e-9:
            # use the closed form root from the forum
            r = 0.5*(1.0 - math.sqrt(5.0 - 8.0*math.cos(2.0*math.pi/7.0)))
    off = (math.pi/N) if half_step else 0.0
    pts = []
    for k in range(N):
        th = 2.0*math.pi*k/N
        pts.append((scale*math.cos(th), scale*math.sin(th)))
    for k in range(N):
        th = 2.0*math.pi*k/N + off
        pts.append((scale*r*math.cos(th), scale*r*math.sin(th)))
    return pts, r

if __name__ == "__main__":
    p = H8()
    report("Harborth H8 outward", p)
    report("Harborth H8 inward", H8(inward=True))
    for hs in (True, False):
        pts, r = xichuan(half_step=hs)
        print("r0 =", repr(r), "poly =", r**3-r**2-2*r+1)
        report(f"Xichuan 2x21-gon half_step={hs}", pts)
    # Try other N of same shape family
    for N in (9, 15, 21, 27, 33):
        if N == 21:
            continue
        pts, r = xichuan(N, half_step=True)
        report(f"2x{N}-gon half_step", pts)
