"""All sets X of N points in general position with at most B distances that contain a set Y of M points with at most A distances.
   python odd_gons2.py A M B N THREADS WORKDIR [SIX [S]]

Main case of EQUALITY_1082.md, section 4: A = K-1, M = K+1, B = K, N = 2K+1. Other values serve as controls.
With S < A (default S = A), the search only covers the sets Y that contain 6 points with at most S lengths: it starts from those.
The programs of this crate are built in WORKDIR, from a copy, with the cap CM on the number of lengths of the tables set to A
(no change for A = 7) and the chain for N set to Y = (A, M) inside X = (B, N). Then:
  1. classify6 lists every 6-point pattern with at most A lengths that is not refuted (skipped if SIX is given: for A = 7 it is
     the list E of N20_25_GENERAL_1082.md, made by `classify6 12 six.txt`);
  2. patgrow adds points to all of them, first inside Y up to M points, then inside X up to N points; every 6-subset with at
     most A lengths must be in the list;
  3. each pattern left at N points is compared with the pattern of the regular N-gon.
WORKDIR/summary.txt ends in "NOTHING LEFT", "ONLY THE REGULAR POLYGON" or "SOMETHING ELSE LEFT"."""
import glob, os, re, shutil, subprocess, sys, time
A, M, B, N = map(int, sys.argv[1:5]); T, WORK = sys.argv[5], os.path.abspath(sys.argv[6])
SIX = os.path.abspath(sys.argv[7]) if len(sys.argv) > 7 and sys.argv[7] != "-" else None
S = int(sys.argv[8]) if len(sys.argv) > 8 else A
assert 3 <= S <= A <= 7 and A <= B <= 8 and 6 <= M <= N <= 2 * B + 2
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(WORK, exist_ok=True)
def say(s):
    print(s, flush=True)
    with open(os.path.join(WORK, "summary.txt"), "a") as f: f.write(s + "\n")
for x in ("Cargo.toml", "Cargo.lock"): shutil.copy(os.path.join(HERE, x), WORK)
shutil.rmtree(os.path.join(WORK, "src"), ignore_errors=True)
shutil.copytree(os.path.join(HERE, "src"), os.path.join(WORK, "src"))
def patch(f, old, new):
    p = os.path.join(WORK, "src", f); s = open(p).read(); assert s.count(old) == 1, (f, old); open(p, "w").write(s.replace(old, new))
if S != 7: patch("algebra.rs", "pub const CM: usize = 7;", f"pub const CM: usize = {S};")
patch("settle.rs", '        Ok("15") => [(6, 7), (6, 7), (6, 7), (7, 15)],',
      f'        Ok("15") => [(6, 7), (6, 7), (6, 7), (7, 15)],\n        Ok("{N}two") => [({A}, {M}), ({A}, {M}), ({A}, {M}), ({B}, {N})],')
env = dict(os.environ, RUSTFLAGS="-C target-cpu=native", N=f"{N}two")
subprocess.run(["cargo", "build", "--release", "--locked", "--bin", "classify6", "--bin", "patgrow"], cwd=WORK, env=env, check=True)
exe = lambda x: os.path.join(WORK, "target", "release", x)
if SIX is None:
    t = time.time(); SIX = os.path.join(WORK, "six.txt")
    with open(os.path.join(WORK, "classify.log"), "w") as f: subprocess.run([exe("classify6"), T, SIX], cwd=WORK, stdout=f, check=True)
    say(f"6 points, at most {S} lengths: classified in {time.time() - t:.0f} s")
six = open(SIX).read().splitlines()
say(f"{N} points with at most {B} lengths containing {M} points with at most {A}" + (f", and 6 of these with at most {S}" if S < A else "") + f": {len(six)} patterns of 6 points")
with open(os.path.join(WORK, "seeds6.txt"), "w") as f:
    for l in six:
        c = int(l.split()[0]); d = []
        while c > 1: d.append(c & 15); c >>= 4
        f.write(" ".join(map(str, d[::-1])) + "\n")
def grow(phases, f, n, log):
    t = time.time()
    with open(os.path.join(WORK, log), "w") as g:
        subprocess.run([exe("patgrow"), SIX, SIX, T, str(phases), f, str(n)], cwd=WORK, stdout=g, check=True, env=env)
    out = open(os.path.join(WORK, log)).read()
    for l in out.splitlines():
        if re.match(r"\d+ points: \d+ patterns", l): say("   " + l.split(" patterns")[0] + " patterns")
    say(f"   {log}: {time.time() - t:.0f} s")
    return out.rstrip().endswith("ALL DECIDED")
# phase Y (skipped when the seeds already have M points), then phase X
if M > 6:
    grow(2, "seeds6.txt", 6, "grow_Y.log"); f = f"seeds6.txt.{M}"
else: f = "seeds6.txt"
if os.path.exists(os.path.join(WORK, f)) and os.path.getsize(os.path.join(WORK, f)) > 0:
    grow(1, f, M, "grow_X.log")
else: say(f"   no pattern of {M} points left")
last = os.path.join(WORK, f"{f}.{N}")
pats = [list(map(int, l.split())) for l in open(last)] if os.path.exists(last) else []
def regular(l):
    lab = {}; k = 0
    for j in range(1, N):
        for i in range(j): lab[i, j] = lab[j, i] = l[k]; k += 1
    for c in set(l):
        adj = {v: [w for w in range(N) if w != v and lab[v, w] == c] for v in range(N)}
        if any(len(a) != 2 for a in adj.values()): continue
        cyc = [0, adj[0][0]]
        while len(cyc) < N:
            nx = [w for w in adj[cyc[-1]] if w != cyc[-2]][0]
            if nx in cyc: break
            cyc.append(nx)
        if len(cyc) < N or 0 not in adj[cyc[-1]]: continue
        pos = {v: i for i, v in enumerate(cyc)}; gap = {}
        if all(gap.setdefault(min((pos[a] - pos[b]) % N, (pos[b] - pos[a]) % N), lab[a, b]) == lab[a, b]
               for a in range(N) for b in range(N) if a != b): return True
    return False
good = sum(map(regular, pats))
say(f"{N} points: {len(pats)} patterns left, {good} of them the pattern of the regular {N}-gon")
say("NOTHING LEFT" if not pats else "ONLY THE REGULAR POLYGON" if good == len(pats) else "SOMETHING ELSE LEFT")
