"""All sets of 2K+1 points in general position with at most K distances (EQUALITY_1082.md).
   python odd_gons.py K THREADS WORKDIR

The programs of this crate are built in WORKDIR with two changes, made to a copy: the cap CM on the number of lengths is set to K,
and the chain for N = 2K+1 is the single set (K, 2K+1). Then:
  1. classify6 lists every 6-point pattern with at most K lengths that is not refuted (with its enclosure);
  2. patgrow adds points to all of them, one at a time, until 2K+1 points; every 6-subset of the set has at most K lengths,
     so every 6-subset is in the list of step 1;
  3. each pattern left at 2K+1 points is compared with the pattern of the regular (2K+1)-gon.
WORKDIR/summary.txt ends in "ONLY THE REGULAR POLYGON" if every pattern left is that of the regular polygon."""
import os, re, shutil, subprocess, sys, time
K, T, WORK = int(sys.argv[1]), sys.argv[2], os.path.abspath(sys.argv[3])
N = 2 * K + 1
assert 3 <= K <= 7, "K from 3 to 7 (with K = 7 the classification of step 1 takes about 3 h 20 min with 12 threads)"
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(WORK, exist_ok=True)
def say(s):
    print(s, flush=True)
    with open(os.path.join(WORK, "summary.txt"), "a") as f: f.write(s + "\n")
# copy and patch the crate
for x in ("Cargo.toml", "Cargo.lock"): shutil.copy(os.path.join(HERE, x), WORK)
shutil.rmtree(os.path.join(WORK, "src"), ignore_errors=True)
shutil.copytree(os.path.join(HERE, "src"), os.path.join(WORK, "src"))
def patch(f, old, new):
    p = os.path.join(WORK, "src", f); s = open(p).read(); assert s.count(old) == 1, (f, old); open(p, "w").write(s.replace(old, new))
patch("algebra.rs", "pub const CM: usize = 7;", f"pub const CM: usize = {K};")
if N != 15:  # the chain for 15 points is already (7, 15)
    patch("settle.rs", '        Ok("15") => [(6, 7), (6, 7), (6, 7), (7, 15)],',
          f'        Ok("15") => [(6, 7), (6, 7), (6, 7), (7, 15)],\n        Ok("{N}") => [({K}, 6), ({K}, 6), ({K}, 6), ({K}, {N})],')
env = dict(os.environ, RUSTFLAGS="-C target-cpu=native", N=str(N))
subprocess.run(["cargo", "build", "--release", "--locked", "--bin", "classify6", "--bin", "patgrow"], cwd=WORK, env=env, check=True)
exe = lambda x: os.path.join(WORK, "target", "release", x)
t = time.time()
with open(os.path.join(WORK, "classify.log"), "w") as f: subprocess.run([exe("classify6"), T, "six.txt"], cwd=WORK, stdout=f, check=True)
six = open(os.path.join(WORK, "six.txt")).read().splitlines()
say(f"{N} points, at most {K} lengths: {len(six)} patterns of 6 points left ({time.time() - t:.0f} s)")
with open(os.path.join(WORK, "seeds6.txt"), "w") as f:
    for l in six:
        c = int(l.split()[0]); d = []
        while c > 1: d.append(c & 15); c >>= 4
        f.write(" ".join(map(str, d[::-1])) + "\n")
t = time.time()
with open(os.path.join(WORK, "grow.log"), "w") as f:
    subprocess.run([exe("patgrow"), "six.txt", "six.txt", T, "1", "seeds6.txt", "6"], cwd=WORK, stdout=f, check=True, env=env)
for l in open(os.path.join(WORK, "grow.log")):
    if re.match(r"\d+ points: \d+ patterns", l): say("   " + l.split(" patterns")[0] + " patterns")
say(f"   growth: {time.time() - t:.0f} s")
# compare with the regular polygon: a cyclic order in which every label depends only on the cyclic gap
last = os.path.join(WORK, f"seeds6.txt.{N}")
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
say("ONLY THE REGULAR POLYGON" if pats and good == len(pats) else "SOMETHING ELSE LEFT")
