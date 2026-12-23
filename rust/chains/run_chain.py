"""All steps of the proof for sets of N points (N = 20, 22 or 24) with one distance fewer than N/2.
   python run_chain.py N THREADS SIX WORKDIR BINDIR [STEP ...]        steps: rounds s1 s2 s3 main   (default: all)
SIX: output of `classify6` (6-point patterns with at most 7 distances and their enclosures); the same file serves every N.
Everything is written to WORKDIR; WORKDIR/summary.txt gets one line per case, ending in DECIDED or OPEN."""
import os, subprocess, sys, time
N, T, SIX, WORK, BIN = int(sys.argv[1]), sys.argv[2], os.path.abspath(sys.argv[3]), os.path.abspath(sys.argv[4]), os.path.abspath(sys.argv[5])
STEPS = sys.argv[6:] or ["rounds", "s1", "s2", "s3", "main"]
CHAIN = {24: [(8, 9), (9, 12), (10, 16), (11, 24)], 22: [(7, 9), (8, 12), (9, 16), (10, 22)], 20: [(6, 7), (7, 10), (8, 14), (9, 20)]}[N]
# coronas: (sizes, number of last sets of the chain that contain the corona, corona made with the largest distance of the first of them)
SIDE = {"s1": ({24: (17, 18), 22: (13, 14), 20: (13, 14)}[N], 1, True), "s2": ((9, 10), 2, True), "s3": ((7, 8), 3, False)}
E6 = os.path.join(WORK, "e6.txt")
os.makedirs(WORK, exist_ok=True)
def say(s):
    print(s, flush=True)
    with open(os.path.join(WORK, "summary.txt"), "a") as f: f.write(s+"\n")
def run(log, exe, *args, **env):
    t = time.time(); e = dict(os.environ, N=str(N), **env)
    with open(os.path.join(WORK, log), "a") as f:
        f.write(f"== {exe} {' '.join(map(str, args))} {env}\n"); f.flush()
        r = subprocess.run([os.path.join(BIN, exe)]+list(map(str, args)), cwd=WORK, stdout=f, stderr=subprocess.STDOUT, env=e)
    if r.returncode: raise SystemExit(f"{exe} failed, see {log}")
    say(f"   {exe} {' '.join(os.path.basename(str(a)) for a in args)}: {time.time()-t:.0f} s")
    return open(os.path.join(WORK, log)).read()
def lines(f): return sum(1 for _ in open(os.path.join(WORK, f)))
def grow(name, f, n, sets):
    """add points to the patterns of f until none is left, going to the next set of the chain when the size of the first one is reached"""
    while sets:
        if lines(f) == 0: return True
        target = CHAIN[4-sets][1]
        if n < target:
            out = run(name+".log", "patgrow", SIX, E6 if sets >= 3 else SIX, T, sets, f, n)
            if out.rstrip().endswith("ALL DECIDED"): return True
            f, n = f"{f}.{target}", target
        sets -= 1
    return False
def corona(step):
    sizes, sets, top = SIDE[step]; good = True
    for m in sizes:
        k = CHAIN[4-sets][0]; tab = E6 if sets == 3 else SIX
        out = run(f"{step}_{m}.log", "corona", m, k, 0, T, 10**6, tab).splitlines()[-1]
        assert "STOPPED" not in out; f = f"corona_{m}_{k}_0t.txt"
        if lines(f) == 0: say(f"{N} points, {step}, {m}-coronas with {k} distances: no rank table: DECIDED"); continue
        if m >= 17:
            subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "arcs.py"), f, str(m), f"arcs_{m}.txt"], cwd=WORK, check=True)
            o = run(f"{step}_{m}.log", "arcs", f"arcs_{m}.txt", m, *CHAIN[3]).split("== arcs")[-1].splitlines()[1:]
            ok = sum(int(x.split()[0]) for x in o) == lines(f"arcs_{m}.txt") and all(x.endswith("Some(false)") for x in o)
        else:
            env = {"TRIES": "6"}
            if top: env["TOP"] = "1"
            if sets == 3: env["E2"] = E6
            run(f"{step}_{m}.log", "tables", f, m, SIX, T, *[x for p in CHAIN[4-sets:] for x in p], **env)
            ok = grow(f"{step}_{m}", f+".open", m, sets)
        good &= ok; say(f"{N} points, {step}, {m}-coronas with {k} distances: {'DECIDED' if ok else 'OPEN'}")
    return good
def main_case():
    if CHAIN[0][1] == 9:
        run("main.log", "join", E6, T, 1); ok = grow("main", "open9.txt", 9, 3)
    else:       # 7 points: directly from the 6-point patterns that are possible in the first set
        with open(os.path.join(WORK, "seeds6.txt"), "w") as f:
            for l in open(E6):
                w = l.split()
                if w[1] == "P2": continue
                c = int(w[0]); d = []
                while c > 1: d.append(c & 15); c >>= 4
                f.write(" ".join(map(str, d[::-1]))+"\n")
        ok = grow("main", "seeds6.txt", 6, 4)
    say(f"{N} points, main case: {'DECIDED' if ok else 'OPEN'}"); return ok
res = []
for s in STEPS:
    if s == "rounds": run("rounds.log", "rounds", SIX, T, E6)
    elif s == "main": res.append(main_case())
    else: res.append(corona(s))
say(f"{N} points: {'ALL CASES DECIDED' if all(res) else 'OPEN'} ({' '.join(STEPS)})")
