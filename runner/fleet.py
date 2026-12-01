"""helix-2 fleet: frontiers on a sparse random expander, one shared ledger, one commit per sealed RNA.

    python3 runner/fleet.py --commits 1000 --budget 10 --hours 12 [--only slug,slug] [--ppr-live]

Topology (research/scaling-theory P2/P3/P8): the frontiers sit on a random d-regular graph (d=6).
A frontier's neighbours hand it only the gene symbols they sealed (P7); it alternates between its
own query (explore) and its neighbours' genes (exploit). Each cycle one random edge is audited:
a sealed claim of one end is re-read by the strong rung with a fresh decoy (O(1) seam audit).
Stops at --commits, --budget or --hours, whichever comes first.
"""

import argparse
import json
import os
import random
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from campaign import DECOY_POOL, Budget, Frontier, Ledger, turn  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
COMPARTMENTS = [  # (slug, UniProt subcellular location term, text term)
    ("membrane", "cell membrane", "membrane"), ("nucleus", "nucleus", "nucleus"),
    ("cytoplasm", "cytoplasm", "cytoplasm"), ("mitochondrion", "mitochondri", "mitochondria"),
    ("er", "endoplasmic reticulum", "endoplasmic reticulum"), ("golgi", "golgi", "Golgi"),
    ("secreted", "secreted", "secreted"), ("lysosome", "lysosome", "lysosome"),
    ("cytoskeleton", "cytoskeleton", "cytoskeleton"), ("synapse", "synapse", "synapse"),
]
ORGANISMS = [  # (slug, NCBI taxon, name, text term)
    ("human", 9606, "human", "human"), ("mouse", 10090, "mouse", "mouse"),
    ("yeast", 559292, "Saccharomyces cerevisiae", "Saccharomyces cerevisiae"),
    ("ecoli", 83333, "Escherichia coli", "Escherichia coli"), ("arabidopsis", 3702, "Arabidopsis thaliana", "Arabidopsis"),
    ("zebrafish", 7955, "zebrafish", "zebrafish"), ("fly", 7227, "Drosophila melanogaster", "Drosophila"),
    ("worm", 6239, "Caenorhabditis elegans", "elegans"),
]
# the cue must sit in the Results section, so the full text has a window for the distiller
CUE_Q = '(RESULTS:"binds to" OR RESULTS:"interacts with" OR RESULTS:"in complex with" OR RESULTS:"bound to" OR RESULTS:"binding to")'


def manifests():
    out = []
    for cs, loc, ct in COMPARTMENTS:
        for os_, tax, name, ot in ORGANISMS:
            out.append({
                "campaign": 2, "id": f"{cs}-{os_}", "steward": "mc", "endpoint": "https://getwetware.xyz",
                "frontier": {"compartment": cs, "locationTerm": loc, "organism": tax, "organismName": name,
                             "query": f'"{ct}" AND "{ot}" AND {CUE_Q}'},
                "gate": {"read": "fulltext-claim-checked", "rule": "cheap: 1 cand + 2 decoys; panel (2 strict readers): 1 cand + 1 decoy, any disagreement re-read by strong; all must agree"},
            })
    return out


def expander(n, d, seed):
    """Random d-regular simple graph by the pairing model with restarts."""
    rng = random.Random(seed)
    while True:
        stubs = [v for v in range(n) for _ in range(d)]
        rng.shuffle(stubs)
        edges = set()
        ok = True
        for a, b in zip(stubs[::2], stubs[1::2]):
            e = (min(a, b), max(a, b))
            if a == b or e in edges:
                ok = False
                break
            edges.add(e)
        if ok:
            adj = {v: set() for v in range(n)}
            for a, b in edges:
                adj[a].add(b)
                adj[b].add(a)
            return adj


def git(*args, check=True):
    return subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True, text=True, check=check)


def commit(fr, sealed):
    """One git commit per sealed RNA; returns how many carried a binds claim (useful commits)."""
    n = 0
    shared = [str((fr.dir / f).relative_to(ROOT)) for f in ("campaign.json", "lanes/trace.jsonl") if (fr.dir / f).exists()] + \
             [str((ROOT / "state" / f).relative_to(ROOT)) for f in ("ledger.json", "claims.jsonl", "papers.jsonl") if (ROOT / "state" / f).exists()]
    for s in sorted(sealed, key=lambda s: not s.get("useful", True)):
        r = fr.dir / "receipts" / f"{s.get('key')}.json"
        git("add", "--", *([str(r.relative_to(ROOT))] if r.exists() else []), *shared)
        if git("diff", "--cached", "--quiet", check=False).returncode == 0:
            continue
        verb = "seal" if s.get("useful", True) else "label"
        git("commit", "-q", "-m", f"{verb} {s['page']} +{s['n']} ({fr.m['id']})\n\nroot {s['root']}")
        n += s.get("useful", True)
    return n


def push():
    url = os.environ.get("HELIX_PUSH_URL")
    branch = os.environ.get("HELIX_BRANCH") or git("rev-parse", "--abbrev-ref", "HEAD").stdout.strip()
    r = git("push", "-q", url or "origin", f"HEAD:refs/heads/{branch}", check=False)
    if r.returncode:
        print("push failed:", r.stderr[-300:], flush=True)


def audit(fr, released, rng):
    """O(1) seam audit: the strong rung re-reads one released claim of a neighbour with a fresh decoy."""
    if not released:
        return None
    c = rng.choice(released)
    kind = c.get("partner_kind") if c.get("partner_kind") in DECOY_POOL else "protein"
    pool = [d for d in DECOY_POOL[kind] if d.lower() not in c["passage"].lower() and d.lower() != c["partner"].lower()]
    if not pool:
        return None
    receptor = fr.named(c["receptor_gene"], c.get("receptor_as_written"))
    yes = fr.read("strong", c["passage"], receptor, fr.named(c["partner"], c.get("partner_as_written")))
    no = fr.read("strong", c["passage"], receptor, rng.choice(pool))
    fr.log("audit", subject=c["subject"], object=c["object"], paper=c["paper"]["id"], held=yes and not no)
    return yes and not no


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--commits", type=int, default=1000)
    ap.add_argument("--budget", type=float, default=10.0)
    ap.add_argument("--hours", type=float, default=12.0)
    ap.add_argument("--papers", type=int, default=12, help="papers per frontier turn")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--degree", type=int, default=6)
    ap.add_argument("--only", help="comma-separated frontier slugs (calibration)")
    ap.add_argument("--cycles", type=int, default=10_000)
    ap.add_argument("--dry", type=int, default=8, help="retire a frontier after this many turns with no release")
    ap.add_argument("--ppr-live", action="store_true", help="pin preprints as ppr: (needs helix#23 deployed)")
    a = ap.parse_args()

    ledger = Ledger(ROOT / "state", a.budget)
    ms = manifests()
    if a.only:
        keep = set(a.only.split(","))
        ms = [m for m in ms if m["id"] in keep]
    frs = []
    for m in ms:
        p = ROOT / "campaigns" / m["id"] / "campaign.json"
        p.parent.mkdir(parents=True, exist_ok=True)
        if p.exists():  # keep the crawl cursors, refresh the frontier definition
            m = {**json.loads(p.read_text()), "frontier": m["frontier"], "gate": m["gate"]}
        p.write_text(json.dumps(m, indent=2) + "\n")
        frs.append(Frontier(p, ledger, a.ppr_live))
    n = len(frs)
    adj = expander(n, min(a.degree, n - 1 - (n * min(a.degree, n - 1)) % 2), "helix-2") if n > 2 else {i: {j for j in range(n) if j != i} for i in range(n)}
    (ROOT / "state").mkdir(exist_ok=True)
    (ROOT / "state" / "graph.json").write_text(json.dumps({frs[v].m["id"]: sorted(frs[u].m["id"] for u in adj[v]) for v in adj}, indent=1))
    genes = {i: [] for i in range(n)}
    released_by = {i: [] for i in range(n)}
    rng = random.Random(7)
    t0, commits, dry = time.time(), 0, {i: 0 for i in range(n)}
    # Rolling pool: a worker that finishes starts the next frontier at once, so one slow turn (a stalled pin source)
    # no longer idles the other workers. A "cycle" is now every a.workers finished turns.
    turns, running, finished, cyc, stop = {i: 0 for i in range(n)}, {}, 0, 0, False

    def job(i):
        terms = sorted({g for j in adj[i] for g in genes[j]})[:12] if turns[i] % 2 and any(genes[j] for j in adj[i]) else ()
        return turn(frs[i], a.papers, 4, terms)

    with ThreadPoolExecutor(a.workers) as pool:
        def fill():
            busy = set(running.values())
            live = [i for i in range(n) if dry[i] < a.dry and i not in busy]
            for i in rng.sample(live, min(a.workers - len(running), len(live))):
                running[pool.submit(job, i)] = i

        fill()
        while running:
            f = next(as_completed(list(running)))
            i = running.pop(f)
            turns[i] += 1
            try:
                sealed, rel = f.result()
            except Budget:
                stop = True
            except Exception as e:
                print("turn error:", type(e).__name__, e, flush=True)
            else:
                dry[i] = 0 if rel else dry[i] + 1
                genes[i] = sorted({c["receptor_gene"] for c in rel} | set(genes[i]))[-24:]
                released_by[i] += rel
                commits += commit(frs[i], sealed)
            finished += 1
            if finished % a.workers == 0:
                try:
                    u = i
                    v = rng.choice(sorted(adj[u])) if adj[u] else u
                    audit(frs[u], released_by[v][-20:], rng)
                except Budget:
                    stop = True
                st = ledger.stats
                print(f"cycle {cyc}: commits {commits}, spent ${st['spent']:.3f}, reads {st['reads']}", flush=True)
                if cyc % 3 == 2:
                    push()
                cyc += 1
            st = ledger.stats
            if stop or cyc >= a.cycles or commits >= a.commits or st["spent"] >= a.budget or time.time() - t0 > a.hours * 3600:
                stop = True
            else:
                fill()
    ledger_summary = {"commits": commits, "spentUSD": round(ledger.stats["spent"], 4),
                      "perCommitUSD": round(ledger.stats["spent"] / commits, 5) if commits else None,
                      "reads": ledger.stats["reads"], "calls": ledger.stats["calls"], "tokens": ledger.stats["tokens"],
                      "hours": round((time.time() - t0) / 3600, 2)}
    (ROOT / "state" / "summary.json").write_text(json.dumps(ledger_summary, indent=2) + "\n")
    git("add", "state")
    git("commit", "-q", "-m", "fleet summary", check=False)
    push()
    print(json.dumps(ledger_summary), flush=True)


if __name__ == "__main__":
    main()
