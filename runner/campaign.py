"""One helix-2 frontier turn over bioRxiv/medRxiv preprints (Europe PMC SRC:PPR).

    crawl -> window -> distil -> resolve -> claim -> read ladder -> transcribe

Token rules (research/scaling-theory P4-P12):
  P7  a model sees cue windows (+-600 chars around binding sentences), never the whole paper.
  P6  cheap rung first (claude-haiku-5.5): 1 candidate read, 2 distinct-decoy reads, stop at the
      first failure; only survivors reach the strong rung (claude-sonnet-5.5): 1 candidate + 1 decoy.
  P5  exact anchors: the sentence must be verbatim in the text; ids resolve at UniProt/ChEBI.
  P12 a (subject, object, paper) triple is claimed fleet-wide before any read, so no two
      frontiers pay for the same check.
  P11 a page is re-read just before posting; claims already on it are dropped, stale_parent replans.
Nothing a model writes enters a claim: claims are built from authority records and pinned papers.
"""

import hashlib
import html
import json
import os
import random
import re
import subprocess
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
SERVERS = ('SRC:PPR AND (PUBLISHER:"bioRxiv" OR PUBLISHER:"medRxiv") '
           'NOT PUB_TYPE:"Preprint-withdrawal" NOT PUB_TYPE:"Preprint-removal"')
PREPRINTS = 'HAS_FT:Y AND OPEN_ACCESS:Y AND LICENSE:"cc by" AND ' + SERVERS
PUBLISHED = 'SRC:MED AND OPEN_ACCESS:Y AND HAS_PREPRINT:Y'
RANK = ["unread", "metadata-only", "abstract-read", "fulltext-claim-checked", "second-read", "human-oracle"]
LADDER = {"distil": "anthropic/claude-haiku-5.5", "cheap": "anthropic/claude-haiku-5.5",
          "panel_a": "deepseek/deepseek-v4-flash", "panel_b": "google/gemma-4-31b-it",
          "strong": "anthropic/claude-sonnet-5.5"}
# Pareto ladder (WET-155): Haiku screens; a DeepSeek+Gemma panel under the strict prompt settles a probe when both
# agree with the expected answer; any disagreement goes to Sonnet with a real reasoning budget. Against Sonnet on
# 180 past strong-stage reads: recall 0.93, false accepts 0/25, 29% escalated, 2.5x cheaper per read than Sonnet alone.
PANEL = ("panel_a", "panel_b")
# Sonnet ignores json_object and answers in prose, which max_tokens=20 cuts off and the parser fails closed on;
# a strict schema makes every rung answer in the one-key form
VERDICT = {"type": "object", "properties": {"stated": {"type": "boolean"}}, "required": ["stated"], "additionalProperties": False}
HERE = Path(__file__).resolve().parent
ENTITY = re.compile(r"\b(?:[A-Z][A-Za-z]{0,3}[0-9][A-Za-z0-9-]*|[A-Z]{2,}[0-9A-Za-z-]*|[a-z]+-?[0-9]+[a-z]*)\b")
HEDGE = re.compile(r"\b(hypothesi[sz]ed?|may|might|could|whether|previous(?:ly)?|earlier (?:stud|work|report)\w*|(?:is|are|was|were) known|known to|established|has been (?:shown|reported)|have been (?:shown|reported)|is known)\b", re.I)
# background the paper cites rather than finds: numbered or author-year references in the sentence
CITED = re.compile(r"\[\s*\d+(?:\s*[,\u2013-]\s*\d+)*\s*\]|\(\s*\d{1,3}(?:\s*[,\u2013-]\s*\d{1,3})*\s*\)|\bet al\.")
CUES = re.compile(r"\b(binds?|binding to|bound to|interacts? with|interaction (?:with|between)|in complex with|complexed with|associates? with)\b", re.I)
DECOY_POOL = {
    "protein": ["INS", "GCG", "LEP", "ALB", "HBB", "MB", "CRP", "TTR", "APOA1", "CALM1", "ACTB", "GAPDH"],
    "chemical": ["glucose", "ATP", "cholesterol", "dopamine", "histamine", "serotonin", "heparin", "zinc", "calcium", "biotin"],
}


_UP_LOCK, _UP_NEXT = threading.Lock(), [0.0]


def uniprot_get(url, rate=5.0):
    """UniProt search, fleet-wide at most `rate` requests/s; honours 429 Retry-After; raises OSError if it never answers."""
    for i in range(5):
        with _UP_LOCK:
            wait = _UP_NEXT[0] - time.monotonic()
            _UP_NEXT[0] = max(_UP_NEXT[0], time.monotonic()) + 1 / rate
        if wait > 0:
            time.sleep(wait)
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "helix-2/1"})
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.loads(r.read().decode("utf-8", "replace"))
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                return {}
            ra = e.headers.get("Retry-After", "") if e.code == 429 else ""
            time.sleep(float(ra) if ra.isdigit() else 2 * (i + 1))
        except Exception:
            time.sleep(2 * (i + 1))
    raise OSError("uniprot unreachable")


def get(url, accept="application/json", tries=3):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Accept": accept, "User-Agent": "helix-2/1"})
            with urllib.request.urlopen(req, timeout=30) as r:
                body = r.read().decode("utf-8", "replace")
                return json.loads(body) if accept == "application/json" else body
        except urllib.error.HTTPError as e:
            if e.code in (400, 404, 410):
                return None
            time.sleep(2 * (i + 1))
        except Exception:
            time.sleep(2 * (i + 1))
    return None


_NCBI = threading.Lock()
_ncbi_last = [0.0]


def ncbi_pmc(ref):
    """PMC full-text JATS from NCBI E-utilities (same XML Europe PMC mirrors), at <= 3 requests/s fleet-wide.
    "" when NCBI has the record but no body (not open access); None when NCBI could not be reached."""
    with _NCBI:
        time.sleep(max(0.0, _ncbi_last[0] + 0.35 - time.monotonic()))
        _ncbi_last[0] = time.monotonic()
    xml = get(f"{NCBI}?db=pmc&id={ref[3:]}&rettype=xml&tool=helix-2&email=hellowetware@gmail.com",
              accept="application/xml", tries=2)
    if xml is None:
        return None
    return xml if "<body" in xml else ""


class Budget(RuntimeError):
    pass


class Ledger:
    """Fleet-wide state shared by every frontier (one process, many threads)."""

    def __init__(self, root, budget):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        self.budget = budget
        self.lock = threading.Lock()
        self.cache = {}
        self.stats = {"spent": 0.0, "calls": {}, "tokens": {}, "reads": {}}
        p = self.root / "ledger.json"
        if p.exists():
            self.stats = json.loads(p.read_text())
        self.claims = self._load("claims.jsonl", "key")
        self.papers = self._load("papers.jsonl", "id")

    def _load(self, name, key):
        p = self.root / name
        return {json.loads(l)[key] for l in p.read_text().splitlines() if l.strip()} if p.exists() else set()

    def _append(self, name, row):
        with open(self.root / name, "a") as f:
            f.write(json.dumps(row, sort_keys=True) + "\n")

    def claim(self, name, key, **row):
        """Advisory claim (P12): True only for the first frontier to ask."""
        with self.lock:
            s = self.claims if name == "claims.jsonl" else self.papers
            if key in s:
                return False
            s.add(key)
            self._append(name, {"key" if name == "claims.jsonl" else "id": key, **row})
            return True

    def spend(self, model, usage):
        cost = usage.get("cost")
        if cost is None:  # fail closed: price it at the strong rung
            cost = (usage.get("prompt_tokens", 0) * 2 + usage.get("completion_tokens", 0) * 10) / 1e6
        with self.lock:
            st = self.stats
            st["spent"] = st["spent"] + float(cost)
            st["calls"][model] = st["calls"].get(model, 0) + 1
            st["tokens"][model] = st["tokens"].get(model, 0) + usage.get("prompt_tokens", 0) + usage.get("completion_tokens", 0)
            (self.root / "ledger.json").write_text(json.dumps(st, indent=2, sort_keys=True))

    def count(self, k):
        with self.lock:
            self.stats["reads"][k] = self.stats["reads"].get(k, 0) + 1

    def check(self):
        with self.lock:
            if self.stats["spent"] >= self.budget:
                raise Budget()

    def memo(self, key, fn):
        if key in self.cache:
            return self.cache[key]
        v = fn()
        with self.lock:
            self.cache[key] = v
        return v


class Frontier:
    def __init__(self, manifest_path, ledger, ppr_live=False):
        self.path = Path(manifest_path)
        self.m = json.loads(self.path.read_text())
        self.dir = self.path.parent
        self.L = ledger
        self.ppr_live = ppr_live
        # the fleet's other organisms, for papers that study one organism's proteins under another's search terms
        # (human, then mouse, first: most such papers study them, and a symbol shared across kingdoms resolves there)
        self.orgs = sorted({json.loads(p.read_text())["frontier"]["organism"] for p in self.dir.parent.glob("*/campaign.json")}
                           - {self.m["frontier"]["organism"]}, key=lambda o: ({9606: 0, 10090: 1}.get(o, 2), o))
        for d in ("lanes", "rna", "receipts"):
            (self.dir / d).mkdir(parents=True, exist_ok=True)

    def log(self, kind, **row):
        row = {"t": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "kind": kind, **row}
        with self.L.lock, open(self.dir / "lanes" / "trace.jsonl", "a") as f:
            f.write(json.dumps(row, sort_keys=True) + "\n")

    def think(self, rung, system, user, max_tokens=600, schema=None):
        self.L.check()
        model = LADDER[rung]
        body = {"model": model, "max_tokens": max_tokens, "temperature": 0, "usage": {"include": True},
                "response_format": {"type": "json_schema", "json_schema": {"name": "out", "strict": True, "schema": schema}}
                if schema else {"type": "json_object"},
                "messages": [{"role": "system", "content": system}, {"role": "user", "content": user}]}
        if rung == "strong":  # Sonnet's reasoning can't be turned off; without a budget it eats max_tokens
            body["reasoning"] = {"max_tokens": 1024, "exclude": True}
            body["max_tokens"] = max_tokens + 1024
        elif model.startswith(("anthropic/", "deepseek/", "google/gemma")):
            body["reasoning"] = {"enabled": False}
        req = urllib.request.Request("https://openrouter.ai/api/v1/chat/completions", data=json.dumps(body).encode(),
                                     headers={"Authorization": "Bearer " + os.environ["OPENROUTER_API_KEY"],
                                              "Content-Type": "application/json"})
        d = None
        for i in range(3):
            try:
                with urllib.request.urlopen(req, timeout=180) as r:
                    d = json.loads(r.read())
                break
            except urllib.error.HTTPError as e:
                if e.code not in (408, 429) and e.code < 500:
                    raise
                time.sleep(5 * (i + 1))
            except Exception:
                time.sleep(5 * (i + 1))
        if d is None:
            raise RuntimeError("openrouter unavailable")
        self.L.spend(model, d.get("usage") or {})
        text = re.sub(r"^```(json)?|```$", "", (d["choices"][0]["message"]["content"] or "{}").strip()).strip()
        try:
            return json.loads(text)
        except json.JSONDecodeError:
            m = re.search(r"\{[\s\S]*\}", text)
            try:
                return json.loads(m.group(0)) if m else {}
            except json.JSONDecodeError:
                return {}

    # ---- crawl: open full-text bioRxiv/medRxiv preprints ---------------------------
    def crawl(self, limit, terms=()):
        """Unseen papers for this frontier. With ppr: pins live, bioRxiv/medRxiv preprints come first (pinned as ppr:);
        the open-access published versions of such preprints (pinned by PMID) fill the rest, since Europe PMC
        serves full text for only ~20% of preprints. Both modes key papers by preprint id, so neither re-reads the other."""
        f = self.m["frontier"]
        base = f"({f['query']})" + (" AND (" + " OR ".join(f'"{t}"' for t in terms) + ")" if terms else "")
        out = []
        for direct in ((True, False) if self.ppr_live else (False,)):
            if len(out) < limit:
                out += self._crawl(base + " AND " + (PREPRINTS if direct else PUBLISHED), direct, limit - len(out))
        self.path.write_text(json.dumps(self.m, indent=2) + "\n")
        return out[:limit]

    def _crawl(self, q, direct, limit):
        cursor, out = self.m.setdefault("cursor", {}).get(q, "*"), []
        while len(out) < limit:
            d = get(f"{EPMC}/search?query={urllib.parse.quote(q)}&format=json&resultType=core&pageSize=25&cursorMark={urllib.parse.quote(cursor)}")
            rows = (d or {}).get("resultList", {}).get("result", [])
            if not rows:
                break
            if not direct:
                ok = self.server_pprs([x for r in rows for x in [self.preprint(r)] if x])
                rows = [dict(r, id=self.preprint(r), pin=r.get("pmid"), pmcid=r.get("pmcid")) for r in rows
                        if self.preprint(r) in ok and r.get("pmid") and r.get("pmcid")]
            for r in rows:
                if len(out) >= limit:
                    break
                if r["id"] in self.L.papers:
                    continue
                pin = r["id"] if direct else r["pin"]
                if self.L.claim("papers.jsonl", r["id"], frontier=self.m["id"]):
                    out.append({"id": r["id"], "pin": pin, "doi": r.get("doi"), "title": r.get("title", "")[:200],
                                "text": r.get("pmcid") or r["id"]})
            else:
                rows = None
            if rows is not None:  # stopped mid-page: keep the cursor so the rest is read next turn
                break
            nxt = d.get("nextCursorMark")
            if not nxt or nxt == cursor:
                break
            cursor = nxt
        self.m["cursor"][q] = cursor
        return out

    @staticmethod
    def preprint(r):
        """The Europe PMC preprint id a published record links to ("Preprint in"), or None."""
        for c in (r.get("commentCorrectionList") or {}).get("commentCorrection", []):
            if c.get("source") == "PPR" and c.get("type") == "Preprint in" and re.fullmatch(r"PPR[1-9][0-9]*", c.get("id", "")):
                return c["id"]
        return None

    def server_pprs(self, pprs):
        """The ids among these that are bioRxiv/medRxiv preprints, not withdrawn or removed (memoised fleet-wide)."""
        todo = [x for x in dict.fromkeys(pprs) if ("ppr:" + x) not in self.L.cache]
        if todo:
            q = "(" + " OR ".join("EXT_ID:" + x for x in todo) + ") AND " + SERVERS
            d = get(f"{EPMC}/search?query={urllib.parse.quote(q)}&format=json&resultType=idlist&pageSize=100")
            if d is not None:
                hit = {x.get("id") for x in d.get("resultList", {}).get("result", [])}
                for x in todo:
                    self.L.memo("ppr:" + x, lambda x=x: x in hit)
        return {x for x in pprs if self.L.cache.get("ppr:" + x)}

    @staticmethod
    def fulltext(ref):
        """Plain text of the Results sections (whole body if none are marked); None if Europe PMC has no XML."""
        xml = ncbi_pmc(ref) if ref.startswith("PMC") else None
        if xml is None:
            xml = get(f"{EPMC}/{ref}/fullTextXML", accept="application/xml", tries=2)
        if not xml:
            return None
        xml = re.sub(r"<(ref-list|table-wrap|fig|supplementary-material|back)(?=[\s>])[\s\S]*?</\1>", " ", xml)
        body = xml.split("<body", 1)[-1]
        m = re.search(r'<sec\b[^>]*(sec-type="results"[^>]*>|>\s*<title>\s*(\d+\.?\s*)?Results\b)', body, re.I)
        pick = body
        if m:
            end = re.search(r"<sec\b[^>]*>\s*<title>\s*(\d+\.?\s*)?(Discussion|Conclusions?|(Materials and )?Methods|Materials)\b", body[m.end():], re.I)
            pick = body[m.start(): m.end() + end.start()] if end else body[m.start():]

        def plain(x):
            return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", x))).strip()
        return {"all": plain(xml), "results": plain(pick)}

    @staticmethod
    def windows(text, pad=1, cap=8):
        """Sentences that state a binding cue between two named entities, with `pad` neighbours each side (P7)."""
        sents = re.split(r"(?<=[.!?])\s+(?=[A-Z(])", text)
        keep = [i for i, x in enumerate(sents) if CUES.search(x) and len(ENTITY.findall(x)) >= 2 and not HEDGE.search(x) and not CITED.search(x)]
        spans = []
        for i in keep:
            a, b = max(0, i - pad), min(len(sents), i + pad + 1)
            if spans and a <= spans[-1][1]:
                spans[-1][1] = b
            else:
                spans.append([a, b])
        return [" ".join(sents[a:b]) for a, b in spans[:cap]]

    DISTIL = (
        "You read excerpts of one open preprint. List direct physical binding interactions the excerpts state as "
        "the paper's own findings (not hypotheses, not cited background) between a protein and another protein or a "
        "small molecule. Prefer {organism} proteins and the {compartment}, but list every stated pair. Return JSON "
        "{{\"pairs\": [{{\"receptor_gene\": gene symbol, \"receptor_as_written\": the name used in the sentence, "
        "\"partner_kind\": \"protein\"|\"chemical\", \"partner\": gene symbol or exact chemical name, \"partner_as_written\": "
        "the name used in the sentence, \"sentence\": one sentence copied verbatim}}]}}. At most {n} pairs. "
        "If none, {{\"pairs\": []}}."
    )

    def distil(self, paper, wins, n):
        f = self.m["frontier"]
        sys_ = self.DISTIL.format(n=n, compartment=f["compartment"], organism=f["organismName"])
        out = self.think("distil", sys_, "\n---\n".join(wins), max_tokens=900)
        pairs = (out.get("pairs") or [])[:n]
        self.log("distil", paper=paper["id"], chars=sum(map(len, wins)), n=len(pairs))
        return pairs

    # ---- resolve (deterministic, memoised fleet-wide) -----------------------------
    def uniprot(self, gene, located=True, org=None):
        if not re.fullmatch(r"[A-Za-z0-9-]{1,20}", gene or ""):
            return None
        org = org or self.m["frontier"]["organism"]
        orgs = [self.m["frontier"]["organism"], *self.orgs]

        def look():
            # one query per symbol for every fleet organism: reviewed entries whose gene name is exactly the symbol
            q = urllib.parse.quote(f"(gene_exact:{gene}) AND (reviewed:true) AND ("
                                   + " OR ".join(f"organism_id:{o}" for o in orgs) + ")")
            d = uniprot_get(f"https://rest.uniprot.org/uniprotkb/search?query={q}"
                            "&fields=accession,organism_id,cc_subcellular_location&size=25")
            hits = {}
            for r in d.get("results", []):
                o = (r.get("organism") or {}).get("taxonId")
                locs = [l.get("location", {}).get("value", "").lower() for c in r.get("comments", [])
                        if c.get("commentType") == "SUBCELLULAR LOCATION" for l in c.get("subcellularLocations", [])]
                hits.setdefault(str(o), {"id": "uniprot:" + r["primaryAccession"], "locs": locs})
            return hits

        try:
            r = self.L.memo(f"upx:{gene.upper()}", look).get(str(org))
        except OSError:  # UniProt unreachable: not a fact about the symbol, so nothing is cached
            return None
        if not r:
            return None
        term = self.m["frontier"]["locationTerm"].lower()
        return r if not located or any(term in l for l in r["locs"]) else None

    def chebi(self, name):
        def look():
            d = get("https://www.ebi.ac.uk/chebi/backend/api/public/es_search/?size=5&term=" + urllib.parse.quote(name or ""))
            for h in (d or {}).get("results", []):
                s = h["_source"]
                if s.get("stars") == 3 and (s.get("name") or "").lower() == (name or "").lower():
                    return {"id": "chebi:" + s["chebi_accession"].split(":")[1]}
            return None
        return self.L.memo("chebi:" + (name or "").lower(), look)

    # ---- read ladder ----------------------------------------------------------------
    READ = ("You are a reader. Given a passage from a paper and a claim, answer whether the passage itself states "
            "the claim as a finding of the paper (direct physical binding between the two named molecules). Reply "
            "with only {\"stated\": true} or {\"stated\": false}.")
    STRICT = ("You are a strict reader. Given a passage from a paper and a claim, answer whether the passage itself reports, "
              "as this paper's own experimental result, direct physical binding between the two named molecules. Answer false "
              "if the binding is cited or known background, a model, hypothesis or suggestion, only co-precipitation or "
              "co-localisation within a larger complex or list of interactors, between other molecules (a different subunit, "
              "family member or fragment named differently), or if either name does not appear. Reply with only "
              "{\"stated\": true} or {\"stated\": false}.")

    def read(self, rung, passage, a, b):
        self.L.count(rung)
        return self.think(rung, self.STRICT if rung in PANEL else self.READ, f"Passage:\n{passage}\n\nClaim: {a} binds {b}.", max_tokens=20,
                          schema=VERDICT).get("stated") is True

    @staticmethod
    def named(symbol, written):
        w = (written or "").strip()
        return f"{w} ({symbol})" if w and w.lower() != (symbol or "").lower() and len(w) < 80 else symbol

    def ladder(self, c, decoys):
        """True only if every candidate read says stated and no decoy read does; stops at the first miss."""
        trail = []
        receptor = self.named(c["receptor_gene"], c.get("receptor_as_written"))
        partner_name = self.named(c["partner"], c.get("partner_as_written"))
        # cheapest rung first, so most candidates die before the dear ones run (research#10): the strong rung
        # only reads probes the panel splits on or gets wrong
        decoy = decoys[2] if len(decoys) > 2 else decoys[0]
        for partner, want in [(partner_name, True)] + [(d, False) for d in decoys[:2]]:
            got = self.read("cheap", c["passage"], receptor, partner)
            trail.append(["cheap", partner, got])
            if got != want:
                return False, trail
        for partner, want in ((partner_name, True), (decoy, False)):
            votes = [self.read(r, c["passage"], receptor, partner) for r in PANEL]
            trail += [[r, partner, v] for r, v in zip(PANEL, votes)]
            if all(v == want for v in votes):
                continue
            got = self.read("strong", c["passage"], receptor, partner)
            trail.append(["strong", partner, got])
            if got != want:
                return False, trail
        return True, trail

    # ---- the wiki -------------------------------------------------------------------
    def page(self, pid):
        return get(f"{self.m['endpoint']}/wiki/{pid}")

    @staticmethod
    def has(page, predicate, obj):
        return any(c.get("predicate") == predicate and c.get("object") == obj for c in (page or {}).get("claims", []))

    def post(self, pid, claims):
        key = hashlib.sha256(json.dumps([pid, claims], sort_keys=True).encode()).hexdigest()[:32]
        cpath, out = self.dir / "rna" / f"{key}.claims.json", self.dir / "rna" / f"{key}.json"
        cpath.write_text(json.dumps(claims, indent=2))
        try:
            r = subprocess.run(["node", str(HERE / "transcribe.mjs"), self.m["endpoint"], pid, str(cpath)],
                               env={**os.environ, "HELIX_OUT": str(out), "HELIX_KEY": key}, capture_output=True, text=True, timeout=600)
        except subprocess.TimeoutExpired as e:
            r = e
            r.stderr = (e.stderr or b"").decode("utf-8", "replace") if isinstance(e.stderr, bytes) else (e.stderr or "transcribe timed out")
        cpath.unlink(missing_ok=True)
        if not out.exists():
            self.log("post_error", page=pid, stderr=r.stderr[-600:])
            return None
        res = json.loads(out.read_text())
        if res["status"] == 200:
            (self.dir / "receipts" / f"{key}.json").write_text(json.dumps(
                {"page": pid, "root": res["root"], "receipt": res["receipt"], "append": res["rna"]["append"]}, indent=2))
        else:
            self.log("refused", page=pid, status=res["status"], body=str(res.get("body", ""))[:300])
        out.unlink(missing_ok=True)
        res["key"] = key
        return res

    def seal(self, pid, build):
        """Build against the current page; one replan on stale_parent (P11). Chunks of <= 32 claims."""
        sealed = []
        for attempt in range(4):
            if attempt > 1:  # helix answers 503 "unavailable" when a pin source (UniProt, Europe PMC) is throttling it
                time.sleep(20 * attempt)
            page = self.page(pid)
            claims = build(page)
            if not claims:
                return sealed
            ok = True
            for i in range(0, len(claims), 32):
                res = self.post(pid, claims[i:i + 32])
                last = res and res["status"]
                if res and res["status"] == 200:
                    sealed.append({"page": pid, "n": len(res["rna"]["append"]), "root": res["root"], "key": res["key"],
                                   "useful": any(c["predicate"] == "binds" for c in claims[i:i + 32])})
                else:
                    ok = False
                    break
            if ok or (attempt and last not in (None, 503)):  # None: transcribe failed (pin source timed out)
                return sealed
        return sealed


def turn(fr, papers=20, pairs=4, terms=()):
    """One frontier turn. Returns sealed RNAs [{page, n, root}]."""
    m, gate = fr.m, fr.m["gate"]["read"]
    rng = random.Random(m["id"] + str(len(fr.L.papers)))
    found = fr.crawl(papers, terms)
    with ThreadPoolExecutor(6) as pool:
        texts = dict(zip([p["id"] for p in found], pool.map(lambda p: fr.fulltext(p["text"]), found)))
    cands = []
    for p in found:
        ft = texts[p["id"]]
        text = ft["all"] if ft else None
        wins = fr.windows(ft["results"]) if ft else []
        if not wins:
            fr.log("skip", paper=p["id"], why="no cue window" if text else "no full text")
            continue
        try:
            qs = fr.distil(p, wins, pairs)
        except Budget:
            raise
        except Exception as e:
            fr.log("error", paper=p["id"], why=type(e).__name__)
            continue
        for q in qs:
            s = re.sub(r"\s+", " ", q.get("sentence") or "").strip()
            idx = text.find(s) if len(s) > 20 else -1
            if idx < 0:
                fr.log("refuse", code="prose_leak", paper=p["id"])
                continue
            a, b, prot = q.get("receptor_gene"), q.get("partner"), q.get("partner_kind") == "protein"
            rec = fr.uniprot(a)
            part = fr.uniprot(b, located=False) if prot else fr.chebi(b)
            if prot and not rec:
                # the frontier's compartment may hold the partner instead: read the pair the other way round
                rec2 = fr.uniprot(b)
                if rec2:
                    rec, part = rec2, fr.uniprot(a, located=False)
                    q = {**q, "receptor_gene": b, "partner": a, "receptor_as_written": q.get("partner_as_written"),
                         "partner_as_written": q.get("receptor_as_written")}
            if not rec and part:
                # neither protein is annotated to this compartment: the page is per protein, so keep the organism gate only
                rec = fr.uniprot(a, located=False)
            if not rec or not part:
                # the paper's proteins may belong to another fleet organism (e.g. human proteins expressed in E. coli):
                # resolve both names exactly within that one organism
                for org in fr.orgs:
                    r1 = fr.uniprot(a, located=False, org=org)
                    r2 = (fr.uniprot(b, located=False, org=org) if prot else part) if r1 else None
                    if r1 and r2:
                        rec, part = r1, r2
                        break
            if not rec or not part or part["id"] == rec["id"]:
                fr.log("refuse", code="unresolved", paper=p["id"], gene=q.get("receptor_gene"), partner=q.get("partner"))
                continue
            key = f"{rec['id']}|{part['id']}|{p['pin']}"
            if not fr.L.claim("claims.jsonl", key, frontier=m["id"]):
                continue
            cands.append({**q, "paper": p, "subject": rec["id"], "object": part["id"],
                          "passage": text[max(0, idx - 600): idx + len(s) + 600]})
    released = []
    for c in cands:
        kind = c.get("partner_kind") if c.get("partner_kind") in DECOY_POOL else "protein"
        pool = [d for d in DECOY_POOL[kind] if d.lower() != c["partner"].lower() and d.lower() not in c["passage"].lower()]
        if len(pool) < 2:
            continue
        ok, trail = fr.ladder(c, rng.sample(pool, min(3, len(pool))))
        fr.log("verdict", subject=c["subject"], object=c["object"], paper=c["paper"]["id"], ok=ok, trail=trail,
               sentence=c.get("sentence", "")[:400])
        if ok:
            released.append(c)
    sealed = []
    by_page = {}
    for c in released:
        by_page.setdefault(c["subject"], []).append(c)
    for pid, cs in sorted(by_page.items()):
        def build(page, cs=cs):
            claims = [] if page else [
                {"predicate": "label", "object": "auto", "strand": "template", "pin": "auto", "read": gate},
                {"predicate": "length", "object": "auto", "strand": "template", "pin": "auto", "read": gate}]
            for c in cs:
                if not fr.has(page, "binds", {"id": c["object"]}):
                    claims.append({"predicate": "binds", "object": {"id": c["object"]}, "strand": "template",
                                   "pin": "paper:" + c["paper"]["pin"], "read": gate, "attest": gate})
            for ref in sorted({c["paper"]["pin"] for c in cs}):
                cited = ("ppr:" if ref.startswith("PPR") else "pmid:") + ref
                if not fr.has(page, "cites", {"id": cited}):
                    claims.append({"predicate": "cites", "object": {"id": cited}, "strand": "template",
                                   "pin": "paper:" + ref, "read": gate, "attest": gate})
            return claims if any(x["predicate"] == "binds" for x in claims) else []
        sealed += fr.seal(pid, build)
    for ref in sorted({c["paper"]["pin"] for c in released}):
        pid = ("ppr:" if ref.startswith("PPR") else "pmid:") + ref
        sealed += fr.seal(pid, lambda page: [] if page else [
            {"predicate": "label", "object": "auto", "strand": "template", "pin": "auto", "read": gate}])
    fr.log("turn", papers=len(found), candidates=len(cands), released=len(released), sealed=len(sealed),
           spent=round(fr.L.stats["spent"], 4))
    return sealed, released
