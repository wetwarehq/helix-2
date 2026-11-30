# helix-2

Ramanujan-HDX research swarm over bioRxiv/medRxiv (WET-155). It reads open full-text preprints from Europe PMC (`SRC:PPR`) and seals verified binding claims on [helix](https://github.com/wetwareorg/helix) at `getwetware.xyz`. Each sealed RNA is one commit here.

    OPENROUTER_API_KEY=... HELIX_EDITOR_SEED=... HELIX_READER_SEED=... GITHUB_TOKEN=... \
      runner/run.sh --commits 1000 --budget 10 --hours 12 [--ppr-live]

- `runner/fleet.py` runs 80 frontiers (10 compartments × 8 organisms) on a random 6-regular graph. Neighbours exchange only sealed gene symbols. One edge per cycle gets a seam audit. The run stops at commits, budget or hours.
- `runner/campaign.py` runs one frontier turn: crawl → cue windows (±600 chars) → distil → resolve (UniProt/ChEBI) → fleet-wide claim → read ladder → transcribe.
  - Read ladder: the cheap reader (claude-haiku-5.5) does 1 candidate and 2 decoy reads. The strong reader (claude-sonnet-5.5) does 1 candidate and 1 decoy read. It stops at the first miss.
- `runner/transcribe.mjs` is the helix editor client. `paper:<ref>` pins a PMID or a `PPR` preprint id.
- Until wetwareorg/helix#23 is deployed, a preprint is pinned through its open-access published PMID. With `--ppr-live`, it is pinned as `ppr:` directly.
- `state/` holds the shared ledger: spend, calls, tokens, rung reads, claimed papers and triples. `campaigns/<frontier>/` holds manifests, traces and receipts.
