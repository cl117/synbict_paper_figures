# Ten-plasmid timing check: where FlashText's time goes

The 1,166-plasmid benchmark timed FlashText with SYNBICT 1, which rebuilds its
trie for every plasmid, and timed the aligners against indexes built once. This
check splits the two on ten plasmids that are on this machine (2 Addgene, 8
Cello circuits; library: SYNBICT/example/jet_libs).

- `v1.py` -> `v1.json`: SYNBICT 1 (`~/git_repo/synbict-v1`), trie build and
  annotate timed separately.
- `v2.py` -> `v2.json`: SYNBICT 2 (`~/git_repo/SYNBICT`, part-store): FlashText
  with the trie built once, FlashText rebuilding it per plasmid, and BLASTN /
  BWA / Minimap2 in exact mode with seed 11.

Run each from a scratch directory, with the plasmid paths as arguments:

    python -W ignore v2.py PLASMID...
    python -W ignore v1.py PLASMID...

Medians per plasmid: SYNBICT 1 6.7 s (trie 6.6 s); SYNBICT 2 FlashText 26 ms
with the trie built, 8.8 s rebuilding it; BWA 109 ms, BLASTN 186 ms, Minimap2
229 ms. Both FlashText implementations add the same number of annotations to
every plasmid.
