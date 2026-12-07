# Peak memory by phase — one plasmid, one library

`mem_profile_peak.py`. Sample: `addgene100006.xml` (1 ComponentDefinition,
13,281 bp). Library: `SYNBICT/example/jet_libs`, 10 files / 31 MB / 7,616 CD /
4,889 DNA features. Machine: 20 cores, 31 GB. 2026-12-06.

```
python mem_profile_peak.py prep --workdir WORK
python mem_profile_peak.py CONFIG --target addgene100006.xml --workdir WORK \
       --v1-root /path/to/a/master/checkout --json CONFIG.json
```

Each config runs in its own process: peak RSS is a high-water mark, so two
configs in one process would report the larger one twice. The part store and
the three aligner indexes are built by `prep` and are not charged here — `-bi`
is paid once per library, everything measured here is paid by every run.

## Result

| config | peak phase | peak MB | per phase (MB) |
|---|---|---|---|
| flashtext (master) | annotate | **1,503.8** | load_target 66, load_library 652, build_trie 1,504, annotate 1,504 |
| bwa exact | align | 173.6 | load_target 75, open_store 76, **align 174**, annotate 79 |
| blast exact | align | 147.1 | load_target 75, open_store 76, **align 147**, annotate 77 |
| minimap2 exact | align | 210.0 | load_target 75, open_store 76, **align 210**, annotate 79 |
| prokka+blast exact | align_prokka | 602.9 | load_target 75, open_store 77, align 147, **align_prokka 603**, annotate 77 |

External tool's own share of the align peak: bwa 97.0, blastn 70.6,
minimap2 133.6, prokka 526.2 MB.

## Annotate is not the peak

The hypothesis going in was that annotation is the peak step. It is not.

- **SYNBICT 2: annotate is the cheapest phase of the run** (77-79 MB, barely
  above the 75 MB floor of a loaded interpreter). The peak is the external
  aligner, and most of it is the tool's own RSS rather than SYNBICT's.
- **SYNBICT 1: `annotate` shows the peak only because peak RSS is a high-water
  mark.** `build_trie` had already reached 1,503.6 MB and annotation added
  0.2 MB. The memory is the resident library plus the FlashText trie; it is
  allocated before annotation starts and never released.

So the figure should attribute SYNBICT 1's memory to holding the library, not
to annotating — which is the same claim the loading panels make, now with the
phase breakdown behind it.

## Two problems this run exposed

1. **The conda environment has drifted off SYNBICT's declared pin.**
   `AttributeError: module 'packaging.version' has no attribute
   'NegativeInfinity'`, raised from pySBOL2's
   `OwnedObject.find_persistent_identity`, which seeds its "newest version so
   far" with that sentinel. packaging 22 removed it.

   **This is not a SYNBICT bug.** `pyproject.toml` and `environment.yml` both
   pin `packaging<22` and both carry the reason in a comment. The
   `synbict_conda` environment has packaging **26.4**, so something upgraded it
   past the pin after the environment was built.

   While the environment is in that state, SYNBICT dies on any target whose
   URIs do not match the library's verbatim -- reproduced on the CLI, exact and
   similar mode alike:

   ```
   python -m sequences_to_features -n http://examples.org -ps test.parts.sqlite \
          -t addgene100006.xml -o out.xml -blastn -exact -m 1000 -M 40 -np -ni
   ```

   The earlier 8-plasmid benchmark did not hit it only because those targets
   came from FASTA, so their URIs matched exactly and the fallback was never
   reached. `mem_profile_peak.patch_packaging()` restores the sentinel so the
   measurement could run; **the real fix is to put the environment back on the
   pin** (`conda install 'packaging<22'`), after which the shim is a no-op.

2. **`/usr/bin/time -f %M` understates peak memory for tools that fan out.**
   `%M` is the largest single process in the tree; this script sums the parent
   and every exec'd descendant alive at the same instant. For Prokka, which
   runs a pipeline of tools, the two differ by ~7x: the earlier annotation
   benchmark reported 78 MB, this reports 603 MB. For a figure captioned "peak
   memory", the sum is the honest number, because it is what the machine has
   to provide. **Figure 2k's numbers come from `/usr/bin/time` and understate
   Prokka badly; the three DNA aligners are affected less but in the same
   direction.**

---

# Panel k, remeasured: 8 cello plasmids, total RSS

`run_panel_k.sh`. Same library (`SYNBICT/example/jet_libs`, 10 files, 4,889 DNA
parts), 8 cello plasmids, exact mode, one process per run. Peak is parent +
exec'd descendants, i.e. what the machine has to provide.

| config | n | peak MB (mean) | min–max | of which the tool | peak phase |
|---|---|---|---|---|---|
| flashtext (master) | 8 | **1,506.5** | 1,506.4–1,506.7 | — | annotate (see below) |
| bwa exact | 8 | **87.9** | 87.6–88.2 | 8.9 | align |
| minimap2 exact | 8 | **133.7** | 127.9–153.3 | 54.7 | align |
| blast exact | 8 | **151.2** | 150.3–152.1 | 72.2 | align |
| prokka+blast exact | 8 | **502.7** | 427.5–594.9 | 423.5 | align_prokka |

Phase means (MB):

```
flashtext           load_target  68  load_library 654  build_trie 1506  annotate 1507
bwa_exact           load_target  78  open_store    79  align         88  annotate   82
blast_exact         load_target  78  open_store    79  align        151  annotate   81
minimap2_exact      load_target  78  open_store    79  align        134  annotate   82
prokka_blast_exact  load_target  78  open_store    79  align        151  align_prokka 503  annotate 82
```

## Against the old panel k

The old numbers came from `/usr/bin/time -f %M`, which reports the largest
single process in the tree, not the total.

| | old (`%M`) | new (total) | |
|---|---|---|---|
| BWA exact | 85.6 | 87.9 | unchanged -- bwa's own RSS is only 9 MB, so the parent was already the largest process |
| Minimap2 exact | 85.5 | 133.7 | **+56%** |
| BLASTN exact | 84.7 | 151.2 | **+78%** |
| Prokka | 78.4 | 502.7 | **6.4x** |

The ranking changes: under `%M` all four tools looked identical at ~85 MB,
because `%M` was reporting the Python process in every case and never the
tool. Under the total they differ by 5.7x, and Prokka is in a different class.

FlashText moved too (1,161.7 -> 1,506.5), but for an unrelated reason: the old
run was given `real_4889.xml`, one file holding only the DNA parts, while this
one is given the jet libraries as they ship -- 10 files, 7,616
ComponentDefinitions, of which 2,727 are not DNA. pySBOL2 holds those 2,727
too; the part store never stores them. Giving both versions the library as it
ships is the fair comparison, so 1,506.5 is the number to use, and the gap is
itself part of the result.

## Annotate is still not the peak

Across all 40 runs the peak phase was `align`/`align_prokka` for every SYNBICT 2
run and `annotate` for every FlashText run -- the latter only as a high-water
mark: `build_trie` had already reached 1,506 MB and annotation added ~1 MB.
