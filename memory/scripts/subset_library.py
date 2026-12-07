"""Cut a library of N real parts out of the jet libraries.

Replicating a handful of parts (the earlier make_library.py) measures SYNBICT 1
at its best: the replicates all carried exact-matching sequence URIs, one
Sequence each and few components, and every one of those properties divides
into pySBOL2's cost. Subsetting the real libraries keeps the real URIs, the
real part lengths and the real object graph, and needs no URI rewriting at all
-- which is also where the replicating generator went wrong twice.

Parts are drawn from a seeded shuffle of the pooled (ComponentDefinition,
Sequence) pairs, so a subset spans every source collection rather than taking
one file's parts first, and subset(N) is reproducible and nested-ish across N.

Composite parts may reference components that fall outside the subset. Those
references stay dangling, which is what FeatureLibrary already tolerates: it
records sub-component definition URIs without resolving them.

usage: python subset_library.py N out.xml SRC.xml [SRC.xml ...]
"""
import random
import sys

from lxml import etree

RDF = 'http://www.w3.org/1999/02/22-rdf-syntax-ns#'
SBOL = 'http://sbols.org/v2#'
ABOUT = f'{{{RDF}}}about'
RESOURCE = f'{{{RDF}}}resource'
Q = lambda n: f'{{{SBOL}}}{n}'
# FeatureLibrary keeps only DNA ComponentDefinitions, so the subset must apply
# the same filter: otherwise N parts in the file is not N features in the
# library and the figure's x axis means nothing. On the jet libraries the
# difference is large -- 7,314 CD/Sequence pairs, 4,889 of them DNA.
BIOPAX_DNA = 'http://www.biopax.org/release/biopax-level3.owl#DnaRegion'

n_target, out = int(sys.argv[1]), sys.argv[2]
srcs = sys.argv[3:]

pairs, nsmap = [], {}
for src in srcs:
    root = etree.parse(src).getroot()
    nsmap.update({k: v for k, v in root.nsmap.items() if k})
    seqs = {e.get(ABOUT): e for e in root if etree.QName(e).localname == 'Sequence'}
    for cd in root:
        if etree.QName(cd).localname != 'ComponentDefinition':
            continue
        types = [t.get(RESOURCE) for t in cd.iterchildren(Q('type'))]
        if BIOPAX_DNA not in types:
            continue
        refs = [c.get(RESOURCE) for c in cd.iterchildren(Q('sequence'))]
        hits = [seqs[r] for r in refs if r in seqs]
        if hits and (hits[0].findtext(Q('elements')) or '').strip():
            pairs.append((cd, hits))

if not pairs:
    sys.exit('no CD/Sequence pairs found')
if n_target > len(pairs):
    sys.exit(f'asked for {n_target} parts, the sources hold {len(pairs)}')

random.Random(20261206).shuffle(pairs)
chosen = pairs[:n_target]

out_root = etree.Element(f'{{{RDF}}}RDF', nsmap={**nsmap, 'rdf': RDF, 'sbol': SBOL})
written_seqs = set()
for cd, hits in chosen:
    out_root.append(cd)
    for seq in hits:
        if seq.get(ABOUT) not in written_seqs:
            written_seqs.add(seq.get(ABOUT))
            out_root.append(seq)

etree.ElementTree(out_root).write(out, xml_declaration=True, encoding='utf-8',
                                  pretty_print=True)
print(f'{out}  {len(chosen)} parts  {len(written_seqs)} sequences '
      f'(pool: {len(pairs)})')
