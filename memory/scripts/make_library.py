"""Build an SBOL2 library of N parts from real jet-library parts.

Real sequences and real SBOL structure; replicates get a unique URI/displayId
and a few random substitutions so that every part is a distinct sequence, the
way a real N-part library would be. Without the substitutions FlashText would
deduplicate identical keywords and SYNBICT 1's memory would be understated.

The URI rewriting has two rules that are easy to get wrong, and getting them
wrong silently produces a library that *parses* at the target size but
collapses back to the original parts once SBOL semantics are applied:

  1. An SBOL2 URI ends in its version: .../PSal_u45_M/1. A suffix appended to
     the whole URI lands on the version (.../PSal_u45_M/1_r1), so every
     replicate keeps the persistentIdentity .../PSal_u45_M and pySBOL2 treats
     them as versions of one part. The suffix has to go on the
     persistentIdentity, before the version: .../PSal_u45_M_r1/1.
  2. Only URIs inside the library's own identity space may be rewritten.
     sbol:type and sbol:role point at ontologies
     (http://www.biopax.org/...#DnaRegion); suffixing those turns every part
     into an unrecognised type.

usage: python make_library.py N out.xml SRC.xml [SRC.xml ...]
"""
import copy
import random
import sys

from lxml import etree

RDF = 'http://www.w3.org/1999/02/22-rdf-syntax-ns#'
SBOL = 'http://sbols.org/v2#'
ABOUT = f'{{{RDF}}}about'
RESOURCE = f'{{{RDF}}}resource'
Q = lambda n: f'{{{SBOL}}}{n}'

n_target, out = int(sys.argv[1]), sys.argv[2]
srcs = sys.argv[3:]
rng = random.Random(20261206)


def persistent_identity(el):
    """The object's identity without its version: what the suffix attaches to."""
    pid = el.find(Q('persistentIdentity'))
    if pid is not None and pid.get(RESOURCE):
        return pid.get(RESOURCE)
    return (el.get(ABOUT) or '').rsplit('/', 1)[0]


# Collect the real (ComponentDefinition, Sequence) pairs.
pairs, nsmap = [], {}
for src in srcs:
    root = etree.parse(src).getroot()
    nsmap.update({k: v for k, v in root.nsmap.items() if k})
    seqs = {e.get(ABOUT): e for e in root if etree.QName(e).localname == 'Sequence'}
    for cd in root:
        if etree.QName(cd).localname != 'ComponentDefinition':
            continue
        refs = [c.get(RESOURCE) for c in cd.iterchildren(Q('sequence'))]
        seq = next((seqs[r] for r in refs if r in seqs), None)
        if seq is not None and (seq.findtext(Q('elements')) or '').strip():
            pairs.append((cd, seq))
if not pairs:
    sys.exit('no CD/Sequence pairs found')

out_root = etree.Element(f'{{{RDF}}}RDF', nsmap={**nsmap, 'rdf': RDF, 'sbol': SBOL})


def retarget(el, rewrites, suffix):
    """Move one element and everything under it into a replicate identity space.

    rewrites maps persistentIdentity -> replicate persistentIdentity. A URI is
    rewritten only if it is one of those identities or sits under it, which
    leaves ontology terms and references to other library parts alone.
    """
    for node in el.iter():
        for attr in (ABOUT, RESOURCE):
            v = node.get(attr)
            if v is None:
                continue
            for pid, new_pid in rewrites.items():
                if v == pid or v.startswith(pid + '/'):
                    node.set(attr, new_pid + v[len(pid):])
                    break
    did = el.find(Q('displayId'))
    if did is not None:
        did.text = (did.text or '') + suffix


def mutate(seq_el):
    """A few substitutions, so this replicate is a distinct sequence."""
    e = seq_el.find(Q('elements'))
    s = list(e.text or '')
    if not s:
        return
    for _ in range(max(3, len(s) // 100)):
        i = rng.randrange(len(s))
        s[i] = rng.choice([b for b in 'ACGT' if b != s[i].upper()])
    e.text = ''.join(s)


written = 0
rep = 0
while written < n_target:
    for cd, seq in pairs:
        if written >= n_target:
            break
        cd2, seq2 = copy.deepcopy(cd), copy.deepcopy(seq)
        if rep:
            suffix = f'_r{rep}'
            rewrites = {}
            for el in (cd2, seq2):
                pid = persistent_identity(el)
                if pid:
                    rewrites[pid] = pid + suffix
            retarget(cd2, rewrites, suffix)
            retarget(seq2, rewrites, suffix)
            mutate(seq2)
        out_root.append(cd2)
        out_root.append(seq2)
        written += 1
    rep += 1

etree.ElementTree(out_root).write(out, xml_declaration=True, encoding='utf-8', pretty_print=True)
print(f'{out}  {written} parts  {rep} replicate rounds')
