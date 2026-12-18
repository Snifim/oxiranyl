"""Read only the exact public files in the existing CP-17 evidence record."""
from collections import Counter
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def inspect(folder):
    expected = json.loads((ROOT/'benchmarks/cp17-pymol.json').read_bytes())['inputs']
    blobs = {}
    for path in (folder/'8p0t.cif.gz', folder/'X5C.cif', ROOT/'chemflow/web/tv-results.json'):
        data = path.read_bytes()
        check(hashlib.sha256(data).hexdigest() == expected[path.name],
              'Source changed. Stop and review the new record.')
        blobs[path.name] = data
    # Field offsets below are specific to these byte-pinned files, not a CIF reader.
    rows = [s.split() for s in blobs['X5C.cif'].decode().splitlines() if s.startswith('X5C ')]
    elements = {r[1]: r[3] for r in rows if len(r)==21}
    edges = {}
    for r in rows:
        if len(r)==7 and r[3] in ('SING','DOUB','TRIP'):
            for i,j in ((1,2),(2,1)):
                edges.setdefault(r[i], {})[r[j]] = r[3]
    check(edges['C46']==dict.fromkeys(('C45','H40','H41','H42'),'SING')
          and elements['C46']=='C' and all(elements[a]=='H' for a in ('H40','H41','H42'))
          and set(edges['C45'])=={'C37','C54','O47','C46'}, 'Review C45 assignment')
    copies, links = {}, {}
    for row in gzip.decompress(blobs['8p0t.cif.gz']).decode().splitlines():
        if 'X5C' not in row:
            continue
        r = row.split()
        if row.startswith('HETATM') and r[5]=='X5C':
            atoms = copies.setdefault(r[6],{})
            check(r[3] not in atoms, 'Ambiguous component')
            atoms[r[3]] = r[2]
        if row.startswith('covale') and r[13]=='X5C':
            check(r[5:8]==['THR','1','N'] and r[15]=='C51' and r[18:21]==[r[4],'THR','2']
                  and r[12] not in links, 'Unresolved inter-residue link')
            links[r[12]]=r[4]
    heavy = {k:v for k,v in elements.items() if v!='H'}
    check(links=={'CA':'I','DA':'L','EA':'W','FA':'Z'} and copies.keys()==links.keys()
          and all(c==heavy for c in copies.values()), 'Model versus CCD mismatch')
    dataset = json.loads(blobs['tv-results.json'])
    parent = dataset['variants']['parent']
    check([heavy[i] for i in dataset['scaffold']]==parent['atoms'][:44]
          and dataset['scaffold'][36]=='C37' and [36,44] in parent['bonds']
          and [44,45] in parent['bonds'] and parent['atoms'][44:46]==['C','O'],
          'Mapping conflict')
    proposed = Counter(parent['atoms'])+Counter(C=4,N=1,O=2)
    observed = Counter(heavy.values())
    check(observed==Counter(C=45,N=6,O=6) and proposed==Counter(C=44,N=6,O=7),
          'Review conditional chemical inventory')
    return dict(schema='cp17-evidence/1', sources={k:expected[k] for k in blobs},
                assemblyCopies=links, connection='X5C C51 to THR N (author 2, label 1)',
                C46=edges['C46'], element=heavy['C46'], observed=observed,
                hypothesis='free CP-17 plus one in-chain Thr, no heavy atom loss',
                expected=proposed, correspondence='C37 to C45 to C46 versus parent C to C to O',
                hold=['element and product stereochemistry','local density','independent atom map',
                      'product parameters and linkage review'], searchAllowed=False,
                promotion=False)


if __name__=='__main__':
    print(json.dumps(inspect(Path(sys.argv[1])), indent=2,sort_keys=True))
