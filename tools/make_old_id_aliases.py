#!/usr/bin/env python3
"""Alias table (RosettaStone ALIAS_TABLES format) from an old-ID -> new-ID map of a renamed gene set.

    make_old_id_aliases.py --id-map OLD2NEW.tsv --t2g transcript2gene.txt --source GENESET \
        [--gff genes.gff] [--live-prefix STRIP=ADD] [--type previous_id] > aliases.tsv

Output columns: alias  accession  source  type   (accession = a transcript ID of the new set,
the IDs RosettaStone maps; an alias maps wherever its accession maps).

  * an old ID mapped to a new TRANSCRIPT -> one line for that transcript
  * an old ID mapped to a new GENE       -> one line per transcript of that gene
  * --gff: merged_ID=<old> attributes on gene lines are added the same way (type merged_id)
  * --live-prefix STRIP=ADD: also the form the old set had on the live site (MOOP metadata
    moop-strip-id-prefix / moop-add-id-prefix), e.g. Genus_species_X -> GenSpe_X (type live_id)
Stops with an error if a new ID is in neither the transcript nor the gene column of --t2g.
"""
import argparse
import sys
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--id-map', required=True)
    ap.add_argument('--t2g', required=True)
    ap.add_argument('--source', required=True)
    ap.add_argument('--gff')
    ap.add_argument('--live-prefix')
    ap.add_argument('--type', default='previous_id')
    a = ap.parse_args()

    tx = set()
    gene_tx = defaultdict(list)
    with open(a.t2g) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 2:
                continue
            tx.add(f[0])
            gene_tx[f[1]].append(f[0])

    def targets(new_id):
        if new_id in tx:
            return [new_id]
        if new_id in gene_tx:
            return gene_tx[new_id]
        sys.exit(f'ERROR: {new_id} is neither a transcript nor a gene of {a.t2g}')

    pairs = []          # (old, new, type)
    with open(a.id_map) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) >= 2 and f[0] and f[1]:
                pairs.append((f[0], f[1], a.type))
    if a.gff:
        with open(a.gff) as fh:
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if len(f) < 9 or f[2] != 'gene':
                    continue
                attrs = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
                if 'merged_ID' in attrs:
                    for old in attrs['merged_ID'].split(','):
                        pairs.append((old, attrs['ID'], 'merged_id'))

    strip = add = None
    if a.live_prefix:
        strip, add = a.live_prefix.split('=', 1)

    seen = set()
    out = sys.stdout
    out.write('alias\taccession\tsource\ttype\n')
    for old, new, typ in pairs:
        forms = [(old, typ)]
        if strip is not None and old.startswith(strip):
            forms.append((add + old[len(strip):], 'live_id'))
        for alias, t in forms:
            for acc in targets(new):
                key = (alias, acc)
                if key in seen:
                    continue
                seen.add(key)
                out.write(f'{alias}\t{acc}\t{a.source}\t{t}\n')


if __name__ == '__main__':
    main()
