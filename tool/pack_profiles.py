#!/usr/bin/env python3
"""Optional provenance utility; not used by the offline build or execution.

Convert the publicly sourced HMM text files named in profile_sources.json.
Usage: python pack_profiles.py <directory-of-original-HMM-files> <output-directory>
The source files must match the recorded uncompressed-text hashes.
"""
import hashlib
import json
import math
import sys
from pathlib import Path


def main():
    source, destination = map(Path, sys.argv[1:])
    records = json.loads(Path(__file__).with_name('profile_sources.json').read_text())['profiles']
    output = [str(len(records))]
    for record in records:
        identifier = record['accession'].split('.')[0]
        text = (source / (identifier + '.hmm')).read_text()
        digest = hashlib.sha256(text.encode()).hexdigest()
        if digest != record['sha256']:
            raise ValueError(f'Profile revision differs from the frozen source: {identifier}')
        lines = text.splitlines()
        meta = {r.split()[0]: r.split()[1:] for r in lines if r and r[0].isalpha()}
        length = int(meta['LENG'][0])
        start = next(i for i, line in enumerate(lines) if line.strip().startswith('COMPO'))
        background = list(map(float, lines[start + 1].split()))

        def transitions(line):
            return [-(float(x) if x != '*' else 50) / math.log(2) for x in line.split()]

        rows = [[0] * 20 + transitions(lines[start + 2])]
        for i in range(length):
            fields = lines[start + 3 + 3*i].split()
            match = [(background[j] - float(fields[j+1])) / math.log(2) for j in range(20)]
            rows.append(match + transitions(lines[start + 5 + 3*i]))
        output.append(f"{identifier} {meta['NAME'][0]} {length} {float(meta['GA'][0])}")
        output.extend(' '.join(str(round(x * 32)) for x in row) for row in rows)
    destination.mkdir(parents=True, exist_ok=True)
    (destination / 'profiles.txt').write_text('\n'.join(output) + '\n')


if __name__ == '__main__':
    main()
