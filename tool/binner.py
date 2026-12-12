#!/usr/bin/env python3
"""ContourBin: length-aware composition and coverage clustering."""
import sys
import time
import tempfile
import subprocess
from pathlib import Path
import numpy as np
from model import composition, Model


def log(message):
    print('ContourBin: ' + message, file=sys.stderr, flush=True)


def load_depth(path, names):
    index = {c: i for i, c in enumerate(names)}
    with open(path) as f:
        header = f.readline().rstrip().split('\t')
        samples = max(1, (len(header) - 3) // 2)
        depth = np.zeros((len(names), samples), dtype=np.float32)
        variance = np.zeros_like(depth)
        for line in f:
            a = line.split()
            i = index.get(a[0]) if a else None
            if i is None:
                continue
            if len(a) >= 5:
                depth[i] = [float(a[3 + 2*j]) for j in range(samples)]
                variance[i] = [float(a[4 + 2*j]) for j in range(samples)]
            else:
                depth[i, 0] = float(a[2])
    np.nan_to_num(depth, copy=False, nan=0, posinf=0, neginf=0)
    np.nan_to_num(variance, copy=False, nan=0, posinf=0, neginf=0)
    return np.maximum(depth, 0), np.maximum(variance, 0)


def main():
    fasta, table, _manifest, output, threads = sys.argv[1:]
    start = time.monotonic()
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='contourbin-', dir=output.parent) as tmp:
        meta, data = Path(tmp)/'names.tsv', Path(tmp)/'features.bin'
        edge_file, marker_file = Path(tmp)/'edges.tsv', Path(tmp)/'markers.tsv'
        subprocess.run([str(Path(__file__).with_name('features')), fasta, str(meta), str(data), threads, str(edge_file), str(Path(__file__).with_name('profiles.txt')), str(marker_file)], check=True)
        rows = [line.rstrip().split('\t') for line in open(meta)]
        names = [r[0] for r in rows]
        lengths = np.array([int(r[1]) for r in rows], dtype=np.int64)
        if not len(names):
            output.write_text('')
            return
        features = np.memmap(data, dtype=np.float32, mode='r', shape=(len(names),3,136))
        depth, variance = load_depth(table, names)
        features_x, _, df = composition(features, lengths)
        features._mmap.close()
        del features
        marker_count = int(open(Path(__file__).with_name('profiles.txt')).readline())
        markers = np.zeros((len(names),marker_count),np.uint8)
        with open(marker_file) as f:
            for line in f:
                contig, family, *_ = line.split()
                markers[int(contig),int(family)] = 1
        edges = np.loadtxt(edge_file,dtype=np.int32,ndmin=2) if edge_file.stat().st_size else np.empty((0,3),np.int32)
        if len(edges):
            # Retain one strongest overlap for each pair of contigs.
            pairs = {}
            for a,b,overlap in edges:
                pairs[(int(a),int(b))] = max(int(overlap),pairs.get((int(a),int(b)),0))
            edges = np.array([(a,b,v) for (a,b),v in sorted(pairs.items())],np.int32)
        log(f'{int(markers.sum())} marker presences; {len(edges)} terminal-overlap links')
        model = Model(features_x,depth,variance,lengths,markers,edges,int(threads),df)
        labels = model.run()
        if not np.any(labels >= 0):
            labels[np.argmax(lengths)] = 0
        with open(output, 'w') as f:
            for name, label in zip(names, labels):
                if label >= 0:
                    f.write(f'{name}\tbin_{label+1}\n')
        log(f'{len(set(labels[labels>=0]))} bins; {np.sum(labels>=0)} contigs; {time.monotonic()-start:.3f} s')


if __name__ == '__main__':
    main()
