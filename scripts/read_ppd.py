#!/usr/bin/env python3
"""Reader of the PRISM light particle snapshots (.ppd, prism_common_object%save_pic_snapshot, [PIC] snapshot_save).

File <basename>-particles-<it 9 digits>-proc<rank 6 digits>.ppd, stream, little endian:
  header: b'PPD1', version int32, rank int32, n int32, stride int32, it int64, time float64, adim int32  (40 bytes)
  id int64[n], species int8[n] (1 positive charge, 2 negative, 3 neutral), position float32[n,3], velocity float32[n,3]

    frame = read_frame('P', 1000)          # all the ranks of iteration 1000, sorted by identifier
    frame['id'], frame['species'], frame['pos'], frame['vel'], frame['time']
    track = track_ids(['P'] , [0, 1000, 2000], ids)   # positions of given identifiers over frames (NaN once gone)
"""
import glob
import re
import numpy as np

HEADER = np.dtype([('magic', 'S4'), ('version', '<i4'), ('rank', '<i4'), ('n', '<i4'), ('stride', '<i4'),
                   ('it', '<i8'), ('time', '<f8'), ('adim', '<i4')])


def read_file(path):
    with open(path, 'rb') as f:
        h = np.frombuffer(f.read(HEADER.itemsize), dtype=HEADER)[0]
        if h['magic'] != b'PPD1':
            raise ValueError(f'{path}: not a PPD1 file')
        n = int(h['n'])
        idv = np.frombuffer(f.read(8 * n), dtype='<i8')
        sp = np.frombuffer(f.read(n), dtype='<i1')
        pos = np.frombuffer(f.read(12 * n), dtype='<f4').reshape(n, 3)
        vel = np.frombuffer(f.read(12 * n), dtype='<f4').reshape(n, 3)
    return {'it': int(h['it']), 'time': float(h['time']), 'stride': int(h['stride']), 'adim': int(h['adim']),
            'rank': int(h['rank']), 'id': idv, 'species': sp, 'pos': pos, 'vel': vel}


def iterations(basename):
    its = {int(m.group(1)) for p in glob.glob(f'{basename}-particles-*-proc*.ppd')
           for m in [re.search(r'-particles-(\d{9})-proc', p)] if m}
    return sorted(its)


def read_frame(basename, it):
    files = sorted(glob.glob(f'{basename}-particles-{it:09d}-proc*.ppd'))
    if not files:
        raise FileNotFoundError(f'no snapshot {basename} it {it}')
    parts = [read_file(p) for p in files]
    out = {k: np.concatenate([q[k] for q in parts]) for k in ('id', 'species', 'pos', 'vel')}
    order = np.argsort(out['id'], kind='stable')
    out = {k: v[order] for k, v in out.items()}
    out.update(it=parts[0]['it'], time=parts[0]['time'], stride=parts[0]['stride'], adim=parts[0]['adim'],
               ranks=len(files))
    if len(np.unique(out['id'])) != len(out['id']):
        raise ValueError(f'{basename} it {it}: duplicated identifiers')
    return out


def track_ids(basename, its, ids):
    """Positions [len(its), len(ids), 3] of the given identifiers (NaN where a particle is gone)."""
    ids = np.asarray(ids)
    out = np.full((len(its), len(ids), 3), np.nan)
    for a, it in enumerate(its):
        fr = read_frame(basename, it)
        k = np.searchsorted(fr['id'], ids)
        ok = (k < len(fr['id'])) & (fr['id'][np.minimum(k, len(fr['id']) - 1)] == ids)
        out[a, ok] = fr['pos'][k[ok]]
    return out


if __name__ == '__main__':
    import sys
    base = sys.argv[1]
    for it in iterations(base):
        fr = read_frame(base, it)
        sp = np.bincount(fr['species'], minlength=4)
        print(f'it {it:9d} t {fr["time"]:.6e} n {len(fr["id"])} (ranks {fr["ranks"]}, stride {fr["stride"]}) '
              f'species +:{sp[1]} -:{sp[2]} 0:{sp[3]} id {fr["id"].min() if len(fr["id"]) else "-"}..'
              f'{fr["id"].max() if len(fr["id"]) else "-"}')
