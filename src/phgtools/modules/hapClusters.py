"""
hapclusters: group near-identical haplotypes within each PHG reference range by k-mer similarity.

PHG gives a different haplotype ID (the MD5 of the sequence) to haplotypes that differ by a single base, so
near-identical haplotypes of different accessions look unrelated in paintings. This module:

  1. reads the haplotypes of every pangenome hVCF (ID, carrier samples, assembly regions, reference range);
  2. pulls each haplotype sequence from the PHG AGC archive (`agc getctg`, streamed in memory: no temporary
     FASTA files are written) and checks that its MD5 equals the haplotype ID;
  3. builds a canonical k-mer profile per haplotype: every k-mer for ranges whose longest haplotype is shorter
     than --exact-below, a FracMinHash sample (1/--scaled) for longer ranges;
  4. computes all pairwise distances within each range: Jaccard -> Mash distance, an estimate of the per-base
     divergence (0.001 ~ 1 difference per kb; presence/absence of sequence also counts);
  5. clusters each range's haplotypes by complete linkage at --max-dist (every pair in a cluster is within it).

Outputs (in --output-dir):
  hap_clusters.tsv        ref_range, hapID, cluster_id, n_haps_in_cluster, max_dist_in_cluster, hap_length, carriers
  hap_distances.tsv.gz    every pair within a range (re-cluster later with --from-distances, no AGC needed)
  hap_clusters_summary.tsv and plots (distance distribution, haplotypes vs clusters along each chromosome)

The cluster table is read by `phgtools haplopainting --hap-clusters`.
"""
import argparse
import gzip
import hashlib
import os
import re
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

import numpy as np

#######################################################################################################
#                                      hVCF PARSING
#######################################################################################################

ALT_RE = re.compile(r'^##ALT=<ID=([^,>]+)')
SAMPLE_RE = re.compile(r'SampleName=([^,>]+)')
REGIONS_RE = re.compile(r'Regions=("([^"]+)"|([^,>]+))')
REFRANGE_RE = re.compile(r'RefRange=([^:,>]+):(\d+)-(\d+)')
REGION_RE = re.compile(r'([^,:"]+):(\d+)-(\d+)')


def read_samples_list(path):
    """Genotypes with Group Reference or Pangenome from a haplopainting samples list (None = all hVCFs)."""
    keep = set()
    with open(path) as f:
        header = None
        for line in f:
            parts = line.split()
            if not parts:
                continue
            if header is None:
                header = [p.strip() for p in parts]
                continue
            row = dict(zip(header, parts))
            if row.get('Group') in ('Reference', 'Pangenome'):
                keep.add(row['Genotype'])
    return keep


def parse_hvcfs(hvcf_folder, genotypes=None, chromosomes=None, verbose=False):
    """Return {(chr, start, end): {hapID: info}} and carriers {hapID: set(samples)}.

    info = {'sample': a sample carrying it (used for AGC extraction), 'regions': [(contig, start, end)]}
    with hVCF 1-based inclusive coordinates; start > end means the reverse strand.
    """
    files = sorted(f for f in os.listdir(hvcf_folder) if f.endswith('.h.vcf') or f.endswith('.h.vcf.gz'))
    ranges = defaultdict(dict)
    carriers = defaultdict(set)
    used = []
    for fn in files:
        name = fn.split('.h.vcf')[0]
        if genotypes is not None and name not in genotypes:
            continue
        used.append(name)
        path = os.path.join(hvcf_folder, fn)
        opener = gzip.open if fn.endswith('.gz') else open
        with opener(path, 'rt') as f:
            for line in f:
                if not line.startswith('##'):
                    if line.startswith('#'):
                        continue
                    break                       # ALT lines are all in the header
                m = ALT_RE.match(line)
                if not m:
                    continue
                hap = m.group(1)
                rr = REFRANGE_RE.search(line)
                rg = REGIONS_RE.search(line)
                sm = SAMPLE_RE.search(line)
                if not (rr and rg and sm):
                    continue
                key = (rr.group(1), int(rr.group(2)), int(rr.group(3)))
                if chromosomes and key[0] not in chromosomes:
                    continue
                regions = [(c, int(a), int(b)) for c, a, b in REGION_RE.findall(rg.group(2) or rg.group(3))]
                if hap not in ranges[key]:
                    ranges[key][hap] = {'sample': sm.group(1).strip(), 'regions': regions}
                carriers[hap].add(name)
    if verbose:
        print(f"hVCFs used ({len(used)}): {', '.join(used)}")
    if genotypes is not None:
        missing = set(genotypes) - set(used)
        if missing:
            print(f"WARNING: no hVCF found for: {', '.join(sorted(missing))}")
    return ranges, carriers


#######################################################################################################
#                                      SEQUENCES FROM AGC
#######################################################################################################

_COMP = bytes.maketrans(b'ACGTNacgtn', b'TGCANtgcan')


def agc_fetch(agc_bin, agc_file, specs, max_arg=100000):
    """Run `agc getctg` for a list of 'contig@sample:from-to' (0-based, inclusive) specs, in memory.
    Returns the sequences (bytes) in the same order as specs."""
    out = []
    i = 0
    while i < len(specs):
        batch, size = [], 0
        while i < len(specs) and (not batch or size + len(specs[i]) < max_arg):
            batch.append(specs[i])
            size += len(specs[i]) + 1
            i += 1
        res = subprocess.run([agc_bin, 'getctg', agc_file] + batch, stdout=subprocess.PIPE,
                             stderr=subprocess.PIPE, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"agc getctg failed: {res.stderr.decode(errors='replace')[:500]}")
        seqs, cur = [], None
        for line in res.stdout.split(b'\n'):
            if line.startswith(b'>'):
                if cur is not None:
                    seqs.append(b''.join(cur))
                cur = []
            elif cur is not None:
                cur.append(line.strip())
        if cur is not None:
            seqs.append(b''.join(cur))
        if len(seqs) != len(batch):
            raise RuntimeError(f"agc returned {len(seqs)} sequences for {len(batch)} queries")
        out.extend(seqs)
    return out


def haplotype_sequences(haps, agc_bin, agc_file):
    """{hapID: info} -> {hapID: uppercase sequence bytes}; regions concatenated in order, reversed ones
    reverse-complemented (PHG convention)."""
    specs, owners = [], []
    for hap, info in haps.items():
        for contig, a, b in info['regions']:
            lo, hi = min(a, b), max(a, b)
            specs.append(f"{contig}@{info['sample']}:{lo - 1}-{hi - 1}")
            owners.append((hap, a > b))
    parts = defaultdict(list)
    for (hap, rev), s in zip(owners, agc_fetch(agc_bin, agc_file, specs)):
        s = s.upper()
        parts[hap].append(s.translate(_COMP)[::-1] if rev else s)
    return {hap: b''.join(p) for hap, p in parts.items()}


#######################################################################################################
#                                      K-MERS AND DISTANCES
#######################################################################################################

_LUT = np.full(256, 4, dtype=np.uint8)
for _c, _v in zip(b'ACGT', range(4)):
    _LUT[_c] = _v


def _mix64(x):
    """splitmix64 finaliser (vectorised): a well-spread hash of the k-mer value for FracMinHash."""
    x = x.copy()
    x ^= x >> np.uint64(30)
    x *= np.uint64(0xBF58476D1CE4E5B9)
    x ^= x >> np.uint64(27)
    x *= np.uint64(0x94D049BB133111EB)
    x ^= x >> np.uint64(31)
    return x


def kmer_profile(seq, k=31, scaled=1):
    """Sorted unique canonical k-mers of seq (bytes). With scaled > 1, only k-mers whose hash falls in the
    lowest 1/scaled of the hash space are kept (FracMinHash), so the same k-mers are kept in every haplotype."""
    n = len(seq) - k + 1
    if n <= 0:
        return np.empty(0, dtype=np.uint64)
    codes = _LUT[np.frombuffer(seq, dtype=np.uint8)]
    bad = (codes == 4).astype(np.int32)
    c = np.minimum(codes, 3).astype(np.uint64)
    rc = (np.uint64(3) - c)
    fw = np.zeros(n, dtype=np.uint64)
    rv = np.zeros(n, dtype=np.uint64)
    two = np.uint64(2)
    for j in range(k):
        fw = (fw << two) | c[j:j + n]
        rv = rv | (rc[j:j + n] << np.uint64(2 * j))   # reverse complement of each window
    kmers = np.minimum(fw, rv)
    cs = np.concatenate(([0], np.cumsum(bad)))
    ok = (cs[k:k + n] - cs[:n]) == 0                    # windows without N
    kmers = kmers[ok]
    if scaled > 1:
        h = _mix64(kmers)
        kmers = h[h < np.uint64((2 ** 64 - 1) // scaled)]
    return np.unique(kmers)


def mash_distance(a, b, k):
    if len(a) == 0 and len(b) == 0:
        return 1.0, 0, 0.0
    shared = len(np.intersect1d(a, b, assume_unique=True))
    union = len(a) + len(b) - shared
    j = shared / union if union else 0.0
    if j <= 0:
        return 1.0, shared, 0.0
    return float(min(1.0, -np.log(2 * j / (1 + j)) / k)), shared, j


def complete_linkage(n, dist, max_dist):
    """Cluster labels (0..) for n items given a full distance matrix; every pair in a cluster <= max_dist."""
    if n == 1:
        return [0]
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    z = linkage(squareform(dist, checks=False), method='complete')
    lab = fcluster(z, t=max_dist, criterion='distance')
    # renumber by first appearance so cluster 0 contains the first haplotype
    remap, out = {}, []
    for x in lab:
        remap.setdefault(x, len(remap))
        out.append(remap[x])
    return out


#######################################################################################################
#                                      WORKER (one batch of ranges)
#######################################################################################################

def process_batch(args):
    batch, agc_bin, agc_file, k, exact_below, scaled, max_dist, check_md5 = args
    all_haps = {h: info for _, haps in batch for h, info in haps.items()}
    seqs = haplotype_sequences(all_haps, agc_bin, agc_file)
    md5_bad, n_checked = [], 0
    if check_md5:
        # PHG hapIDs are the MD5 of single-region haplotype sequences; for multi-region haplotypes (stitched
        # from several MAF blocks) the ID is not the MD5 of the joined regions, so only single-region ones are checked
        for h, s in seqs.items():
            if len(all_haps[h]['regions']) == 1:
                n_checked += 1
                if hashlib.md5(s).hexdigest() != h:
                    md5_bad.append(h)
    dist_rows, clus_rows = [], []
    for key, haps in batch:
        ids = sorted(haps)
        lens = [len(seqs[h]) for h in ids]
        sc = 1 if max(lens) < exact_below else scaled
        prof = [kmer_profile(seqs[h], k, sc) for h in ids]
        n = len(ids)
        d = np.zeros((n, n))
        for i in range(n):
            for j in range(i + 1, n):
                if lens[i] < k or lens[j] < k:          # too short for k-mers: identical or not
                    dij, sh, jac = (0.0 if seqs[ids[i]] == seqs[ids[j]] else 1.0), 0, 0.0
                else:
                    dij, sh, jac = mash_distance(prof[i], prof[j], k)
                d[i, j] = d[j, i] = dij
                dist_rows.append((key, ids[i], ids[j], lens[i], lens[j], len(prof[i]), len(prof[j]), sh, jac, dij,
                                  'exact' if sc == 1 else f'scaled{sc}'))
        lab = complete_linkage(n, d, max_dist)
        for c in set(lab):
            members = [i for i in range(n) if lab[i] == c]
            mx = max((d[a, b] for a in members for b in members), default=0.0)
            for i in members:
                clus_rows.append((key, ids[i], c, len(members), mx, lens[i]))
    return dist_rows, clus_rows, md5_bad, n_checked


#######################################################################################################
#                                      OUTPUT
#######################################################################################################

def range_str(key):
    return f"{key[0]}:{key[1]}-{key[2]}"


def write_outputs(out_dir, clus_rows, carriers, max_dist, k, verbose=False):
    clus_rows.sort(key=lambda r: (r[0], r[2], r[1]))
    path = os.path.join(out_dir, 'hap_clusters.tsv')
    with open(path, 'w') as o:
        o.write(f"# phgtools hapclusters: complete linkage, max_dist={max_dist}, k={k}\n")
        o.write("ref_range\thapID\tcluster_id\tn_haps_in_cluster\tmax_dist_in_cluster\thap_length\tcarriers\n")
        for key, hap, c, nmem, mx, ln in clus_rows:
            o.write(f"{range_str(key)}\t{hap}\t{range_str(key)}#{c}\t{nmem}\t{mx:.6f}\t{ln}\t"
                    f"{','.join(sorted(carriers.get(hap, ())))}\n")
    return path


def summarize(out_dir, clus_rows, dist_rows, max_dist, plots=True):
    import pandas as pd
    c = pd.DataFrame(clus_rows, columns=['key', 'hap', 'cluster', 'n', 'mx', 'len'])
    per = c.groupby('key').agg(haps=('hap', 'size'), clusters=('cluster', 'nunique'), maxlen=('len', 'max'))
    per['chr'] = [k[0] for k in per.index]
    per['start'] = [k[1] for k in per.index]
    per['size'] = pd.cut(per.maxlen, [-1, 5000, 20000, 100000, 10 ** 12], labels=['<5 kb', '5-20 kb', '20-100 kb', '>100 kb'])
    tab = per.groupby('size', observed=True).agg(ranges=('haps', 'size'), haplotypes=('haps', 'sum'),
                                                  clusters=('clusters', 'sum'))
    tab.loc['all'] = tab.sum()
    tab['haps_per_range'] = (tab.haplotypes / tab.ranges).round(2)
    tab['clusters_per_range'] = (tab.clusters / tab.ranges).round(2)
    tab['reduction_pct'] = (100 * (1 - tab.clusters / tab.haplotypes)).round(1)
    tab.to_csv(os.path.join(out_dir, 'hap_clusters_summary.tsv'), sep='\t')
    print(f"\nHaplotypes vs clusters (max_dist {max_dist}):")
    print(tab.to_string())
    if not plots:
        return
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    if dist_rows:
        d = pd.DataFrame([(r[0], r[9], max(r[3], r[4])) for r in dist_rows], columns=['key', 'dist', 'len'])
        # nearest other haplotype of each haplotype is what decides clustering; plot all pairwise distances
        d['size'] = pd.cut(d.len, [-1, 5000, 20000, 100000, 10 ** 12], labels=['<5 kb', '5-20 kb', '20-100 kb', '>100 kb'])
        fig, ax = plt.subplots(figsize=(8, 4.2))
        bins = np.logspace(-5, 0, 60)
        cols = ['#0067A5', '#008856', '#F38400', '#875692']
        for (lab, sub), col in zip(d.groupby('size', observed=True), cols):
            ax.hist(np.clip(sub.dist, 1e-5, 1), bins=bins, histtype='step', lw=1.8, color=col,
                    label=f'{lab} ({len(sub):,} pairs)')
        ax.axvline(max_dist, color='#333333', ls='--', lw=1)
        ax.text(max_dist, ax.get_ylim()[1] * 0.95, f' max-dist {max_dist}', fontsize=9, va='top')
        ax.set_xscale('log')
        ax.set_xlabel('k-mer distance between two haplotypes of a range (~ differences per base)')
        ax.set_ylabel('haplotype pairs')
        ax.set_title('Pairwise distances within reference ranges, by range size', loc='left', fontsize=11)
        ax.legend(frameon=False, fontsize=9)
        ax.spines[['top', 'right']].set_visible(False)
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, 'hap_distance_distribution.png'), dpi=150)
        plt.close(fig)
    for chrom, sub in per.groupby('chr'):
        sub = sub.sort_values('start')
        fig, ax = plt.subplots(figsize=(10, 3.6))
        x = sub.start / 1e6
        w = max(1, len(sub) // 100)
        ax.plot(x, sub.haps.rolling(w, center=True, min_periods=1).mean(), color='#848482', lw=1.2, drawstyle='steps-post',
                label=f'haplotypes per range (mean {sub.haps.mean():.1f})')
        ax.plot(x, sub.clusters.rolling(w, center=True, min_periods=1).mean(), color='#BE0032', lw=1.2, drawstyle='steps-post',
                label=f'clusters per range (mean {sub.clusters.mean():.1f})')
        ax.set_xlabel(f'{chrom} (Mb)')
        ax.set_ylabel(f'per range ({w}-range mean)' if w > 1 else 'per range')
        ax.set_ylim(0, None)
        ax.set_title(f'{chrom}: haplotypes vs near-identical clusters (max-dist {max_dist})', loc='left', fontsize=11)
        ax.legend(frameon=False, fontsize=9, loc='lower right')
        ax.spines[['top', 'right']].set_visible(False)
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, f'hap_clusters_{chrom}.png'), dpi=150)
        plt.close(fig)


def recluster_from_distances(dist_file, max_dist):
    """Re-cluster from a hap_distances.tsv.gz without touching AGC."""
    by_range = defaultdict(dict)
    lens = {}
    with gzip.open(dist_file, 'rt') as f:
        next(f)
        for line in f:
            p = line.rstrip('\n').split('\t')
            m = REGION_RE.match(p[0])
            key = (m.group(1), int(m.group(2)), int(m.group(3)))
            by_range[key][(p[1], p[2])] = float(p[9])
            lens[p[1]], lens[p[2]] = int(p[3]), int(p[4])
    return by_range, lens


#######################################################################################################
#                                          MAIN
#######################################################################################################

def main(args=None):
    if args is None:
        args = sys.argv[1:]
    p = argparse.ArgumentParser(
        description='Cluster near-identical haplotypes within each reference range (k-mer distance, complete '
                    'linkage). Sequences are read from the PHG AGC archive using the hVCF regions; no temporary '
                    'FASTA files are written.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='Example:\n  phgtools hapclusters --hvcf-folder vcf_dbs/hvcf_files --agc-file vcf_dbs/assemblies.agc '
               '-o hapclusters/ --threads 8\n'
               '  phgtools hapclusters --hvcf-folder vcf_dbs/hvcf_files --from-distances hapclusters/hap_distances.tsv.gz '
               '--max-dist 0.002 -o hapclusters_0.002/')
    p.add_argument('--hvcf-folder', required=True, help='Folder with the pangenome h.vcf(.gz) files')
    p.add_argument('--agc-file', help='PHG AGC archive (e.g. vcf_dbs/assemblies.agc); required unless --from-distances')
    p.add_argument('-o', '--output-dir', required=True, help='Output folder')
    p.add_argument('--samples-list', help='Optional haplopainting samples list: only Reference/Pangenome genotypes are used')
    p.add_argument('-c', '--chromosome', nargs='+', default=None, help='Only these reference chromosomes')
    p.add_argument('-k', '--kmer', type=int, default=31, help='k-mer length (<= 31; default 31)')
    p.add_argument('--max-dist', type=float, default=0.001,
                   help='Complete-linkage threshold on the k-mer (Mash) distance, ~ differences per base (default 0.001 = 1/kb)')
    p.add_argument('--exact-below', type=int, default=20000,
                   help='Use every k-mer in ranges whose longest haplotype is shorter than this (default 20000 bp)')
    p.add_argument('--scaled', type=int, default=10, help='FracMinHash: keep 1/scaled of the k-mers in longer ranges (default 10)')
    p.add_argument('--threads', type=int, default=4, help='Parallel workers (default 4)')
    p.add_argument('--batch-size', type=int, default=50, help='Reference ranges per AGC call / worker task (default 50)')
    p.add_argument('--agc-bin', default='agc', help='agc executable (default: agc in PATH)')
    p.add_argument('--no-md5-check', action='store_true', help='Skip checking that each sequence MD5 equals its hapID')
    p.add_argument('--from-distances', help='Re-cluster from an existing hap_distances.tsv.gz (no AGC access)')
    p.add_argument('--no-plots', action='store_true', help='Do not write plots')
    p.add_argument('-v', '--verbose', action='store_true')
    a = p.parse_args(args)

    if not 1 <= a.kmer <= 31:
        p.error('--kmer must be between 1 and 31')
    if not a.from_distances and not a.agc_file:
        p.error('--agc-file is required unless --from-distances is given')
    os.makedirs(a.output_dir, exist_ok=True)
    t0 = time.time()
    genotypes = read_samples_list(a.samples_list) if a.samples_list else None
    chroms = set(a.chromosome) if a.chromosome else None
    ranges, carriers = parse_hvcfs(a.hvcf_folder, genotypes, chroms, verbose=a.verbose)
    keys = sorted(ranges)
    n_haps = sum(len(v) for v in ranges.values())
    print(f"{len(keys):,} reference ranges, {n_haps:,} distinct haplotypes from {a.hvcf_folder}")

    clus_rows, dist_rows = [], []
    if a.from_distances:
        by_range, lens = recluster_from_distances(a.from_distances, a.max_dist)
        for key in keys:
            ids = sorted(ranges[key])
            idx = {h: i for i, h in enumerate(ids)}
            d = np.zeros((len(ids), len(ids)))
            for h in ids:
                if h not in lens:   # alone in its range (no pairs): length from the hVCF regions
                    lens[h] = sum(abs(b - a) + 1 for _, a, b in ranges[key][h]['regions'])
            for (h1, h2), v in by_range.get(key, {}).items():
                if h1 in idx and h2 in idx:
                    d[idx[h1], idx[h2]] = d[idx[h2], idx[h1]] = v
            lab = complete_linkage(len(ids), d, a.max_dist)
            for c in set(lab):
                mem = [i for i in range(len(ids)) if lab[i] == c]
                mx = max((d[x, y] for x in mem for y in mem), default=0.0)
                for i in mem:
                    clus_rows.append((key, ids[i], c, len(mem), mx, lens.get(ids[i], 0)))
        print(f"Re-clustered from {a.from_distances}")
    else:
        import shutil
        if not (shutil.which(a.agc_bin) or os.path.exists(a.agc_bin)):
            p.error(f"agc executable not found: {a.agc_bin} (use --agc-bin or activate the PHG environment)")
        batches = [[(key, ranges[key]) for key in keys[i:i + a.batch_size]] for i in range(0, len(keys), a.batch_size)]
        jobs = [(b, a.agc_bin, a.agc_file, a.kmer, a.exact_below, a.scaled, a.max_dist, not a.no_md5_check)
                for b in batches]
        md5_bad, n_checked = [], 0
        done = 0
        with ProcessPoolExecutor(max_workers=a.threads) as ex:
            for dr, cr, bad, nc in ex.map(process_batch, jobs):
                n_checked += nc
                dist_rows.extend(dr)
                clus_rows.extend(cr)
                md5_bad.extend(bad)
                done += 1
                if a.verbose and (done % 20 == 0 or done == len(jobs)):
                    print(f"  {done}/{len(jobs)} batches ({time.time() - t0:.0f} s)")
        if not a.no_md5_check:
            if md5_bad:
                print(f"WARNING: {len(md5_bad):,} of {n_checked:,} single-region haplotypes have an AGC sequence "
                      f"whose MD5 differs from the hapID (first: {md5_bad[:3]})")
            else:
                print(f"MD5 check: all {n_checked:,} single-region haplotypes match their hapID "
                      f"({n_haps - n_checked:,} multi-region haplotypes cannot be checked this way)")
        dpath = os.path.join(a.output_dir, 'hap_distances.tsv.gz')
        with gzip.open(dpath, 'wt') as o:
            o.write("ref_range\thapA\thapB\tlen_a\tlen_b\tkmers_a\tkmers_b\tshared_kmers\tjaccard\tdist\tmode\n")
            for key, h1, h2, l1, l2, k1, k2, sh, jac, dist, mode in sorted(dist_rows, key=lambda r: r[0]):
                o.write(f"{range_str(key)}\t{h1}\t{h2}\t{l1}\t{l2}\t{k1}\t{k2}\t{sh}\t{jac:.9g}\t{dist:.9g}\t{mode}\n")

    path = write_outputs(a.output_dir, clus_rows, carriers, a.max_dist, a.kmer)
    summarize(a.output_dir, clus_rows, dist_rows, a.max_dist, plots=not a.no_plots)
    print(f"\nClusters written to: {path}  ({time.time() - t0:.0f} s)")


if __name__ == '__main__':
    main()
