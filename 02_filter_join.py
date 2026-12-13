"""Step 2: truncate, quality-filter and concatenate oriented read pairs.

The amplicon (~420 bp between primers) is longer than two 150-nt reads can cover, so pairs do not
overlap and cannot be merged. Each pair is truncated to fixed lengths (F: 100 nt, R: 93 nt),
filtered by expected errors (EE <= 1 per read, no Ns) and concatenated as F + reverse-complement(R)
(same idea as DADA2 justConcatenate, without the N spacer). Result: one 193-nt "pseudo-merged" tag
per pair, in forward orientation, written to a pooled FASTA with ;sample=<name> labels for vsearch.

Usage: python 02_filter_join.py <work_dir>
"""
import gzip, sys, os, glob, csv
from multiprocessing import Pool

TRUNC_F, TRUNC_R, MAXEE = 100, 93, 1.0   # fixed read lengths after primer removal; max expected errors per read
COMP = str.maketrans("ACGTN", "TGCAN")
# FASTQ quality character -> probability that the base is wrong (Phred+33: Q = ord(char) - 33, P = 10^(-Q/10)).
# The expected number of errors in a read is the sum of these probabilities over its bases.
PERR = {chr(q + 33): 10 ** (-q / 10) for q in range(0, 60)}


def fq(path):
    """Yield (sequence, quality) records from a gzipped FASTQ file."""
    with gzip.open(path, "rt") as h:
        while True:
            if not h.readline():
                return
            s = h.readline().rstrip(); h.readline(); q = h.readline().rstrip()
            yield s, q


def process(args):
    """Filter one sample: both orientation sets (A = forward primer on R1, B = forward primer on R2)."""
    work, s = args
    name = s.split("_", 1)[1]                      # 914_micr_9.1 -> micr_9.1
    n_in = n_short = n_ee = n_ok = 0
    with open(f"{work}/joined/{name}.fa", "w") as out:
        for o in "AB":
            for (fs, fqual), (rs, rqual) in zip(fq(f"{work}/trim/{s}_{o}.F.fq.gz"),
                                                fq(f"{work}/trim/{s}_{o}.R.fq.gz")):
                n_in += 1
                if len(fs) < TRUNC_F or len(rs) < TRUNC_R:      # too short to truncate to a fixed length
                    n_short += 1; continue
                fs, rs = fs[:TRUNC_F], rs[:TRUNC_R]
                if ("N" in fs or "N" in rs
                        or sum(PERR[c] for c in fqual[:TRUNC_F]) > MAXEE
                        or sum(PERR[c] for c in rqual[:TRUNC_R]) > MAXEE):
                    n_ee += 1; continue
                n_ok += 1
                # forward read + reverse-complemented reverse read = one tag in forward orientation;
                # ';sample=' tells vsearch which sample the read came from when building the table
                out.write(f">{name}.{n_ok};sample={name};\n{fs}{rs.translate(COMP)[::-1]}\n")
    return dict(sample=name, pairs_with_both_primers=n_in, too_short=n_short,
                failed_quality=n_ee, passed=n_ok)


if __name__ == "__main__":
    work = sys.argv[1]
    os.makedirs(f"{work}/joined", exist_ok=True)
    samples = sorted({os.path.basename(p).rsplit("_", 1)[0] for p in glob.glob(f"{work}/trim/*_A.F.fq.gz")})
    with Pool(min(8, len(samples))) as pool:
        stats = pool.map(process, [(work, s) for s in samples])
    for st in stats:
        print(st)
    with open(f"{work}/all_joined.fa", "w") as out:
        for st in stats:
            with open(f"{work}/joined/{st['sample']}.fa") as h:
                out.write(h.read())
    with open(f"{work}/filter_stats.tsv", "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(stats[0]), delimiter="\t"); w.writeheader(); w.writerows(stats)
