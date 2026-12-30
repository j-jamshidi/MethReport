"""Simulated phased modBAM whose per-CpG counts are known exactly.

No sequencing data are used. Reads come from a random reference, on both strands, and
carry 5mC and 5hmC calls in MM/ML tags.
"""

import random
from array import array

import pysam

_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_SIZE = 6000


def write_modbam(directory, chroms, n_reads=60, seed=1, mode="?", untagged_first=0, combined=False):
    """Return (bam, fasta, truth), truth being {(chrom, haplotype, position): [n, n_5mC]}.

    HP1 is mostly methylated and HP2 mostly not; a third of the reads carry no HP tag.
    combined writes both modifications under one C+mh header.
    """
    rnd = random.Random(seed)
    reference = {}
    for chrom in chroms:
        bases = [rnd.choice("ACGT") for _ in range(_SIZE)]
        for i in range(50, _SIZE - 50, 40):
            bases[i:i + 2] = "CG"
        reference[chrom] = "".join(bases)
    fasta = directory / "ref.fa"
    fasta.write_text("".join(f">{c}\n{s}\n" for c, s in reference.items()))
    pysam.faidx(str(fasta))

    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": c, "LN": _SIZE} for c in chroms]})
    truth, reads = {}, []

    def add(chrom, start, end, reverse, hp):
        stored = reference[chrom][start:end]
        sequenced = stored.translate(_COMPLEMENT)[::-1] if reverse else stored
        deltas, m, h, skipped = [], [], [], 0
        for i, base in enumerate(sequenced):
            if base != "C":
                continue
            if sequenced[i + 1:i + 2] != "G":
                skipped += 1
                continue
            call = rnd.choices("mhc", {1: (85, 10, 5), 2: (4, 1, 95)}.get(hp, (45, 5, 50)))[0]
            position = end - 2 - i if reverse else start + i
            for key in ("unphased", f"hp{hp}")[:2 if hp else 1]:
                count = truth.setdefault((chrom, key, position), [0, 0])
                count[0] += 1
                count[1] += call == "m"
            if mode == "." and call == "c":     # left out: implied unmodified
                skipped += 1
                continue
            deltas.append(skipped)
            skipped = 0
            m.append(250 if call == "m" else 3)
            h.append(250 if call == "h" else 3)
        read = pysam.AlignedSegment(header)
        read.query_name = f"read{len(reads)}"
        read.query_sequence = stored
        read.query_qualities = pysam.qualitystring_to_array("I" * len(stored))
        read.flag = 16 if reverse else 0
        read.reference_id, read.reference_start = chroms.index(chrom), start
        read.mapping_quality, read.cigarstring = 60, f"{len(stored)}M"
        listed = "".join(f",{d}" for d in deltas)
        if combined:
            read.set_tag("MM", f"C+mh{mode}{listed};")
            read.set_tag("ML", array("B", [p for pair in zip(m, h) for p in pair]))
        else:
            read.set_tag("MM", f"C+h{mode}{listed};C+m{mode}{listed};")
            read.set_tag("ML", array("B", h + m))
        read.set_tag("MN", len(stored))
        if hp:
            read.set_tag("HP", hp)
        reads.append(read)

    for k in range(untagged_first):
        add(chroms[0], k % 5, 200, bool(k % 2), 0)
    for chrom in chroms:
        for k in range(n_reads):
            add(chrom, 300 + rnd.randrange(200), _SIZE - 300 - rnd.randrange(200),
                bool(k % 2), (k // 2) % 3)

    bam = directory / "simulated.bam"
    reads.sort(key=lambda r: (r.reference_id, r.reference_start))
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for read in reads:
            out.write(read)
    pysam.index(str(bam))
    return bam, fasta, truth
