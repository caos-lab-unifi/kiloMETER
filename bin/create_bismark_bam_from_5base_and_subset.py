#!/usr/bin/env python3
import argparse, os, random, tempfile, pysam

REQUIRED_TAGS = {"XM", "XR", "XG"}

def has_tags(r):
    return REQUIRED_TAGS.issubset(dict(r.get_tags()).keys())

def usable(r):
    return (
        not r.is_unmapped
        and not r.mate_is_unmapped
        and not r.is_secondary
        and not r.is_supplementary
        and r.is_paired
        and has_tags(r)
    )

def flush_group(reads, out, subsample_rate, rng):
    r1 = [r for r in reads if usable(r) and r.is_read1]
    r2 = [r for r in reads if usable(r) and r.is_read2]

    if len(r1) != 1 or len(r2) != 1:
        return 0

    a, b = r1[0], r2[0]

    if a.query_name != b.query_name:
        return 0

    if a.reference_id != b.next_reference_id:
        return 0
    if b.reference_id != a.next_reference_id:
        return 0

    # Subsampling per coppia: una sola decisione per query_name
    if subsample_rate is not None and rng.random() >= subsample_rate:
        return 0

    out.write(a)
    out.write(b)
    return 1

def main():
    ap = argparse.ArgumentParser(
        description="Filter 5base BAM to Bismark-compatible name-sorted paired BAM."
    )
    ap.add_argument("input_bam")
    ap.add_argument("output_bam")
    ap.add_argument("--already-namesorted", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument(
        "--subsample",
        type=float,
        default=None,
        metavar="RATE",
        help=(
            "Fraction of read pairs to keep (0 < RATE <= 1). "
            "Sampling is done per pair, so R1 and R2 are always kept together. "
            "Example: --subsample 0.01 keeps ~1%% of pairs."
        ),
    )
    ap.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reproducibility (default: 42).",
    )
    args = ap.parse_args()

    if args.subsample is not None and not (0 < args.subsample <= 1):
        ap.error("--subsample must be a float in (0, 1]")

    rng = random.Random(args.seed)

    with tempfile.TemporaryDirectory() as tmp:
        if args.already_namesorted:
            ns_bam = args.input_bam
        else:
            ns_bam = os.path.join(tmp, "namesorted.bam")
            pysam.samtools.sort(
                "-n",
                "-@", str(args.threads),
                "-o", ns_bam,
                args.input_bam,
                catch_stdout=False,
            )

        kept_pairs = 0
        total_groups = 0

        with pysam.AlignmentFile(ns_bam, "rb") as inp:
            header = inp.header.to_dict()
            header.setdefault("HD", {})
            header["HD"]["SO"] = "queryname"

            with pysam.AlignmentFile(args.output_bam, "wb", header=header) as out:
                current_qname = None
                group = []

                for read in inp:
                    if current_qname is None:
                        current_qname = read.query_name

                    if read.query_name != current_qname:
                        total_groups += 1
                        kept_pairs += flush_group(
                            group, out, args.subsample, rng
                        )
                        group = []
                        current_qname = read.query_name

                    group.append(read)

                if group:
                    total_groups += 1
                    kept_pairs += flush_group(group, out, args.subsample, rng)

    subsample_msg = (
        f" (subsampled at {args.subsample:.4f}, seed={args.seed})"
        if args.subsample is not None
        else ""
    )
    print(f"Groups seen:   {total_groups}{subsample_msg}")
    print(f"Pairs kept:    {kept_pairs}")
    print(f"Reads written: {kept_pairs * 2}")

if __name__ == "__main__":
    main()
