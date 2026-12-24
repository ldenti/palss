import sys
import pysam


def get_reps(sequence, motif, from_start=True):
    l = len(motif)
    p = 0
    rl = 0
    while p < len(sequence) - l + 1:
        if sequence[p : p + l] == motif:
            rl += 1
            p += l
        else:
            break
    return rl


def get_run_length(seq, from_start=True):
    if not from_start:
        seq = seq[::-1]
    c = seq[0]
    run_len = 1
    while run_len < len(seq) and seq[run_len] == c:
        run_len += 1
    return run_len


def main():
    """
    This will take a list of reads and a BAM file and print out the motif and the number of repeats after the motif for each read in the list.
    """
    bam_fn = sys.argv[1]
    txt_fn = sys.argv[2]

    reads = []
    for line in open(txt_fn):
        if line.startswith("R"):
            reads.append(line.split(" ")[1])

    for aln in pysam.AlignmentFile(bam_fn, "rb"):
        if aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
            continue
        if aln.query_name not in reads:
            continue

        apairs = aln.get_aligned_pairs(with_seq=True, with_cigar=True)

        n = 0
        i = 0
        while i < len(apairs):
            # for i, ap in enumerate(apairs):
            ap = apairs[i]
            if ap[3] == 7 or ap[3] == 4:
                # skip over matches and clips (7:=, 4:S)
                i += 1
                continue

            op = ap[3]
            op_start = i
            while apairs[i][3] == op:
                i += 1
            op_end = i

            motif = ""
            if op == 2:
                motif = "".join([apairs[j][2] for j in range(op_start, op_end)])
            else:
                motif = aln.query_sequence[apairs[op_start][0] : apairs[op_end][0]]
            # print(op_start, apairs[op_start], op_end, apairs[op_end], motif)

            motif_length = len(motif)
            if motif_length > 3:
                print(f"Skipping apairs[{j}] for read {aln.query_name} because there are None values in the sequence after the motif", file=sys.stderr)
                continue

            # before = ""
            # for j in range(op_start - 10, op_start):
            #     before.append(apairs[j][2])

            if any([apairs[j][2] is None for j in range(op_end, min(op_end + motif_length * 10, len(apairs)))]):
                print(f"Skipping apairs[{j}] for read {aln.query_name} because there are None values in the sequence after the motif", file=sys.stderr)
                continue
            after = ""
            for j in range(op_end, min(op_end + motif_length * 10, len(apairs))):
                if j >= len(apairs):
                    break
                assert apairs[j][2] != None, f"apairs[j][2] is None for j={j}. Read: {aln.query_name}, CIGAR: {aln.cigarstring}, Reference: {aln.reference_name}:{aln.reference_start}-{aln.reference_end}"
                after += apairs[j][2]

            # run_before = get_run_length(before, False)

            reps_after = get_reps(after, motif, True)

            print(
                aln.query_name,
                f"{aln.reference_name}:{aln.reference_start}-{aln.reference_end}",
                aln.cigarstring,
                n,
                #     f"{before[-1]}:{run_before}",
                f"{after[0]}:{reps_after}",
                motif_length,
                len(after),
                reps_after * motif_length / len(after),
                motif,
                after,
            )
            n += 1


if __name__ == "__main__":
    main()
