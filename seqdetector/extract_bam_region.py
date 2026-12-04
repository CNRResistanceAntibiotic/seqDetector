#!/usr/bin/env python3

import sys
import pysam


REF_OPS = {0, 2, 3, 7, 8}   # M D N = X
QUERY_OPS = {0, 1, 4, 7, 8}  # M I S = X


def add_cigar(cigar, op, length):
    if length <= 0:
        return

    if cigar and cigar[-1][0] == op:
        cigar[-1] = (op, cigar[-1][1] + length)
    else:
        cigar.append((op, length))


def clip_read(read, region_start, region_end):
    """
    region_start/end : 0-based, end-exclusive.

    Retourne un read reconstruit sur la nouvelle référence,
    ou None si le read ne contient aucun nucléotide dans la région.
    """

    if read.is_unmapped:
        return None

    if read.cigartuples is None:
        return None

    seq = read.query_sequence
    qual = read.query_qualities

    if seq is None:
        return None

    old_ref_pos = read.reference_start
    old_query_pos = 0

    new_cigar = []
    kept_query_indices = []

    for op, length in read.cigartuples:

        # ---------------------------------------------------------
        # M / = / X
        # ---------------------------------------------------------
        if op in (0, 7, 8):

            op_ref_start = old_ref_pos
            op_ref_end = old_ref_pos + length

            overlap_start = max(op_ref_start, region_start)
            overlap_end = min(op_ref_end, region_end)

            if overlap_start < overlap_end:

                left = overlap_start - op_ref_start
                right = overlap_end - op_ref_start

                q_start = old_query_pos + left
                q_end = old_query_pos + right

                kept_query_indices.extend(range(q_start, q_end))

                add_cigar(
                    new_cigar,
                    op,
                    overlap_end - overlap_start
                )

            old_ref_pos += length
            old_query_pos += length

        # ---------------------------------------------------------
        # Insertion
        # ---------------------------------------------------------
        elif op == 1:

            # Une insertion est rattachée à la position de référence
            # courante.
            if region_start <= old_ref_pos < region_end:

                kept_query_indices.extend(
                    range(old_query_pos, old_query_pos + length)
                )

                add_cigar(new_cigar, op, length)

            old_query_pos += length

        # ---------------------------------------------------------
        # Deletion / skipped region
        # ---------------------------------------------------------
        elif op in (2, 3):

            op_ref_start = old_ref_pos
            op_ref_end = old_ref_pos + length

            overlap_start = max(op_ref_start, region_start)
            overlap_end = min(op_ref_end, region_end)

            if overlap_start < overlap_end:
                add_cigar(
                    new_cigar,
                    op,
                    overlap_end - overlap_start
                )

            old_ref_pos += length

        # ---------------------------------------------------------
        # Soft clip
        # ---------------------------------------------------------
        elif op == 4:
            # On ne conserve pas les soft clips originaux.
            old_query_pos += length

        # ---------------------------------------------------------
        # Hard clip
        # ---------------------------------------------------------
        elif op == 5:
            pass

        # ---------------------------------------------------------
        # Padding
        # ---------------------------------------------------------
        elif op == 6:
            pass

    if not kept_query_indices:
        return None

    # -------------------------------------------------------------
    # Supprimer les D/N en début et fin de CIGAR
    # -------------------------------------------------------------

    while new_cigar and new_cigar[0][0] in (2, 3):
        new_cigar.pop(0)

    while new_cigar and new_cigar[-1][0] in (2, 3):
        new_cigar.pop()

    if not new_cigar:
        return None

    # -------------------------------------------------------------
    # Nouvelle séquence
    # -------------------------------------------------------------

    new_seq = ''.join(seq[i] for i in kept_query_indices)

    if qual is not None:
        new_qual = [qual[i] for i in kept_query_indices]
    else:
        new_qual = None

    # -------------------------------------------------------------
    # Nouvelle position
    # -------------------------------------------------------------

    # On détermine la première position de référence réellement
    # consommée par le nouvel alignement.
    ref_offset = 0

    for op, length in new_cigar:
        if op in REF_OPS:
            break

    # Position originale correspondant au début du nouvel alignement
    first_ref = None

    old_ref = read.reference_start
    old_q = 0

    for op, length in read.cigartuples:

        if op in (0, 7, 8):

            for i in range(length):

                qidx = old_q + i

                if qidx in kept_query_indices:
                    first_ref = old_ref + i
                    break

            if first_ref is not None:
                break

            old_ref += length
            old_q += length

        elif op == 1:
            old_q += length

        elif op in (2, 3):
            old_ref += length

        elif op == 4:
            old_q += length

    if first_ref is None:
        return None

    new_start = first_ref - region_start

    # -------------------------------------------------------------
    # Reconstruction du read
    # -------------------------------------------------------------

    new_read = pysam.AlignedSegment.fromstring(
        read.to_string(),
        read.header
    )

    new_read.reference_id = 0
    new_read.reference_start = new_start

    new_read.cigartuples = new_cigar
    new_read.query_sequence = new_seq

    if new_qual is not None:
        new_read.query_qualities = new_qual

    # Le mate pointe encore vers le génome original :
    # on supprime cette information.
    new_read.next_reference_id = -1
    new_read.next_reference_start = -1
    new_read.template_length = 0

    # Ces tags dépendent de l'alignement original.
    for tag in ("NM", "MD", "SA"):
        try:
            new_read.set_tag(tag, None)
        except KeyError:
            pass

    return new_read


def extract_region(
    input_bam,
    output_bam,
    contig,
    start,
    end):

    # samtools : coordonnées 1-based inclusives
    region_start = start - 1
    region_end = end

    region_length = region_end - region_start

    region_name = f"{contig}_{start}_{end}"

    with pysam.AlignmentFile(input_bam, "rb") as bam:

        header = {
            "HD": {
                "VN": "1.6",
                "SO": "coordinate"
            },
            "SQ": [
                {
                    "SN": region_name,
                    "LN": region_length
                }
            ]
        }

        # Conserver les RG si présents
        if bam.header.get("RG"):
            header["RG"] = bam.header["RG"]

        # Vérification de l'existence du contig dans le BAM
        if contig not in bam.references:
            raise ValueError(f"Contig '{contig}' absent du BAM.")

        # Récupération de la longueur du contig
        contig_length = bam.get_reference_length(contig)

        # Vérification des coordonnées
        if start < 1:
            raise ValueError(f"Position start invalide : {start} (minimum 1) !!!")

        if end < start:
            raise ValueError(f"Position end ({end}) inférieure à start ({start})  !!!")

        if end > contig_length:
            raise ValueError(
                f"Position end ({end}) hors limites du contig '{contig}' "
                f"(longueur : {contig_length}) !!!"
            )

        with pysam.AlignmentFile(output_bam, "wb",  header=header) as out:

            for read in bam.fetch(contig,region_start,region_end):

                new_read = clip_read(
                    read,
                    region_start,
                    region_end
                )

                if new_read is None:
                    continue

                # Vérification importante avant écriture
                if new_read.reference_start < 0:
                    continue

                if new_read.reference_end > region_length:
                    continue

                out.write(new_read)


if __name__ == "__main__":

    if len(sys.argv) != 6:
        print(
            "Usage: extract_bam_region.py "
            "input.bam output.bam contig start end"
        )
        sys.exit(1)

    extract_region(
        sys.argv[1],
        sys.argv[2],
        sys.argv[3],
        int(sys.argv[4]),
        int(sys.argv[5])
    )