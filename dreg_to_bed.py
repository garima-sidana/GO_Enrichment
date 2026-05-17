import re
import sys
from collections import defaultdict


def build_slop_lookup(slop_bed_path: str) -> dict:
    
    window_lookup = defaultdict(list)
    with open(slop_bed_path) as bed_file:
        for line in bed_file:
            chrom, start, end, name, score, strand = line.rstrip("\n").split("\t")
            key = f"{start}-{end}-{strand}"
            window_lookup[key].append((chrom, start, end, name, strand))
    return window_lookup


def dreg_to_bed(dreg_path: str, slop_bed_path: str, out_bed_path: str) -> None:
    
    sequence_header_re = re.compile(r"^# Sequence:\s*(\d+)-(\d+)\(([+-])\)")

    window_lookup = build_slop_lookup(slop_bed_path)

    hits_written = 0
    with open(dreg_path) as dreg_in, open(out_bed_path, "w") as bed_out:
        for line in dreg_in:
            match = sequence_header_re.match(line)
            if not match:
                continue

            start, end, strand = match.groups()
            key = f"{start}-{end}-{strand}"

            for chrom, w_start, w_end, name, w_strand in window_lookup.get(key, []):
                bed_out.write(
                    f"{chrom}\t{w_start}\t{w_end}\t{name}\t.\t{w_strand}\n"
                )
                hits_written += 1

    print(f"NRF1-hit windows written → {out_bed_path}  ({hits_written} entries)")


if __name__ == "__main__":
    dreg_file   = sys.argv[1] if len(sys.argv) > 1 else "nrf1_hits.dreg"
    slop_bed    = sys.argv[2] if len(sys.argv) > 2 else "promoter_windows.bed"
    output_bed  = sys.argv[3] if len(sys.argv) > 3 else "nrf1_dreg_hits.bed"
    dreg_to_bed(dreg_file, slop_bed, output_bed)
