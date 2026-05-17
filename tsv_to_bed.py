import gzip
import sys

CANONICAL_CHROMS = (
    {str(i) for i in range(1, 23)}   # 1–22
    | {"X", "Y", "MT"}
)


def strand_symbol(ensembl_strand: str) -> str:
    #Converting Ensembl strand encoding (1/-1) to BED symbol (+/-)
    return "+" if ensembl_strand == "1" else "-"


def annotation_tsv_to_bed(tsv_gz_path: str, bed_out_path: str) -> None:
    with gzip.open(tsv_gz_path, "rt") as tsv_in, \
         open(bed_out_path, "w") as bed_out:

        header_cols = tsv_in.readline().strip().split("\t")
        col = {name: idx for idx, name in enumerate(header_cols)}

        for raw_line in tsv_in:
            fields = raw_line.strip().split("\t")

            chrom       = fields[col["chromosome_name"]]
            tss         = fields[col["transcription_start_site"]]
            gene_name   = fields[col["external_gene_name"]]
            strand_raw  = fields[col["strand"]]

            if chrom not in CANONICAL_CHROMS:
                continue

            tss_start = int(tss)
            tss_end   = tss_start + 1          
            chrom_tag = f"chr{chrom}"
            name_field = f"{chrom_tag}@{tss_start}-{tss_end}|{gene_name}"
            strand     = strand_symbol(strand_raw)

            bed_out.write(
                f"{chrom_tag}\t{tss_start}\t{tss_end}\t"
                f"{name_field}\t.\t{strand}\n"
            )


if __name__ == "__main__":
    tsv_gz  = sys.argv[1] if len(sys.argv) > 1 else "human_gene_annotation.tsv.gz"
    bed_out = sys.argv[2] if len(sys.argv) > 2 else "tss_sites.bed"
    annotation_tsv_to_bed(tsv_gz, bed_out)
    print(f"BED file written → {bed_out}")
