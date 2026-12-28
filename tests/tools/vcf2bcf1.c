/* vcf2bcf1: convert a text VCF to the BCF1 format (samtools/bcftools 0.1.x)
 * that `denovogear-bb dnm` reads, using the vendored utils/ library.
 * Equivalent to `bcftools-0.1.x view -b -S -D contigs.txt in.vcf > out.bcf`.
 *
 * Usage: vcf2bcf1 in.vcf contigs.txt out.bcf
 *   contigs.txt: one contig name per line (first column), in BCF order. */
#include <stdio.h>
#include <stdlib.h>
#include "bcf.h"

int main(int argc, char *argv[])
{
    bcf_t *in, *out;
    bcf_hdr_t *h;
    bcf1_t *b;
    int n = 0;
    if (argc != 4) {
        fprintf(stderr, "Usage: %s in.vcf contigs.txt out.bcf\n", argv[0]);
        return 2;
    }
    in = vcf_open(argv[1], "r");
    if (in == 0 || (h = vcf_hdr_read(in)) == 0) {
        fprintf(stderr, "vcf2bcf1: cannot read VCF header from %s\n", argv[1]);
        return 1;
    }
    vcf_dictread(in, h, argv[2]);
    out = vcf_open(argv[3], "wb");
    if (out == 0) { fprintf(stderr, "vcf2bcf1: cannot write %s\n", argv[3]); return 1; }
    vcf_hdr_write(out, h);
    b = calloc(1, sizeof(bcf1_t));
    while (vcf_read(in, h, b) > 0) { vcf_write(out, h, b); ++n; }
    bcf_destroy(b);
    bcf_hdr_destroy(h);
    vcf_close(in);
    vcf_close(out);
    if (n == 0) { fprintf(stderr, "vcf2bcf1: no records read\n"); return 1; }
    return 0;
}
