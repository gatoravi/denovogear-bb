/* sam2bam: convert a (coordinate-sorted, @SQ-headed) SAM file to BAM and
 * build its .bai index, using the vendored utils/ library. Used to create the
 * BAM input for the `phaser` regression test.
 *
 * Usage: sam2bam in.sam out.bam */
#include <stdio.h>
#include <stdlib.h>
#include "sam.h"

int main(int argc, char *argv[])
{
    samfile_t *in, *out;
    bam1_t *b;
    if (argc != 3) {
        fprintf(stderr, "Usage: %s in.sam out.bam\n", argv[0]);
        return 2;
    }
    in = samopen(argv[1], "r", 0);
    if (in == 0 || in->header == 0) { fprintf(stderr, "sam2bam: cannot read %s\n", argv[1]); return 1; }
    out = samopen(argv[2], "wb", in->header);
    if (out == 0) { fprintf(stderr, "sam2bam: cannot write %s\n", argv[2]); return 1; }
    b = bam_init1();
    while (samread(in, b) >= 0) samwrite(out, b);
    bam_destroy1(b);
    samclose(in);
    samclose(out);
    return bam_index_build(argv[2]) == 0 ? 0 : 1;
}
