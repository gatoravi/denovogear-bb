/* Fallback for bam_mpileup(), used when SAMTOOLS_MOD_LIB is not set.
 *
 * bb_paired originally linked a locally modified samtools-0.1.18
 * (samtools-0.1.18-denovogearbb-mod/libbam.a) whose bam_mpileup() wrote
 * per-site base counts to a file. That library is not part of this repo.
 * Without it, run bb_paired with "--skip_mpileup true" and provide
 * normal_mp_op.txt / tumor_mp_op.txt in the working directory. */
#include <stdio.h>
#include <stdlib.h>

char *bam_mpileup(int argc, char *argv[], int rd_cutoff, const char *mpileup_op_f)
{
    (void)argc; (void)argv; (void)rd_cutoff;
    fprintf(stderr, "\nbam_mpileup: built without the modified samtools library "
            "(SAMTOOLS_MOD_LIB); cannot write %s.\n"
            "Re-run with --skip_mpileup true and precomputed mpileup files, "
            "or rebuild with -DSAMTOOLS_MOD_LIB=/path/to/libbam.a.\n",
            mpileup_op_f);
    exit(EXIT_FAILURE);
    return NULL;
}
