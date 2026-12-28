#!/usr/bin/env bash
# Golden-output regression test for denovogear-bb.
#
# Usage: run_case.sh <denovogear-bb> <vcf2bcf1> <sam2bam> <case>
#
# Runs one case in a fresh scratch directory (inputs referenced by relative
# paths, so output headers do not depend on where the build lives), then
# compares stdout, stderr, exit status and the output VCF byte-for-byte with
# tests/expected/<case>.*. Set DNG_UPDATE_GOLDEN=1 to (re)write the expected
# files instead of comparing; only do that for an intended output change.
set -euo pipefail

dng=$(realpath "$1"); vcf2bcf1=$(realpath "$2"); sam2bam=$(realpath "$3"); case_name=$4
here=$(cd "$(dirname "$0")" && pwd)
data=$here/data
expected=$here/expected

work=$(mktemp -d "${TMPDIR:-/tmp}/dngbb-test.XXXXXX")
trap 'rm -rf "$work"' EXIT
cp "$data"/* "$work"/
cd "$work"
"$vcf2bcf1" calls.vcf contigs.txt calls.bcf
cat trio.ped pair.ped > both.ped

case $case_name in
  dnm_auto_trio)  args=(dnm auto --bcf calls.bcf --ped trio.ped --output_vcf out.vcf) ;;
  dnm_XS_trio)    args=(dnm XS   --bcf calls.bcf --ped trio.ped --output_vcf out.vcf) ;;
  dnm_XD_trio)    args=(dnm XD   --bcf calls.bcf --ped trio.ped --output_vcf out.vcf) ;;
  dnm_auto_pair)  args=(dnm auto --bcf calls.bcf --ped pair.ped --output_vcf out.vcf) ;;
  dnm_auto_both_params)
    args=(dnm auto --bcf calls.bcf --ped both.ped --output_vcf out.vcf
          --snp_mrate 1e-6 --indel_mrate 1e-7 --pair_mrate 1e-7 --poly_rate 1e-2
          --indel_mu_scale 2 --pp_cutoff 0.5 --rd_cutoff 4) ;;
  dnm_auto_trio_novcf) args=(dnm auto --bcf calls.bcf --ped trio.ped) ;;
  phaser)
    "$sam2bam" phase.sam phase.bam
    args=(phaser --dnm phase_dnm.txt --pgt phase_pgt.txt --bam phase.bam --window 1000) ;;
  phaser_small_window)
    "$sam2bam" phase.sam phase.bam
    args=(phaser --dnm phase_dnm.txt --pgt phase_pgt.txt --bam phase.bam --window 100) ;;
  bb_paired_disabled) args=(bb_paired) ;;
  usage)          args=() ;;
  *) echo "unknown case: $case_name" >&2; exit 2 ;;
esac

set +e
"$dng" "${args[@]}" > got.stdout 2> got.stderr
echo $? > got.exit
set -e

outputs=(stdout stderr exit)
[ -f out.vcf ] && { cp out.vcf got.vcf; outputs+=(vcf); }

if [ "${DNG_UPDATE_GOLDEN:-0}" = 1 ]; then
  mkdir -p "$expected"
  rm -f "$expected/$case_name".*
  for o in "${outputs[@]}"; do cp "got.$o" "$expected/$case_name.$o"; done
  echo "updated golden files for $case_name: ${outputs[*]}"
  exit 0
fi

status=0
for o in stdout stderr exit vcf; do
  exp=$expected/$case_name.$o
  if [ -f "$exp" ] && [ -f "got.$o" ]; then
    if ! cmp -s "$exp" "got.$o"; then
      echo "FAIL $case_name: $o differs from golden file"; diff -u "$exp" "got.$o" | head -40; status=1
    fi
  elif [ -f "$exp" ] || [ -f "got.$o" ]; then
    echo "FAIL $case_name: $o present in only one of expected/actual"; status=1
  fi
done
[ $status = 0 ] && echo "PASS $case_name (${outputs[*]})"
exit $status
