#!/usr/bin/env bash
set -euo pipefail

# Input files (Heart pc-HiC: LV ∪ RV ∪ RA)
LV="GSE86189_LV.po.all.txt.bz2"   # Left ventricle
RV="GSE86189_RV.po.all.txt.bz2"   # Right ventricle
RA="GSE86189_RA.po.all.txt.bz2"   # Right atrium

# Output
OUT="heart_HiC.bedpe"

# Write header
echo "chrom1 start1 end1 chrom2 start2 end2 score" > "${OUT}"

# Process each heart tissue
for FILE in "${LV}" "${RV}" "${RA}"; do
  echo "Processing ${FILE}..."

  bzcat "${FILE}" \
  | awk 'NR>1 {
      # Split frag1 (promoter fragment)
      split($1, f1, ".");
      # Split frag2 (interacting fragment)
      split($2, f2, ".");

      chrom1 = f1[1]; start1 = f1[2]; end1 = f1[3];
      chrom2 = f2[1]; start2 = f2[2]; end2 = f2[3];
      score = $4;

      # Keep only intra-chromosomal interactions
      if (chrom1 == chrom2) {
        print chrom1, start1, end1, chrom2, start2, end2, score;
      }
    }' >> "${OUT}"
done

echo "Done."
echo "Output written to: ${OUT}"
