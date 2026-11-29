#!/bin/bash
# E2 full run on one GPU: works through its chunks (e2/chunks.csv) with REF stored as float32 (hound_snp_f32.py).
# A finished chunk gets a DONE file and is skipped, so the script can simply be restarted after a failure.
# Usage (from ~/research/main, env borzoi-gpu, one tmux window per GPU): bash decomposition/scripts/e2_run_gpu.sh 0
GPU=$1
E2=decomposition/data/interim/e2
mkdir -p $E2/out32 decomposition/logs/e2
for vcf in $(awk -F, -v g=$GPU 'NR > 1 && $2 == g {print $1}' $E2/chunks.csv); do
  name=$(basename $vcf .vcf)
  [ -f $E2/out32/$name/DONE ] && continue
  rm -rf $E2/out32/$name
  if CUDA_VISIBLE_DEVICES=$GPU python decomposition/scripts/hound_snp_f32.py -f decomposition/data/raw/genome/hg19.fa \
       -t $E2/targets_89.txt --float16 -u --stats REF --shifts 0 --rc --indel_stitch --require_gpu \
       -o $E2/out32/$name decomposition/data/raw/borzoi/params.json decomposition/data/raw/borzoi/model0_best.h5 \
       $vcf > decomposition/logs/e2/$name.f32.log 2>&1; then
    touch $E2/out32/$name/DONE; echo "$(date '+%H:%M') $name done"
  else
    echo "$(date '+%H:%M') $name FAILED, see decomposition/logs/e2/$name.f32.log"
  fi
done
echo "GPU $GPU finished"