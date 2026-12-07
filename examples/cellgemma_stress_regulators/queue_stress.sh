#!/bin/bash
# Regulon-style CellGemma test (docs/TODO.md): 9 stress-response regulators x 3 conditions (links, symbol, shuffled) x 3 K562 control cells = 81 generations, K562 decoder, 4 bit.
# Waits until the GPU is free (other processes use < 4 GB), then runs; resumable (pilot.py skips what is in the .jsonl). Stop: touch STOP_STRESS and stop the pilot.py PID (do not pkill -f in your own command).
REPO=/home/jw/Documents/antigravity/peaceful-planck/gene_network_sim_inference
E=$REPO/examples/cellgemma_stress_regulators
D=$REPO/data/downloads/cellgemma
M=$D/model; O=$D/pilot; S=$O/stress_regulons
REGS=$(python3 -c "import json;print(','.join(r['gene'] for r in json.load(open('$E/selection.json'))['regulators']))")
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True USE_HUB_KERNELS=NO HF_HUB_OFFLINE=1
gpu_free() { [ "$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits | head -1)" -lt 4000 ]; }
for b in 8 6 4 2 1; do
  while true; do
    [ -f $O/STOP_STRESS ] && { echo "$(date '+%F %T') stopped"; exit 0; }
    if gpu_free; then sleep 60; gpu_free && break; else echo "$(date '+%F %T') waiting for the GPU ($(nvidia-smi --query-gpu=memory.used --format=csv,noheader) used)"; sleep 120; fi
  done
  echo "$(date '+%F %T') batch size $b"
  cd /home/jw && /home/jw/.venvs/cellgemma/bin/python -I -u $E/pilot/pilot.py --model $M --out $S.jsonl --bits 4 --gpu-gib 11.5 --mem-fraction 0.78 \
      --batch $b --prefill-chunk 512 --max-new-tokens 8192 --set-file $E/set.json --set stress_regulons --genes $REGS --conditions links,symbol,shuffled --cells 3 >> $S.log 2>&1 \
      && { echo "$(date '+%F %T') done"; touch $O/done.stress_regulons; exit 0; }
  echo "$(date '+%F %T') failed at batch $b: $(grep -o 'OutOfMemoryError\|Error: .*' $S.log | tail -1 | cut -c1-120)"; sleep 30
done
echo "$(date '+%F %T') GAVE UP"
