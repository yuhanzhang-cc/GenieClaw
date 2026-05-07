#!/bin/bash
cd /home/cxsy2/.openclaw/workspace
python3 projects/scib_agent/smart_batch_training.py \
    --variants-dir data/scib_benchmark/all_variants \
    --methods "No Integration" "Harmony" \
    --output-db data/scib_benchmark/real_variants_training.db \
    > /tmp/real_variants_training.log 2>&1 &
echo "Training started with PID: $!"
