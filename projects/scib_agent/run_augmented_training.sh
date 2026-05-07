#!/bin/bash
cd /home/cxsy2/.openclaw/workspace
python projects/scib_agent/smart_batch_training.py \
    --variants-dir data/scib_benchmark/augmented \
    --methods "No Integration" "Harmony" \
    --output-db data/scib_benchmark/augmented_training_v2.db \
    > /tmp/augmented_v2_training.log 2>&1 &
echo "Training started with PID: $!"
