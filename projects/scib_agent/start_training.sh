#!/bin/bash
cd /home/cxsy2/.openclaw/workspace
python3 projects/scib_agent/run_batch_training.py --methods "No Integration" "Harmony" > /tmp/batch_training.log 2>&1
echo "Training completed at $(date)" >> /tmp/batch_training.log
