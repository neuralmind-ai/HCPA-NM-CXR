#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

uv run get_consensus_annotations.py
uv run get_consensus_images.py
uv run create_dataset_metadata_files.py
